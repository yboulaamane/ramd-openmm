"""Tests for the RAMD force and the egress loop.

All of these run on the CPU in well under a second. Nothing here needs a GPU,
an Amber topology or a solvated system, which is the point: the two things
that can go wrong silently -- the force construction and the direction-redraw
rule -- are exactly the things a production run would never flag.

Run with:  pytest tests/
"""
import os
import sys

import numpy as np
import pytest

import openmm
import openmm.unit as unit

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import ramd


# --------------------------------------------------------------------------
# units
# --------------------------------------------------------------------------

def test_kcal_per_mol_angstrom_conversion():
    """1 kcal/mol/A is 41.84 kJ/mol/nm.

    A slip here rescales every residence time in a campaign without the run
    ever failing, so it is pinned to the literal value rather than recomputed.
    """
    assert ramd.KCAL_PER_MOL_ANGSTROM == pytest.approx(41.84)


def test_default_force_is_the_namd_value():
    """The NAMD 3.0 default is 16 kcal/mol/A."""
    assert ramd.DEFAULT_FORCE == pytest.approx(669.44)


# --------------------------------------------------------------------------
# direction sampling
# --------------------------------------------------------------------------

def test_random_unit_vector_is_normalised():
    rng = np.random.default_rng(0)
    for _ in range(100):
        v = ramd.random_unit_vector(rng)
        assert np.linalg.norm(v) == pytest.approx(1.0)


def test_random_unit_vector_is_isotropic():
    """No preferred direction: the mean of many draws is near zero.

    A normalised-uniform-cube sampler would pass the norm test above and fail
    this one, because it over-samples the cube diagonals.
    """
    rng = np.random.default_rng(1)
    draws = np.array([ramd.random_unit_vector(rng) for _ in range(20000)])
    assert np.linalg.norm(draws.mean(axis=0)) < 0.05
    # and each component spreads over the full range
    assert draws.min() < -0.95 and draws.max() > 0.95


# --------------------------------------------------------------------------
# the force itself, on a real OpenMM context
# --------------------------------------------------------------------------

MASSES = [12.0, 1.0, 16.0]          # a three-atom "ligand"
POSITIONS = np.array([[1.0, 0.0, 0.0],
                      [1.2, 0.3, 0.0],
                      [0.8, -0.2, 0.5]])


def _context(force_group=30):
    system = openmm.System()
    for m in MASSES:
        system.addParticle(m)
    force = ramd.add_ramd_force(system, [0, 1, 2], force_group)
    integrator = openmm.VerletIntegrator(0.001 * unit.picoseconds)
    context = openmm.Context(system, integrator,
                             openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(POSITIONS * unit.nanometer)
    return context, force


def _com():
    m = np.asarray(MASSES)
    return (POSITIONS * m[:, None]).sum(0) / m.sum()


def test_total_force_equals_the_requested_vector():
    """Sum of per-atom forces is exactly (fx, fy, fz)."""
    context, _ = _context()
    f = np.array([100.0, -250.0, 30.0])
    for name, value in zip(("fx", "fy", "fz"), f):
        context.setParameter(name, value)
    forces = context.getState(getForces=True).getForces(asNumpy=True)
    total = np.asarray(forces.value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer)).sum(axis=0)
    assert total == pytest.approx(f, abs=1e-6)


def test_force_is_split_by_mass():
    """Each atom takes its mass fraction, so the COM acceleration is right.

    An unweighted centroid would divide the force equally and accelerate the
    light atoms hardest, tearing the ligand apart instead of translating it.
    """
    context, _ = _context()
    f = np.array([0.0, 0.0, 400.0])
    for name, value in zip(("fx", "fy", "fz"), f):
        context.setParameter(name, value)
    forces = np.asarray(context.getState(getForces=True).getForces(
        asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    fractions = np.asarray(MASSES) / sum(MASSES)
    assert forces[:, 2] == pytest.approx(400.0 * fractions, rel=1e-6)


def test_energy_is_minus_f_dot_com():
    context, _ = _context()
    f = np.array([50.0, 60.0, -70.0])
    for name, value in zip(("fx", "fy", "fz"), f):
        context.setParameter(name, value)
    energy = context.getState(getEnergy=True).getPotentialEnergy(
        ).value_in_unit(unit.kilojoule_per_mole)
    assert energy == pytest.approx(-float(np.dot(f, _com())), rel=1e-6)


def test_zero_direction_gives_zero_force():
    """Before the first direction is drawn the force must be inert."""
    context, _ = _context()
    forces = np.asarray(context.getState(getForces=True).getForces(
        asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    assert np.abs(forces).max() == pytest.approx(0.0)


def test_force_group_is_honoured():
    _, force = _context(force_group=17)
    assert force.getForceGroup() == 17


# --------------------------------------------------------------------------
# the egress loop, driven over a scripted trajectory
# --------------------------------------------------------------------------

class _FakeContext:
    def __init__(self, owner):
        self.owner = owner
        self.parameters = {}

    def setParameter(self, name, value):
        self.parameters[name] = value

    def getState(self, **kwargs):
        return _FakeState(self.owner.positions, self.owner.energy)


class _FakeState:
    def __init__(self, positions, energy):
        self._positions = positions
        self._energy = energy

    def getPositions(self, asNumpy=False):
        return self._positions * unit.nanometer

    def getPotentialEnergy(self):
        return self._energy * unit.kilojoule_per_mole


class _FakeSystem:
    def getParticleMass(self, index):
        return 1.0 * unit.dalton


class _FakeSimulation:
    """Replays a scripted sequence of ligand positions, one per block.

    This drives RAMDSimulation.run() exactly as a real Simulation would, so
    the redraw rule and the dissociation test are exercised without an
    integrator, a force field or a GPU.
    """

    def __init__(self, ligand_track, protein_position=(0.0, 0.0, 0.0)):
        self.track = [np.asarray(p, dtype=float) for p in ligand_track]
        self.protein_position = np.asarray(protein_position, dtype=float)
        self.block = 0
        self.energy = -1000.0
        self.system = _FakeSystem()
        self.context = _FakeContext(self)
        self._update()

    def _update(self):
        lig = self.track[min(self.block, len(self.track) - 1)]
        self.positions = np.vstack([lig, self.protein_position])

    def step(self, n):
        self.block += 1
        self._update()


def _driver(sim, **kw):
    kw.setdefault("force_magnitude", 100.0)
    kw.setdefault("ramd_steps", 10)
    kw.setdefault("seed", 0)
    kw.setdefault("max_block_displacement", 10.0)
    return ramd.RAMDSimulation(sim, [0], [1], **kw)


def test_direction_is_redrawn_when_the_ligand_does_not_move():
    """A stalled ligand must get a new direction every block.

    This is the whole mechanism of RAMD. If it stopped firing the run would
    silently become constant-force pulling and still produce exit times.
    """
    stuck = [[0.5, 0.0, 0.0]] * 6
    sim = _FakeSimulation(stuck)
    driver = _driver(sim, r_min=0.001, dissociation_distance=5.0)
    result = driver.run(max_steps=50)
    assert not result["dissociated"]
    assert result["direction_changes"] == 5


def test_direction_is_kept_while_the_ligand_makes_progress():
    moving = [[0.5 + 0.1 * i, 0.0, 0.0] for i in range(6)]
    sim = _FakeSimulation(moving)
    driver = _driver(sim, r_min=0.001, dissociation_distance=5.0)
    result = driver.run(max_steps=50)
    assert result["direction_changes"] == 0


def test_dissociation_is_detected_and_reports_the_step():
    track = [[0.5, 0.0, 0.0], [1.0, 0.0, 0.0],
             [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
    sim = _FakeSimulation(track)
    driver = _driver(sim, r_min=0.001, dissociation_distance=2.5)
    result = driver.run(max_steps=100)
    assert result["dissociated"]
    assert result["separation"] > 2.5
    assert result["exit_step"] == 30          # third block of 10 steps


def test_run_stops_at_max_steps_without_dissociation():
    sim = _FakeSimulation([[0.5, 0.0, 0.0]] * 10)
    driver = _driver(sim, r_min=0.001, dissociation_distance=5.0)
    result = driver.run(max_steps=35)
    assert not result["dissociated"]
    assert result["exit_step"] is None
    assert result["blocks"] == 4              # 10 + 10 + 10 + 5


def test_a_blown_up_system_raises_instead_of_reporting_egress():
    """An exploding system sends distances up; that is not dissociation."""
    sim = _FakeSimulation([[0.5, 0.0, 0.0], [40.0, 0.0, 0.0]])
    driver = _driver(sim, r_min=0.001, dissociation_distance=2.0)
    with pytest.raises(RuntimeError, match="not physical"):
        driver.run(max_steps=50)


def test_non_finite_energy_raises():
    sim = _FakeSimulation([[0.5, 0.0, 0.0]] * 3)
    sim.energy = float("nan")
    driver = _driver(sim, r_min=0.001, dissociation_distance=5.0)
    with pytest.raises(RuntimeError, match="unstable"):
        driver.run(max_steps=50)


def test_seed_makes_the_direction_sequence_reproducible():
    """Two drivers with the same seed must pull the same way.

    The campaign depends on this: a replica is identified by its seed, and
    without it no trajectory could be regenerated.
    """
    def directions(seed):
        sim = _FakeSimulation([[0.5, 0.0, 0.0]] * 5)
        driver = _driver(sim, r_min=0.001, dissociation_distance=5.0, seed=seed)
        seen = []
        original = driver._set_direction

        def record(direction):
            seen.append(np.array(direction))
            original(direction)

        driver._set_direction = record
        driver.run(max_steps=40)
        return np.array(seen)

    assert np.allclose(directions(7), directions(7))
    assert not np.allclose(directions(7), directions(8))


def test_force_magnitude_is_applied_to_the_unit_direction():
    """The parameters handed to the context must have norm |f|."""
    sim = _FakeSimulation([[0.5, 0.0, 0.0]] * 3)
    driver = _driver(sim, force_magnitude=669.44, r_min=0.001,
                     dissociation_distance=5.0)
    driver.run(max_steps=20)
    p = sim.context.parameters
    vector = np.array([p["fx"], p["fy"], p["fz"]])
    assert np.linalg.norm(vector) == pytest.approx(669.44)


# --------------------------------------------------------------------------
# seed resolution in the runner
# --------------------------------------------------------------------------

def _runner():
    """Import ramdRunner.

    It has no .py suffix, so the loader has to be named explicitly;
    spec_from_file_location cannot infer one from the extension and returns
    None.
    """
    import importlib.util
    from importlib.machinery import SourceFileLoader
    path = os.path.join(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))), "ramdRunner")
    loader = SourceFileLoader("ramdrunner", path)
    spec = importlib.util.spec_from_loader("ramdrunner", loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def test_explicit_seed_is_offset_by_replica():
    runner = _runner()
    assert runner.replica_seed(14000, 1) == 14001
    assert runner.replica_seed(14000, 15) == 14015


def test_unseeded_replicas_do_not_share_a_seed():
    """Without --seed, each replica must still get its own real seed.

    Falling back on 0 would be silently deterministic: OpenMM takes it
    literally in setVelocitiesToTemperature, so every replica of an unseeded
    run would start from the same velocities.
    """
    runner = _runner()
    drawn = {runner.replica_seed(None, i) for i in range(1, 25)}
    assert len(drawn) == 24
    assert all(1 <= s < 2 ** 31 for s in drawn)
