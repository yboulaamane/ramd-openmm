# ramdRunner: RAMD ligand egress on OpenMM

`ramdRunner` runs Random Acceleration Molecular Dynamics (RAMD) to drive a
ligand out of a buried binding site, for systems where ligand-selective
boosting (LiGaMD) does not produce dissociation. A randomly oriented force
acts on the ligand's centre of mass. If the ligand moves less than `--r-min`
over a block of `--ramd-steps`, the direction is redrawn. The replica stops
when the ligand is `--dissociation` Å from the protein, or at `--max-steps`.

Each replica is an independent trajectory. The distribution of exit times over
many replicas is the basis of a tau-RAMD residence-time estimate. The exit
routes show the egress channels.

Two files: the RAMD force and driver are in `ramd.py` (`add_ramd_force`,
`RAMDSimulation`), and the command-line runner is `ramdRunner`. The LiGaMD /
GaMD code lives separately in
[ligamd-openmm](https://github.com/yboulaamane/ligamd-openmm).

## Requirements

OpenMM (tested with 8.2 and 8.5, CUDA platform), numpy and mdtraj. Keep `ramd.py`
next to `ramdRunner`: Python puts the script's folder on the import path, so
`python /path/to/ramdRunner ...` works from any directory.

## Usage

```
usage: ramdRunner [-h] -l LIGAND [-f FORCE] [-n REPLICAS] [-m MAX_STEPS]
                  [--ramd-steps RAMD_STEPS] [--r-min R_MIN] [-d DISSOCIATION]
                  [-p PLATFORM] [--device-index DEVICE_INDEX] [-o OUTPUT]
                  [--no-minimize] [--minimize-steps MINIMIZE_STEPS]
                  [--equilibrate EQUILIBRATE] [--seed SEED]
                  [--temperature TEMPERATURE] [--timestep TIMESTEP]
                  [--friction FRICTION] [--cutoff CUTOFF] [--full-system]
                  [--trajectory-drop TRAJ_DROP]
                  [--trajectory-interval TRAJ_INTERVAL]
                  PRMTOP INPCRD

positional arguments:
  PRMTOP                Amber topology file.
  INPCRD                Amber coordinate file.

options:
  -l, --ligand          Residue name of the ligand, e.g. 'ERY'.
  -f, --force           RAMD force magnitude in kcal/mol/Angstrom. Default
                        16.0, following NAMD. Run several magnitudes to
                        confirm the egress route is not an artefact of the
                        applied force.
  -n, --replicas        Number of independent RAMD replicas.
  -m, --max-steps       Step ceiling per replica (default 5 ns).
  --ramd-steps          Steps per RAMD block between evaluations.
  --r-min               Minimum COM displacement per block, in Angstroms,
                        below which the force direction is redrawn.
                        Default 0.01.
  -d, --dissociation    Ligand-protein separation in Angstroms at which the
                        ligand is counted as dissociated. Must be smaller
                        than the solvent buffer, or the ligand meets its own
                        periodic image before the criterion can be met.
  -p, --platform        OpenMM platform.
  --device-index        CUDA device index.
  -o, --output          Output directory.
  --no-minimize         Skip energy minimisation (on by default: applying the
                        RAMD force to an unrelaxed structure destabilises the
                        system).
  --minimize-steps      Cap on minimisation iterations.
  --equilibrate         Unbiased equilibration steps before RAMD.
  --seed                Base random seed.
  --temperature         Temperature in kelvin.
  --timestep            Timestep in picoseconds.
  --friction            Langevin friction in inverse picoseconds.
  --cutoff              Nonbonded cutoff in nanometers.
  --full-system         Write every atom to the trajectory, water included.
                        By default only solute atoms are written.
  --trajectory-drop     Further residue names to leave out of the
                        trajectory, comma separated. `lipid` and `ions`
                        expand to the standard sets. In a bilayer the lipids
                        are not solvent by the default rule, so they are
                        written unless dropped here.
  --trajectory-interval Steps between trajectory frames.
```

## Example

One replica per job, as used for the CYP3A4 ligand-egress campaigns. With a
2 fs timestep, this is 1 ns of unbiased equilibration, then up to 10 ns of
RAMD at 10 kcal/mol/Å, with a frame every 1 ps:

```bash
python ramdRunner system.prmtop system_equil.rst7 \
    -l LIG -f 10.0 -n 1 -m 5000000 -d 8.0 \
    --equilibrate 500000 --seed 11001 \
    --trajectory-interval 500 -p CUDA -o ramd_out
```

Run many seeds, e.g. as a SLURM array with `--seed $((11000 + SLURM_ARRAY_TASK_ID))`.

## Outputs (in `-o`)

- `ramd_summary.txt`: one row per replica (dissociated, exit time in ns,
  number of direction changes), plus the egress count, mean and median.
- `replica<N>.dcd`: trajectory of the RAMD stage. By default it holds solute
  atoms only.
- `solute_reference.pdb`: topology and reference coordinates for loading the
  solute-only DCDs (not written with `--full-system`).

The log prints one line per replica, for example
`replica 1: EGRESS at 0.354 ns (176800 steps), 3 direction changes, 107 s wall`.

## Choosing the force

**The force does not transfer between environments.** It has to be calibrated
for each one, by scanning until exit times fall in a usable range.

In the CYP3A4 work this code was written for, erythromycin in water left
reliably within 10 ns at 10 kcal/mol/Å. Rebuilding the same protein in a
POPC/cholesterol bilayer and keeping that force gave **no egress at all**.
Scanning the membrane system:

| force (kcal/mol/Å) | exit time |
|---|---|
| 10 | no egress in 10 ns |
| 13 | 8.78 ns |
| 16 | 0.88 ns |
| 20 | 0.45 ns |
| 25 | 0.53, 0.72 ns |

16 kcal/mol/Å — the NAMD default — reproduced the water regime on both exit
time and the number of direction changes. These numbers are one protein and
one ligand, and are offered as an illustration of the size of the effect, not
as a recommendation to transfer.

## Reproducibility

Pass `--seed`; replica *i* uses `seed + i`. One seed fixes all three sources
of randomness in a replica: the RAMD direction sequence, the initial
velocities, and the Langevin thermostat. Without `--seed` a real seed is drawn
per replica rather than falling back on a default, and either way the seed is
printed in the log and written to `ramd_summary.txt`, so a replica can be
identified after the fact.

Seeding all three matters because OpenMM's own defaults pull in opposite
directions. A seed of 0 is taken literally by
`Context.setVelocitiesToTemperature`, so an unseeded run would start every
replica from identical velocities; an integrator left at seed 0 instead draws
a fresh one per `Context`, so its thermostat noise would differ between two
runs that agreed on everything else.

This still does **not** make a GPU run bit-reproducible: mixed precision and
non-deterministic reductions remain. Two runs at matched force and seed gave
0.53 and 0.72 ns, 35% apart — though that pair was measured before the
integrator was seeded, so it conflates thermostat and GPU non-determinism and
should be read as an upper bound on the latter. Either way, treat
single-replica differences of that size as uninterpretable and compare
distributions over many replicas rather than individual trajectories.

## Known limitations

**The dissociation criterion sees amino acids only.** Cofactors, lipids and
ions are not part of the receptor selection, so a ligand can satisfy
`--dissociation` while still buried — in a bilayer it may be 8 Å from the
nearest protein atom and well inside the lipid. For membrane systems, decide
egress from the trajectory with a criterion of your own rather than from the
exit time this reports.

**Centre-of-mass motion removal is left on.** `createSystem` adds a
`CMMotionRemover` by default, so the net force applied to the ligand is
balanced across the rest of the system each step. This is what keeps the box
from accelerating, and over a solvated system the per-atom correction is
negligible, but the ligand is not being pushed in isolation.

## Tests

```bash
pytest tests/
```

CPU only, no GPU, no topology files, under a second. They cover the two things
that can go wrong silently and still produce plausible exit times: the force
construction (magnitude, mass-weighted distribution, energy, unit conversion)
and the direction-redraw rule. A unit slip or a redraw rule that stopped
firing would both change every residence time without the run ever failing.

## Citing

See `CITATION.cff`. Please also cite the original method: Lüdemann, Lounnas &
Wade, *J. Mol. Biol.* **303**, 797 (2000), developed on cytochrome P450cam.

## Licence

MIT. See `LICENSE`.
