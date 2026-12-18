<p align="center">
  <img src="assets/banner.svg" width="820" alt="ramd-openmm — a ligand takes a randomly redirected path out of a buried binding site">
</p>

<p align="center">
  <img src="https://img.shields.io/badge/licence-MIT-blue" alt="MIT licence">
  <img src="https://img.shields.io/badge/OpenMM-8.2%20%7C%208.5-0a7bbb" alt="OpenMM 8.2 or 8.5">
  <img src="https://img.shields.io/badge/tests-19%20passing-3fb950" alt="19 tests passing">
</p>

A constant force in a random direction pushes the ligand's centre of mass. If
it stops making progress the direction is redrawn, so the ligand finds its own
way out instead of being pulled along a route you picked. Exit times over many
replicas give a residence-time estimate.

Two files. No install, no package.

## Run

```bash
git clone https://github.com/yboulaamane/ramd-openmm
```

```bash
ramd-openmm/ramdRunner complex.prmtop equilibrated.rst7 \
    -l LIG -f 10.0 -d 8.0 -m 5000000 --seed 14001 -p CUDA -o run1
```

Needs OpenMM, NumPy and MDTraj. Keep `ramd.py` next to `ramdRunner`.

Run many seeds — one per job is the usual pattern, see
[`examples/run_ramd.sh`](examples/run_ramd.sh).

## Output

| file | what |
|---|---|
| `ramd_summary.txt` | one row per replica: dissociated, exit time, direction changes, seed |
| `replica<N>.dcd` | the trajectory, solute atoms only by default |
| `solute_reference.pdb` | load the DCDs against **this**, not the prmtop |

```
replica 1 (seed 14001): EGRESS at 0.354 ns (176800 steps), 3 direction changes, 107 s wall
```

## Options

| flag | what | default |
|---|---|---|
| `-l` | ligand residue name | required |
| `-f` | force, kcal/mol/Å | 16.0 |
| `-d` | dissociation distance, Å | 8.0 |
| `-m` | step ceiling | 2.5M steps (5 ns at 2 fs) |
| `-n` | replicas | 1 |
| `--seed` | replica *i* uses `seed + i` | drawn |
| `--equilibrate` | unbiased steps before the force switches on | 0 |
| `--ramd-steps` | steps between checks | 50 |
| `--r-min` | progress threshold per block, Å | 0.01 |
| `--trajectory-drop` | residues to omit, e.g. `lipid,ions` | none |

`--help` for the rest. Two guards are built in: the run is refused if `-d`
exceeds the solvent buffer (the ligand would meet its periodic image first),
and a blown-up system raises instead of being counted as egress.

## Choosing the force

**The force does not transfer between environments.** Scan it for each one.

Erythromycin leaving CYP3A4 in water needed 10 kcal/mol/Å. The same protein in
a POPC/cholesterol bilayer, same force:

| kcal/mol/Å | 10 | 13 | 16 | 20 | 25 |
|---|---|---|---|---|---|
| exit time | none in 10 ns | 8.78 ns | 0.88 ns | 0.45 ns | 0.53, 0.72 ns |

16 — the NAMD default — put the membrane system back in the water regime, on
both exit time and direction changes. One protein, one ligand: read it as the
size of the effect, not a number to copy.

## Reproducibility

One seed fixes all three sources of randomness: the directions, the initial
velocities, and the thermostat. Without `--seed` a real one is drawn per
replica, printed in the log and written to the summary.

**GPU runs are still not bit-reproducible** — mixed precision and
non-deterministic reductions. Compare distributions over replicas, never two
individual trajectories.

## Limitations

- **The dissociation criterion sees amino acids only.** In a bilayer a ligand
  can be 8 Å from the nearest protein atom and still buried in lipid. Decide
  membrane egress from the trajectory, not from the reported exit time.
- **Centre-of-mass motion removal is left on**, so the force on the ligand is
  balanced across the rest of the system each step.

## Tests

```bash
pytest tests/
```

CPU, under a second. They cover what would otherwise fail silently and still
give plausible exit times: the force construction and the redraw rule.

## Citing

See [`CITATION.cff`](CITATION.cff), and the original method — Lüdemann,
Lounnas & Wade, *J. Mol. Biol.* **303**, 797 (2000), on cytochrome P450cam.

MIT licensed.
