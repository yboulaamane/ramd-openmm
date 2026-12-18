<p align="center">
  <img src="assets/banner.svg" width="820" alt="ramd-openmm: a ligand takes a randomly redirected path out of a buried binding site">
</p>

<p align="center">
  <img src="https://img.shields.io/badge/licence-MIT-blue" alt="MIT licence">
  <img src="https://img.shields.io/badge/OpenMM-8.2%20%7C%208.5-0a7bbb" alt="OpenMM 8.2 or 8.5">
</p>

A force of fixed magnitude and random direction is applied to the ligand's
centre of mass. The direction is redrawn whenever the ligand stops making
progress, so the exit route is not specified in advance. Exit times from many
replicas give a residence time estimate.

Two files, `ramd.py` and `ramdRunner`. There is no install step.

## Run

```bash
git clone https://github.com/yboulaamane/ramd-openmm
```

```bash
ramd-openmm/ramdRunner complex.prmtop equilibrated.rst7 \
    -l LIG -f 10.0 -d 8.0 -m 5000000 --seed 14001 -p CUDA -o run1
```

Requires OpenMM, NumPy and MDTraj. Keep `ramd.py` next to `ramdRunner`.

Most campaigns run one replica per job over many seeds. See
[`examples/run_ramd.sh`](examples/run_ramd.sh) for a SLURM array.

## Output

| file | contents |
|---|---|
| `ramd_summary.txt` | one row per replica: dissociated, exit time, direction changes, seed |
| `replica<N>.dcd` | the trajectory, solute atoms only by default |
| `solute_reference.pdb` | topology for loading those DCDs; the atom count differs from the prmtop |

```
replica 1 (seed 14001): EGRESS at 0.354 ns (176800 steps), 3 direction changes, 107 s wall
```

## Options

| flag | meaning | default |
|---|---|---|
| `-l` | ligand residue name | required |
| `-f` | force, kcal/mol/Å | 16.0 |
| `-d` | dissociation distance, Å | 8.0 |
| `-m` | step ceiling | 2.5M (5 ns at 2 fs) |
| `-n` | replicas | 1 |
| `--seed` | replica *i* uses `seed + i` | drawn |
| `--equilibrate` | unbiased steps before the force switches on | 0 |
| `--ramd-steps` | steps between checks | 50 |
| `--r-min` | progress threshold per block, Å | 0.01 |
| `--trajectory-drop` | residues to omit, e.g. `lipid,ions` | none |

Run `--help` for the rest.

The run is refused at startup if `-d` is larger than the solvent buffer, since
the ligand would reach its own periodic image before the criterion could be
met. During the run, a non-finite energy or an implausible jump in the centre
of mass raises an error rather than being counted as egress.

## Choosing the force

Calibrate the force for each system. Values do not carry over between
environments.

Erythromycin dissociated from CYP3A4 in water within 10 ns at 10 kcal/mol/Å.
The same protein in a POPC/cholesterol bilayer, at the same force, gave no
egress at all. Scanning the membrane system:

| kcal/mol/Å | 10 | 13 | 16 | 20 | 25 |
|---|---|---|---|---|---|
| exit time | none in 10 ns | 8.78 ns | 0.88 ns | 0.45 ns | 0.53, 0.72 ns |

At 16, the NAMD default, exit times and direction-change counts came back
close to the water runs. This is one protein and one ligand.

## Reproducibility

`--seed` sets the direction sequence, the initial velocities and the Langevin
thermostat. Replica *i* uses `seed + i`. With no seed given, one is drawn per
replica, printed in the log and written to the summary file.

GPU runs are not bit-reproducible in any case, because of mixed precision and
non-deterministic reductions. Compare distributions over replicas rather than
individual trajectories.

## Limitations

- The dissociation distance is measured to amino acid atoms only. Cofactors,
  lipids and ions are excluded, so in a bilayer a ligand 8 Å from the nearest
  protein atom may still be inside the lipid.
- `createSystem` leaves `removeCMMotion` on, so the net force applied to the
  ligand is balanced across the rest of the system at every step.

## Tests

```bash
pytest tests/
```

19 tests, CPU only, under a second. They cover the force construction and the
direction-redraw rule, which can both fail without the run failing.

## Citing

See [`CITATION.cff`](CITATION.cff). The method is from Lüdemann, Lounnas and
Wade, *J. Mol. Biol.* **303**, 797 (2000).

MIT licensed.
