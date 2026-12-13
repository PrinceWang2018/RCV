# Paired validation of v0.7.8 docking loop refinement

## Loop geometry

The four stem-loop complexes in the splicing benchmark are 1URN, 1A9N, 1EC6 and 4PKD. For each, we used
the deposited RNA and the first cached RCV prediction. Each eligible internal segment received 12 seeded
backbone perturbations, with up to two proposed torsions held fixed during closure (seed 90431).
The 192 trials include short loops with too few free torsions to compensate for some perturbations.
Every trial contributes to the medians, including those whose anchors failed to close.

| Measurement | Previous working copy | Updated |
|---|---:|---:|
| Median downstream anchor RMSD | 0.14600 Å | 0.00234 Å |
| Median absolute error in the O3′–P junction length after restoring the fixed RNA | 0.06525 Å | 0.00131 Å |
| All available anchor atoms within 0.05 Å | 0/192 | 125/192 |
| Total solver time for 192 trials, median of three runs | 21.74 s | 1.02 s |

The time measurement covers the closure call. It excludes RNA loading, the global docking search and
pose scoring. The paired runs used one CPU core, one numerical-library thread and the same input files.
The solver was 21.3× faster in this measurement.

The original solver's default stopping tolerance was 0.15 Å. With **both** solvers explicitly set to
0.01 Å and given 40 iterations, the original brought every anchor within 0.05 Å on 79/192 trials
and the update did so on 125/192. Median anchor RMSD under that control was
0.04953 Å and 0.00234 Å, respectively.

| PDB | Trials | Previous median anchor RMSD (Å) | Updated median anchor RMSD (Å) |
|---|---:|---:|---:|
| 1A9N | 24 | 0.13731 | 0.00053 |
| 1EC6 | 24 | 0.14240 | 0.00063 |
| 1URN | 24 | 0.14479 | 0.00060 |
| 4PKD | 120 | 0.14991 | 0.06784 |

The phosphate rotation was checked separately on the 1EHZ tRNA fixture. A 15° turn about O3′–P previously changed the two OP–P–O5′ bond angles by 13.0° and 13.3° in magnitude. Both changes were below 1e-10° with the corrected rotation.

## Docking accuracy

For all 15 bound complexes we ran the standard search (2,600 orientations, seed 20260101), then passed the
same ten rigid placements for each complex through the previous and updated ensemble refiners. The table
uses the repository's DockQ calculation with the RNA coordinates actually scored by each pose.
The acceptable threshold is 0.23.

| PDB | Previous rank 1 | Updated rank 1 | Previous best of ten | Updated best of ten |
|---|---:|---:|---:|---:|
| 1A9N | 0.918 | 0.916 | 0.918 | 0.916 |
| 1B7F | 0.906 | 0.906 | 0.906 | 0.906 |
| 1EC6 | 0.022 | 0.048 | 0.756 | 0.756 |
| 1FXL | 0.903 | 0.903 | 0.903 | 0.903 |
| 1K1G | 0.027 | 0.027 | 0.695 | 0.695 |
| 1URN | 0.898 | 0.906 | 0.898 | 0.906 |
| 2ADC | 0.051 | 0.051 | 0.946 | 0.946 |
| 2G4B | 0.014 | 0.014 | 0.071 | 0.071 |
| 2LEB | 0.954 | 0.954 | 0.954 | 0.954 |
| 2M8D | 0.929 | 0.922 | 0.929 | 0.922 |
| 2MXY | 0.962 | 0.962 | 0.962 | 0.962 |
| 3D2S | 0.130 | 0.026 | 0.194 | 0.194 |
| 4BS2 | 0.958 | 0.958 | 0.958 | 0.958 |
| 4PKD | 0.019 | 0.021 | 0.101 | 0.101 |
| 5MPG | 0.906 | 0.907 | 0.906 | 0.907 |

Acceptable at rank 1 was 9/15 before and 9/15 after. Best of ten was
12/15 before and 12/15 after. Median top-ranked DockQ was
0.903 before and 0.906 after.
Across the 150 retained poses, the largest change in any available O3′–P linkage length relative
to the bound RNA input fell from 0.433 Å to
0.012 Å.
The historical table uses a different evaluation path. These figures are a fresh comparison against
the backed-up working copy.

We also ran all docking stages on the first two predicted conformations for each stem-loop complex
with a reduced search (64 orientations, 16 refinement starts, three kept poses, seed 90431). Each
reported DockQ uses the selected pose's RNA to superpose the complex on the deposited RNA.

| PDB | Previous model | Updated model | Previous rank-1 DockQ | Updated rank-1 DockQ |
|---|---:|---:|---:|---:|
| 1A9N | 1 | 2 | 0.060 | 0.054 |
| 1EC6 | 2 | 2 | 0.022 | 0.022 |
| 1URN | 1 | 1 | 0.070 | 0.029 |
| 4PKD | 2 | 2 | 0.064 | 0.064 |

All four reduced-search cases stayed below the acceptable threshold. This panel provides no evidence
of better conformation selection or pose ranking.

At standard search depth on the first two 1A9N predictions (seed 20260101), the previous refiner selected model 1 with rank-1 DockQ 0.945. The update selected model 1 with rank-1 DockQ 0.948.

## Docking input and export

A five-conformation U1A ensemble serialized as an RCV archive failed to open in the previous docking CLI.
The updated CLI completed a quick run on its first conformation and wrote three poses to JSON and a complex
to PDB. The archive reader is also covered for all conformations and for a single requested conformation.

For the same three flexibly refined 1URN poses, the previous viewer PDB export differed from the scored
RNA by up to 3.074 Å in an individual coordinate. The updated export matched every RNA coordinate
within 0.0005 Å, the rounding precision of the PDB fields.

## Reproducing the measurements

Run the measurement script from each source tree with the same cached structures and predictions.
For the previous implementation, use the backup of the docking source with the updated measurement script.
Run from the RNAconformer directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmark/rnp/loop_refinement.py closure --predictions benchmark/rnp/runs/predicted_rna
python benchmark/rnp/loop_refinement.py closure --tolerance 0.01 --predictions benchmark/rnp/runs/predicted_rna
python benchmark/rnp/loop_refinement.py bound --workers 6
python benchmark/rnp/loop_refinement.py ensemble --predictions benchmark/rnp/runs/predicted_rna
python benchmark/rnp/loop_refinement.py ensemble --only 1A9N --standard-search --seed 20260101 --predictions benchmark/rnp/runs/predicted_rna
```
