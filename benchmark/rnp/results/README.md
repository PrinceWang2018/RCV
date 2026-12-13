# RNA–protein docking benchmark — results

Fifteen complexes of **splicing factors with the intron elements they read**, scored as the docking field
scores: fraction of native contacts (fnat), interface RMSD, ligand RMSD, and **DockQ** with the four CAPRI
classes (incorrect < 0.23 ≤ acceptable < 0.49 ≤ medium < 0.80 ≤ high).

What is measured and how: `docs/RNP_DOCKING.md`. The runs: `benchmark/rnp/dock_benchmark.py`.
RCV 0.7.8, search depth *standard* (2,600 orientations), one run, seed 20260101, 8 cores, 2026-12-10/11.

---

## 1. Bound docking — the RNA and the protein as the crystal or the NMR ensemble has them

| PDB | what | nt | aa | DockQ (rank 1) | class | fnat | i-RMSD | L-RMSD | best of 10 | first acceptable |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 1URN | U1A RRM1 · U1 snRNA stem-loop II | 20 | 96 | 0.915 | high | 0.95 | 0.7 | 1.6 | 0.915 | 1 |
| 1A9N | U2B″ RRM1 · U2 snRNA stem-loop IV | 24 | 93 | 0.918 | high | 0.92 | 0.6 | 1.1 | 0.918 | 1 |
| 4PKD | U1-70K + U1A · U1 snRNA stem-loop 1 | 54 | 241 | 0.443 | acceptable | 0.56 | 3.1 | 7.2 | 0.443 | 1 |
| 1EC6 | Nova-2 KH3 · RNA hairpin | 20 | 84 | 0.056 | incorrect | 0.11 | 12.4 | 38.9 | 0.756 | 5 |
| 1B7F | Sex-lethal RRM1-2 · U-rich element | 12 | 167 | 0.892 | high | 0.89 | 0.7 | 2.1 | 0.892 | 1 |
| 1FXL | HuD RRM1-2 · AU-rich element | 9 | 167 | 0.866 | high | 0.86 | 0.6 | 3.3 | 0.868 | 1 |
| 1K1G | SF1 KH-QUA2 · branch point | 11 | 122 | 0.027 | incorrect | 0.00 | 9.1 | 36.0 | 0.695 | 3 |
| 2ADC | PTBP1 RRM3-4 · CUCUCU | 6 | 208 | 0.946 | high | 0.93 | 0.4 | 1.3 | 0.946 | 1 |
| 2G4B | U2AF65 RRM1-2 · polypyrimidine tract | 7 | 172 | 0.014 | incorrect | 0.00 | 17.4 | 44.7 | 0.071 | — |
| 2M8D | SRSF1 RRM2 · exonic splicing enhancer | 8 | 91 | 0.933 | high | 0.98 | 0.5 | 2.2 | 0.933 | 1 |
| 2LEB | SRSF2 RRM · UCCAGU | 6 | 101 | 0.955 | high | 0.95 | 0.3 | 1.8 | 0.955 | 1 |
| 5MPG | hnRNP A1 RRM1 · UUAGGUC | 7 | 97 | 0.968 | high | 0.96 | 0.3 | 1.4 | 0.968 | 1 |
| 2MXY | hnRNP C RRM · AUUUUUC | 7 | 105 | 0.965 | high | 0.96 | 0.4 | 1.0 | 0.965 | 1 |
| 4BS2 | TDP-43 RRM1-2 · UG repeat | 12 | 174 | 0.950 | high | 0.94 | 0.4 | 1.2 | 0.950 | 1 |
| 3D2S | MBNL1 ZnF3-4 · CGCUGU | 5 | 70 | 0.025 | incorrect | 0.00 | 10.9 | 34.3 | 0.194 | — |

**11 of 15 acceptable or better at rank 1** (10 of them *high*, i.e. essentially the experimental complex),
**13 of 15 among the ten poses kept**. Median 57 s per target on 8 cores; the largest (4PKD, 54 nt against
241 residues) took 2 minutes.

The four that fail at rank 1: Nova-2 (1EC6) and SF1 (1K1G) have the right answer at rank 5 and rank 3, so
the search finds it and the score does not rank it first; U2AF65 (2G4B) and MBNL1 (3D2S) are missed
altogether. 3D2S is the smallest RNA in the set — five nucleotides, no shape of its own — and 2G4B is a
seven-nucleotide tract held by two domains in an arrangement the rigid protein cannot reproduce.

## 2. What each half of the stem/loop treatment is worth

The same 15 targets with the two halves switched on and off separately. *Soft core*: during the FFT search
the protein may press into a loop or a free end (−3.5) but not into a helix (−15). *Re-sampling*: after a
pose is found, the flexible nucleotides it touches are moved in torsion space with the helices held fixed.

| | rank 1 acceptable | rank 1 near-native | among kept poses | median DockQ | s/target |
|---|---:|---:|---:|---:|---:|
| **both (what RCV does)** | **11 / 15** | **10 / 15** | **13 / 15** | **0.915** | 57 |
| soft core only | 10 / 15 | 10 / 15 | 12 / 15 | 0.915 | 55 |
| loop re-sampling only | 7 / 15 | 6 / 15 | 9 / 15 | 0.052 | 52 |
| neither (a rigid RNA) | 7 / 15 | 6 / 15 | 9 / 15 | 0.052 | 66 |

**Nearly all of the gain is the soft core in the search**, and it is large: +3 targets at rank 1, +4
near-native, and the median DockQ goes from 0.05 to 0.92. Four targets change class with it — U1A on U1
snRNA stem-loop II (0.031 → 0.915), SRSF1 (0.037 → 0.933), SRSF2 (0.028 → 0.955) and PTBP1 (0.741 →
0.946): the protein has to press into the loop it reads, and a search that forbids that puts it elsewhere.

**Loop re-sampling adds one target, and only in company**: 4PKD, the largest (0.019 → 0.443), where the two
domains of U1-70K and U1A need the loop to give way after placement. On its own, against a hard core, it
changes nothing (7/15 either way) — if the search never finds a pose that touches a loop, there is nothing
to refine. No target in the set is worse with either half.

## 3. Predicted RNA — the case a user is in

The RNA predicted by RCV from its sequence alone (five models where the engine produced five), the protein
from the experimental complex, the docked complex then put on the experiment by the backbone atoms of the
RNA. This measures the whole chain: prediction, docking, and the choice of conformation.

The **ceiling** column is what the best possible pose on that predicted RNA would score: a predicted RNA
that differs from the bound one caps DockQ before any docking begins, and a result is only readable next
to it.

| PDB | conformation chosen | its RNA vs the experiment | nearest available | ceiling | best ceiling available | DockQ rank 1 | best kept | site F1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1A9N | 1 of 5 | 0.3 Å | 0.3 Å | 0.97 | 0.97 | **0.945 (high)** | 0.945 | 0.97 |
| 4PKD | 1 of 5 | 0.3 Å | 0.3 Å | 0.97 | 0.97 | **0.487 (acceptable)** | 0.487 | 0.54 |
| 3D2S | 1 of 1 | 2.2 Å | 2.2 Å | 0.48 | 0.48 | **0.313 (acceptable)** | 0.313 | 0.75 |
| 1URN | 4 of 5 | 6.0 Å | 1.7 Å | 0.48 | 0.94 | 0.063 | 0.889 | 0.78 |
| 1EC6 | 4 of 5 | 4.1 Å | 0.3 Å | 0.57 | 0.91 | 0.073 | 0.115 | 0.81 |
| 2LEB | 1 of 2 | 2.5 Å | 1.8 Å | 0.66 | 0.66 | 0.056 | 0.100 | 1.00 |
| 2ADC | 1 of 2 | 2.1 Å | 2.1 Å | 0.63 | 0.66 | 0.062 | 0.095 | 1.00 |
| 4BS2 | 2 of 5 | 5.8 Å | 5.0 Å | 0.60 | 0.60 | 0.080 | 0.080 | 0.86 |
| 5MPG | 1 of 3 | 4.3 Å | 3.3 Å | 0.60 | 0.61 | 0.077 | 0.099 | 1.00 |
| 1FXL | 1 of 2 | 4.9 Å | 4.5 Å | 0.55 | 0.56 | 0.050 | 0.146 | 1.00 |
| 2G4B | 1 of 2 | 3.5 Å | 2.9 Å | 0.55 | 0.55 | 0.021 | 0.095 | 0.91 |
| 2MXY | 2 of 2 | 5.1 Å | 3.5 Å | 0.53 | 0.57 | 0.033 | 0.206 | 1.00 |
| 1K1G | 1 of 5 | 8.5 Å | 4.1 Å | 0.53 | 0.58 | 0.039 | 0.117 | 1.00 |
| 1B7F | 3 of 5 | 5.1 Å | 5.1 Å | 0.52 | 0.55 | 0.034 | 0.176 | 0.91 |
| 2M8D | 3 of 3 | 5.8 Å | 3.8 Å | 0.49 | 0.54 | 0.020 | 0.107 | 1.00 |

**3 of 15 acceptable or better at rank 1, 4 of 15 among the kept poses** — against 11 and 13 with the
experimental RNA. Three things explain the drop, and they are worth separating.

1. **The RNA is the limit, not the docking.** The median ceiling is 0.55: on a predicted RNA, a perfect
   pose would be *medium* at best for most of this set. Where the prediction is good the docking follows —
   1A9N and 4PKD are predicted to 0.3 Å, their ceiling is 0.97, and rank 1 reaches 0.945 and 0.487.
   Single strands of 5–12 nucleotides come out 2–8 Å from their bound shape, because a free single strand
   has no one bound shape until a protein gives it one.
2. **The site is found even when the pose is not.** The footprint lands on the experimental interface with
   an F1 of 0.97 (median), 0.8 or better for 12 of 15 and 1.00 for seven. On a predicted RNA this is the
   output to use: *which nucleotides this protein covers*, not the atomic pose.
3. **Choosing the conformation is the weak step.** Where there was more than one model to choose from, the
   docking picked the one nearest the bound RNA in only **4 of 14**. For U1A it chose a 6.0 Å model when a
   1.7 Å model was in the ensemble (ceiling 0.48 against 0.94) — and its own best kept pose, DockQ 0.889,
   sits on that better model. The ensemble often holds a near-native conformation; the score does not
   reliably point at it. Read the conformation table as *where the poses are*, not as a measurement of
   which shape the cell uses, and look past its first row.

## 4. Reading these numbers

* Sections 1 and 2 are **bound docking**: both molecules come from the experimental complex, so their shapes
  already fit. That is the upper bound of the method; section 3 is nearer to practice.
* One run, one seed. The search is deterministic, so the numbers repeat exactly; they are not a distribution
  over seeds.
* The scoring weights were not fitted to this set, and the knowledge-based contact table was counted from
  PDB complexes whose protein families were excluded from it (`tools/build_rnp_potential.py --exclude`).
* DockQ compares a pose with one experimental structure. A protein that binds RNA in more than one way, or
  an NMR ensemble whose first model is not representative, is judged against one arrangement only.
* The predicted-RNA run used the engine's default settings. A user who predicts more models, or who has
  probing data to reweight the ensemble, starts from a better set of conformations than this.
