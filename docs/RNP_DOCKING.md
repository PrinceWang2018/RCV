# RNA–protein docking in RCV — what it does, and what it was measured at

*Package 0.7.8, engine `rnafold3d.rnp`. Experimental: read §5 before using a number from it.*

An RCV ensemble is a set of 3D conformations of one RNA with the secondary structure of each one
annotated. That is more than a docking program is usually given, and this package is built around the one
thing it adds: **an RNA is not one rigid body.** Its helices are rigid, repeatable and the part a
prediction gets right; its loops, bulges, junction linkers and free ends move, are the part a prediction
gets wrong, and are where a sequence-specific RNA-binding protein reads the bases. The two are treated
differently at every step.

---

## 1. What a run does

The RNA is the receptor (RCV owns it) and the protein is the partner that is placed against it.

1. **The stem/loop split** (`rnp/rnaside.py`). Every nucleotide of a conformation is labelled from the
   pairs of that conformation: `stem` (in a Watson–Crick helix, pseudoknotted helices included) or one of
   `hairpin`, `internal`, `bulge`, `multi`, `exterior`.
2. **The global search** (`rnp/fftdock.py`). Both molecules are drawn on a 1 Å grid (coarser, up to 2.4 Å,
   when a large protein against a large RNA would otherwise need a grid of several gigabytes); the RNA's surface
   layer is worth +1 and its interior a large negative number, and the correlation of the two grids scores
   every translation of one orientation in a single FFT pair (Katchalski-Katzir, as FTDock and ZDOCK do
   it). Two departures from the standard recipe, both from the RNA:
   - **the interior penalty is not uniform**: −15 inside a helix, −3.5 inside a loop or a free end, since a
     loop can swing out of the way and a helix cannot. This is a soft core put exactly where the RNA is soft;
   - **electrostatics are in the first pass**: the RNA's Coulomb potential is correlated with the protein's
     charges in the same transform, which keeps the protein's positive face towards the backbone.
   Orientations come from a deterministic quasi-uniform set over SO(3) (900 / 2,600 / 6,000 for quick /
   standard / thorough: about 22°, 18° and 13°).
3. **Refinement before ranking** (`rnp/dock.py`). A placement from a grid is 10–20° out, and at 15° out the
   exact score of a *correct* pose is already a wall of overlap — which is why ranking the grid's output by
   an atomistic score throws the right answer away. Every start is refined first: a soft pass (a quarter of
   the overlap penalty) that lets the pose turn into place, then a hard pass. 60–400 starts per conformation.
4. **The loops move** (`rnp/flexloop.py`). At the interface, the search turns O3′–P, P–O5′, O5′–C5′
   and C3′–O3′ backbone bonds. For a loop followed by fixed RNA, a damped least-squares fit adjusts the
   remaining torsions to recover the downstream phosphate and sugar positions. Every anchor atom must
   return within 0.05 Å before the loop move can be accepted. The geometry used for scoring and PDB export
   has the downstream RNA pinned to its input coordinates.
5. **Every conformation** (`dock_ensemble`). The same is done against each conformation of the ensemble, and
   the answer to *which shape of this RNA does the protein bind* is which conformation scores best, next to
   where the RNA-only prediction ranked it.

## 2. The score

`rnp/score.py`. Physical terms in the form the compound docking of `rnafold3d.screening` uses, so that the
two share their shape and units: two contact Gaussians, overlap (down-weighted for flexible nucleotides),
hydrogen bonds, **salt bridges** (a positive side-chain nitrogen against a phosphate oxygen — the
interaction that holds most protein–RNA complexes together), hydrophobic contact, **stacking** of an
aromatic side chain or an arginine guanidinium on a base face, screened electrostatics, desolvation, and
metal coordination. Their weights are set, not fitted: one good interaction of each kind weighs about as
much as one hydrogen bond.

One term is counted from data: the **knowledge-based contact potential** (`rnp/potential.py`,
`data/rnp_contacts_v1.npz`). For every pair (amino acid, nucleotide group: phosphate / sugar / base) and
every distance shell between 0 and 12 Å it holds the log-odds of that pair at that distance against the
same shell with the labels drawn from their own frequencies. It is counted by
`tools/build_rnp_potential.py` from **385 protein–RNA complexes of the PDB at 3.0 Å or better, one per
30 %-identity protein family, with the families of this document's benchmark excluded** (415,904 pairs).
It reproduces what the literature describes: Arg and Lys favourable against the phosphate at 4.5–7.5 Å,
Phe and Tyr strongly favourable against a base face below 4.5 Å and unfavourable against the phosphate,
Asp and Glu unfavourable against everything in an RNA.

A second, smaller table holds, per amino acid, whether it is found against a **helical** or a
**single-stranded** nucleotide more often than that set of RNAs offers. Every residue type is found at
loops more often than at helices, because an interface sits at a loop; that shared offset says nothing
about which residue prefers what and is removed, so only the differences between residues are kept. In the
order it measures them, Phe, Cys, Val, Ile, Met, Thr and Tyr prefer unpaired RNA most, and Lys, Glu, Arg,
Asn and Asp least — aromatics read bases, the basic residues grip the backbone wherever it is.

**The score is a ranking of poses. It is not an affinity, it is not in kcal/mol, and a pose is not a
prediction that this protein binds this RNA.**

## 3. What is reported

Per pose, and split into the **stem** part and the **loop** part of the interface: buried surface area
(Shrake–Rupley), atom contacts, hydrogen bonds, salt bridges, interface nucleotides and residues, the
single-stranded share of the interface, and the score of the stem half and the loop half computed on their
own. Per run: how many starting points of the search ended in each pose (a site found from many starts is
one the search agrees on), the **footprint** — how often each nucleotide is touched among the kept poses —
and the **mapping score**, the F1 of that footprint against an expected site (an IUPAC motif, a list of
nucleotides, or a structure element).

`rnp/report.py` also answers the two questions an ensemble makes possible:

* **which conformation**: the conformations next to their docking score and the rank the RNA-only
  prediction gave them, with the margin to the next one;
* **what the protein does to the RNA**: what the fold pays to keep the bound site single-stranded
  (ViennaRNA, the ensemble free energy with that site forced open minus the unconstrained one), how much
  the pinned nucleotides move across the ensemble against how much the helices move, and what the
  reliability index (§ *Reliability* of the user guide) says about the part of the RNA the protein covers.
  A loop that is pinned by a protein is more defined than the same loop alone — that is a statement about
  the complex, not a new prediction of the free RNA.

## 4. The benchmark

`benchmark/rnp/dock_benchmark.py`. Fifteen complexes of **splicing factors with the intron elements they
read**, because that is one field, and because between them they cover the two things an RNA offers a
protein: a stem-loop whose loop carries the sequence (U1A on U1 snRNA stem-loop II, U2B'' on U2 stem-loop
IV, Nova-2, U1-70K) and a single strand with no structure of its own (the polypyrimidine tract, the branch
point, an exonic splicing enhancer, a UG repeat). Scoring is the standard of the field: fraction of native
contacts, interface RMSD, ligand RMSD and **DockQ** with the four CAPRI classes.

The archived bound, ablation and predicted-RNA results are in `benchmark/rnp/results/README.md`.
The bound routine in `dock_benchmark.py` calls `dock_conformation` directly. Loop re-sampling runs
one level higher, in `dock_ensemble`, so that routine alone cannot measure the contribution of loop
re-sampling. A paired v0.7.8 validation exercises the ensemble entry point and evaluates the refined
RNA coordinates of each pose. It also measures the displacement and bond-length error at each loop
junction. [Loop refinement measurements](../benchmark/rnp/results/loop_refinement.md)

## 5. Limits — read this before using a number

* **The protein is rigid and is docked in the shape the file gives it.** Side chains do not move. A domain
  taken from a complex is already in its bound shape; an unbound structure or a model is not, and that is
  the usual reason a run fails on a case where the answer is known.
* **The RNA moves only where RCV says it may.** Helices are rigid by construction. If the real complex
  deforms a helix, this cannot find it.
* **A short single strand is the hard case.** A 6-nucleotide tract has almost no shape for a shape-based
  search to hold on to, and the benchmark shows exactly that split between the two kinds of target.
* **A conformation chosen here is the one that fits best among those RCV predicted**, which is not the same
  as the conformation the cell uses — and the choice is the weakest step of the method. Measured on this
  benchmark with the RNA predicted from its sequence: given several models, the run picked the one nearest
  the bound RNA in **4 of 14**. For U1A it chose a model 6.0 Å from the experimental RNA when a 1.7 Å model
  was in the same ensemble, and its own best kept pose sat on the better one. Read the conformation table
  as where the poses are, and look past its first row.
* **On a predicted RNA, the RNA is usually the limit.** The benchmark computes a *ceiling* per target — what
  a perfect pose on that predicted RNA would score — and its median is 0.55, i.e. *medium* at best. Where
  the RNA is predicted within half an angstrom the docking follows it; a free single strand of 5–12
  nucleotides comes out 2–8 Å from its bound shape, because it has no one bound shape until a protein gives
  it one. The **footprint** is what survives this: it lands on the experimental interface with a median F1
  of 0.97 even where the pose is wrong, so on a predicted RNA read *which nucleotides are covered*, not the
  atomic pose. The prediction's own reliability in the loops (typically half that of the helices) is the
  limit of any statement about a loop's bound shape.
* **Nothing here is an affinity.** Two poses can be compared; a pose and a dissociation constant cannot.
* The scoring weights were not fitted to the benchmark. The contact potential was counted from complexes
  whose protein families are not in it.

## 6. Running it

    # from the command line
    rnafold3d rnpdock --rna ensemble.rcv --protein u1a.pdb --protein-chains A \
        --exhaustiveness standard --motif AUUGCAC --out run.json --out-pdb complex.pdb

    # in the viewer
    Tools ▸ RNA–protein docking… (user guide §8.8)

    # the contact potential, rebuilt from the PDB
    PYTHONPATH=src python tools/build_rnp_potential.py select --exclude <benchmark ids> …
    PYTHONPATH=src python tools/build_rnp_potential.py download
    PYTHONPATH=src python tools/build_rnp_potential.py count
    PYTHONPATH=src python tools/build_rnp_potential.py fit

    # the benchmark
    PYTHONPATH=src python benchmark/rnp/dock_benchmark.py fetch
    PYTHONPATH=src python benchmark/rnp/dock_benchmark.py run --out benchmark/rnp/runs/standard
    PYTHONPATH=src python benchmark/rnp/dock_benchmark.py report --runs benchmark/rnp/runs/standard
