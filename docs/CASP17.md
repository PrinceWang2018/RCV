# CASP17 RNA: what the best methods did, the physical rules behind it, and what RCV 0.7.7 takes from it

Written for RCV 0.7.7 (engine `rnafold3d` 2.6.0), December 2026. The benchmark itself is in
[`benchmark/casp17/`](../benchmark/casp17/results/README.md); this page explains the choices.

Sources: the official CASP17 result tables (published 30 November 2026,
<https://predictioncenter.org/download_area/CASP17/results/>); Joshi et al., *Improved global accuracy in RNA
structure prediction with Nucleo* (Das lab, <https://daslab.stanford.edu/assets/pdfs/Nucleo.pdf>, code
<https://github.com/RNA-Structure-AI-HHMI/nucleo>); the CASP17 abstracts of the other groups; the write-ups of
the Stanford RNA 3D Folding Kaggle competitions (parts 1 and 2). Numbers of other groups are quoted from these
sources; numbers of RCV are measured here. Where a statement is my reading and not a result of a source, it
says so.

## 1. The result

Ranking of the RNA monomer category, computed from the official table (`rna_monomers.csv`, 52 targets, model 1,
sum of z-scores of the TM-score):

| Rank | Group | What it is | Mean TM-score, model 1 |
|---|---|---|---|
| 1 | DASLAB_AI_HHMI_SRV | Nucleo with an AI agent that prepares the inputs (Das lab) | 0.595 |
| 2 | DASLAB_HHMI_BASE | Nucleo, frozen pipeline (Das lab) | 0.563 |
| 3 | Yang-Server | trRosettaRNA2, AlphaFold 3, Boltz-2, Protenix, RNAPro and FARFAR2 models, clustered and ranked | 0.536 |
| 4 | KAGGLE2_AYPY_HHMI | second place of the Kaggle competition, part 2 | 0.504 |
| … | DASLAB_HHMI_PROTENX1 | Protenix v1 as published (the starting point of Nucleo) | 0.479 |
| … | BASELINE | CASP's baseline server | 0.429 |

Human groups predicted 17 of the targets: Vfold 0.610, DASLAB_AI_HHMI 0.613 on those.

Two things stand out. First, the gap between a stock deep-learning model and the winner (0.48 → 0.60) is as
large as the gap CASP16 showed between the methods of 2024 and nothing at all on hard targets. Second, the
median TM-score of model 1 is below 0.35 on most targets without a close relative in the PDB (designed RNAs,
aptamers and ribozymes from selection experiments): for those, no method has the global fold.

## 2. Why Nucleo won

Nucleo is AlphaFold 3 as re-implemented in Protenix (about 400 million parameters), trained further for RNA.
The paper measures each addition on its 60 evaluation targets (mean TM-score of the best of five models):
AlphaFold 3 0.40, Protenix 0.49, the Nucleo fleet 0.59, after CASP 0.62.

| Addition | Gain in TM-score | What it supplies |
|---|---|---|
| RNA sequence alignments (rMSA) | +0.05 to +0.06 | covariation: which positions pair, including long-range and tertiary pairs |
| Self-distillation on 815,064 predicted structures, of which 782,561 are RNAs of the Ribonanza-2 chemical-probing set, kept only when the predicted base pairs agree with the DMS/2A3 reactivities or with the Rfam consensus (F1 ≥ 0.7) | +0.03 to +0.04 | secondary structure that experiment confirms, for sequences the PDB does not have |
| A fleet of five checkpoints × three seeds × five samples, the top model of each checkpoint | +0.04 to +0.07 | decorrelated attempts: when one is wrong, another may not be |
| 3D templates, loose automatic search | about 0 | — |
| 3D templates, strict rule (after CASP): local identity ≥ 0.9 over ≥ 25 aligned nucleotides, or 80% of a shorter chain | +0.02 over all, +0.04 to +0.06 on the 21 targets that have such a template | the fold of a relative |
| The agent: reads the literature and the PDB for the target, curates the alignment and at most four templates, turns published or predicted base pairs into contacts | +0.03 to +0.04 | mostly better templates (16 targets, mean +0.08) and, as often, *no* templates |
| Relaxation in OpenMM (Amber14, GBn2) | 0 in TM-score, +0.02 lDDT | local geometry |

How the inputs enter the network matters for what can be carried over to a physics model:

* **Templates are distances only.** Up to four templates are given as C1′–C1′ distances between aligned
  nucleotides (binned and raw), with no orientations. The network decides how far to follow them.
* **Base pairs are contacts.** A dot-bracket structure, pseudoknots included, is turned into pairs of
  nucleotides marked "in contact" (C1′–C1′ below 12 Å) or "far" (above 60 Å). A known or predicted pseudoknot
  is therefore the same kind of input as a nested helix.
* **Chemical reactivity** is an input (per nucleotide and pairwise) and an output: the network also predicts
  the reactivity profile, which ties the structure to an experiment that exists for almost a million RNAs.
* **Physical admissibility is a gate, not a score.** Before ranking, models are rejected for a clash score
  above 30, wrong ribose stereochemistry or bent bases. Ions are removed except where they are part of the fold
  (ion riboswitches, the cations in a G-quadruplex channel, structural zinc).

What the agent changed, in the paper's own examples:

* SAMURI ribozyme: 0.42 → 0.75 by **removing** the templates the automatic search had found.
* GOLLD RNA: 0.34 → 0.84 by finding the family by name, which the sequence search missed.
* A designed pseudoknot (gRNAde, PDB 10ZT): 0.37 → 0.60 by giving the predicted pseudoknot pairs as contacts.
* Its instruction about templates: a structure of the same molecule is trusted; *"Do not pad with unrelated
  templates"*. Automatic templates were removed for 25 targets.

And what did not work:

* **Choosing among its own models.** Ranking by the network's confidence (pLDDT, pTM) *"does no better than
  choosing five at random"*. The gain of the fleet comes from having different attempts, not from knowing
  which is right.
* **Designed and selected RNAs** remain the hardest group.

## 3. The other leading methods

| Method | Approach | What decides its accuracy |
|---|---|---|
| Kaggle competitions, parts 1 and 2 | Template-based modelling won both. Templates within 30% of the query length; gaps filled with fixed geometry (C1′–C1′ 5.95 Å between neighbours, 10.2 Å between i and i+2, nothing closer than 3.2 Å), the pull towards the template weakened in proportion to (1 − template similarity). AyPy: base-pair probabilities of EternaFold as a pair input; the medoids of the two largest clusters as final models | a template when there is one; consensus instead of a score for selection |
| RNAPro | Protenix with RNA alignments, RibonanzaNet2 features and template distograms | the same ingredients as Nucleo |
| Yang-Server | models from six programs, five clusters, ranking by RNArank and template similarity | many decorrelated attempts, clustering |
| Vfold (human group, best on its 17 targets) | physics and knowledge: Vfold2D → 3D motif templates for loops and junctions (Vfold3D, VfoldLA) → coarse-grained replica-exchange sampling (IsRNA) → sampling of helix arrangements at junctions with non-canonical pairs, stacking and loop–loop contacts (RNAJP) → all-atom refinement; selection by energy and clustering | the arrangement of helices at junctions and loop–loop contacts, sampled explicitly |
| LaRNAl / R3FOLD | no deep learning: a secondary structure (SQUARNA) and 3D templates (Infernal) merged into one distance matrix, coordinates by multidimensional scaling | the closest relative of RCV's approach |

## 4. The physical rules behind the gains

Each line is a rule about RNA that a method above uses, whatever its machinery. This is my summary; the
numbers in brackets are the evidence quoted above.

1. **The fold of a close relative is the best prior there is, and a distant one is worth nothing.** Conserved
   3D structure follows sequence only at high local identity (strict rule: +0.04 to +0.06 where it applies;
   loose rule: 0; removing loose templates helped on 25 targets). Corollary: a template must be found by
   *local* evidence (≥ 0.9 identity over ≥ 25 nucleotides), not by a global alignment, because constructs are
   rearranged: circularly permuted, placed in scaffolds, truncated.
2. **A template gives distances, not coordinates.** What is conserved between relatives is which nucleotides
   are near each other; the parts between them adapt. Weight the template by how similar it is, and let the
   physics build the rest.
3. **Secondary structure is more reliable than any tertiary prediction, and tertiary structure is built on
   it.** Every method that gained used better base pairs: covariation, chemical probing, or a 2D program
   trained on probing data.
4. **A pseudoknot or loop–loop helix is the cheapest tertiary restraint.** A few crossing base pairs between
   two loops fix the relative position of two domains (designed pseudoknot 0.37 → 0.60; Eterna PK90: Nucleo
   0.69 against a median of 0.35). Unpaired strands of junctions and hairpin loops that are complementary
   should be assumed to pair.
5. **Compactness comes from specific contacts, not from a general pull.** Coaxial stacking at junctions,
   tetraloop–receptor and loop–loop contacts decide the arrangement of helices (Vfold's junction sampling).
   A radius-of-gyration term can only choose among arrangements that the sampling has produced.
6. **Several different hypotheses beat one refined hypothesis.** The energy or confidence of a model does not
   tell which global fold is right; a set of decorrelated models (with and without template, with and without
   pseudoknot, different 2D) is how the best methods hedge (+0.04 to +0.07), and clustering picks more reliably
   than a score.
7. **Local geometry is a filter.** Clashes, wrong ribose chirality and bent bases mark a model as unusable;
   fixing them does not improve the fold (relaxation: 0 in TM-score).
8. **Ions and ligands shape pockets, not folds**, with known exceptions (ion riboswitches, G-quadruplexes).

RCV already works by rules 2, 3 and 7: templates enter as C4′ distance restraints with tolerances that grow with
distance, the 2D hypotheses come first, and every model passes a geometry validation. Section 5 says what
0.7.7 adds for rules 1, 4 and 6 and what was measured.

## 5. What RCV 0.7.7 takes from this

RCV is a physics and template method without a neural network, an alignment of homologous sequences or
training on probing data. Of the gains in section 2, the ones it can use are those about templates (rule 1),
about secondary structure before tertiary structure (rule 3) and about pseudoknots (rule 4). Every change was
measured on development data from the structure library before any CASP17 number was looked at again; CASP16
was re-run afterwards as the untouched check. The four designed CASP17 targets with a PDB entry were used to
*find* what was wrong (the missed pseudoknot, the junction arrangement), so their numbers in the benchmark are
not blind for 0.7.7; this is said again where they are reported.

### 5.1 Adopted

**Templates found by local evidence, in any order (rule 1).** `templates.rearranged_blocks`,
`PredictConfig.template_rearranged`. The collinear alignment of a query to a template is extended by blocks
in another order along the template when a block has at least 25 aligned nucleotides of which at least 90% are
identical (the strict rule of the Nucleo paper). All parts are one template: the distances between the blocks
are restraints too, so the parts are placed against each other as in the template.

* CASP17 R2429 is such a case: a group I intron in permuted order (query 22–188 is template 9KGH 98–264, query
  231–322 is template 1–92). Coverage by the template 48% → 75%; TM-score of model 1 against the stand-in
  reference 0.44 → 0.80 (section 5.4). This target is where the rule was found, so it is not a blind result.
* Leave-one-out over 300 library chains: the rule fired once, for a true rearranged construct (7LJY against
  7JNH); no false block.
* 3D models: in-silico circular permutations of 13 library chains that have a template of the same molecule (`benchmark/template_permuted.py`; cut in a hairpin loop, ends joined by 3–6 A): TM-score of model 1 0.378 → 0.680 (+0.302, 95% interval +0.224 to +0.372), best of five 0.421 → 0.698; 12 chains better, none worse, same run time. Before, the second part came in as a
  separate template: each part right in itself, nothing placing them against each other.

**Remote relatives are aligned by their helices (rules 1 and 3).** `PredictConfig.template_refine`
(`'segments+snap'`), two steps in `templates.py`:

1. *Alignment of a relative in several segments* (`_sw_segments`): the structure-aware alignment continued
   before and after its best segment, as the sequence alignment already was. A relative whose two domains
   are joined by a different linker is aligned in both domains.
2. *Helix registers of remote relatives* (`snap_helices`): for a template that sequence alone does not prove
   (E-value above the limit, accepted because its secondary structure fits), a template helix whose pairs fall
   on query residues that cannot pair is moved, as a block and by at most three positions per strand, to the
   nearby register where the query forms it. Helices are what distant relatives conserve; the alignment
   between them is the uncertain part.

Measured on the structure library (`benchmark/template_selection.py`, leave-one-out, chains released since
2021, templates only from earlier entries):

| 916 chains | Engine 2.5.0 | 0.7.7 |
|---|---|---|
| Queries with a template | 657 | 661 |
| Value of the first-ranked template (TM-score of the aligned template atoms against the experiment) | 0.428 | 0.431 (+0.002, 95% interval +0.000 to +0.005; 17 better, 6 worse) |
| First-ranked template worth ≥ 0.45 | 478 | 480 |

The rule is narrow: it changes the first template of about 3% of the queries and leaves the others alone.

3D models were built for the 25 chains of 40–140 nt whose first template or its alignment the two steps
change (`benchmark/template_models.py`, selection `v077_affected_remote.json`; the other chains get the
same template as before):

| 25 chains the rule changes | Engine 2.5.0 | 0.7.7 |
|---|---|---|
| TM-score of model 1 | 0.429 | 0.478 (+0.048, 95% interval +0.004 to +0.098; 11 better, 3 worse) |
| Best of five | 0.451 | 0.504 (+0.053, +0.012 to +0.101; 12 better, 3 worse) |
| Model 1 built from a template | 21 | 25 |

Four chains get a template they did not have (model 1 +0.12 to +0.43); the two largest losses are −0.17 and
−0.14. The scope of step 2 (remote relatives only) was chosen on the alignments of these same chains, see
5.2; the 3D models are a second measurement, not a second sample.

On the standard set of 48 chains with a template (the set every engine version is checked on), where the rule
changes little: model 1 0.605 → 0.607 (+0.002, 95% interval +0.000 to +0.006; 2 better, none worse), best of
five 0.622 → 0.624.

### 5.2 Tested and not adopted

**The template's secondary structure corrected by the query (rules 2 and 3).** On CASP17 R2317 and R2318
(glycine riboswitches, templates with 70–74% identity) the secondary structure built from the template had
isolated pairs and a folding energy of +18 and +2 kcal/mol, while the query's own minimum free energy
structure (−32 and −39 kcal/mol) was almost the structure of the best CASP models. Two steps were written
for this: *helix completion* (`complete_helices`: a pair that continues a template helix is added when the
query residues can pair and the template has them at pairing distance, or when it fills a hole of one
position) and *release* (`hypothesis(release=True)`: a residue whose template pair did not come across is no
longer forced unpaired nor tied to the template in 3D, and folds by the query's energy). Both do what they
were written for in 2D: over 916 library chains the F1 of the secondary structure built from the first
template against the experimental pairs rises from 0.811 to 0.835 (+0.023, 95% interval +0.017 to +0.030),
with templates below 85% identity from 0.798 to 0.842. The 3D models do not follow. On 48 chains with a
template (`benchmark/template_models.py`), all four steps together: model 1 0.605 → 0.602 (−0.004, −0.011
to +0.003; 4 better, 5 worse). Where completion acted alone (13 chains) −0.010, one chain −0.107; release
alone (2 chains) −0.033, with other steps (11 chains) −0.009. A likely reason, not tested separately: a
residue released from the template loses its distance restraints, and the physics search places it worse
than the template did, even where the template's pairing was wrong. Both steps exist (`template_refine='all'`) and stay off.

**Helix registers for every template.** Step 2 of 5.1 was first applied to all templates. On the 116 library
chains whose first template or alignment it changes, the value of the first template (TM-score of the
aligned template atoms against the experiment) rose by 0.019 (−0.002 to +0.042; 35 better, 30 worse), and
all of the gain came from remote relatives: seven chains that got a template (+0.38) and the 16 whose
template was already a remote relative (+0.014; 8 better, 3 worse). For templates found by sequence the
correction changed nothing on average (60 chains, −0.004; 17 better, 16 worse) and for sequence templates
extended by the structure-aware alignment it was harmful (33 chains, −0.012; 3 better, 11 worse). The
reading: in a template that sequence proves, a helix with one position that cannot pair more often has a
real mismatch than a shifted register. 3D models of 40 of
these chains: model 1 0.569 → 0.576 (+0.007, −0.016 to +0.032; 10 better, 12 worse). Restricted to remote
relatives the rule changes 24 of the 116 (14 better, 6 worse); that is what 5.1 adopts.

**The pseudoknot as contacts (rule 4).** The three designed CASP17 RNAs with the same fold (R2304, R2306,
R2307) have a helix of 4–5 pairs between the strands of their two three-way junctions. RCV's pseudoknot
hypothesis (0.7.5, off by default) proposes exactly this helix for all three. Two ways of giving it to the 3D
search were compared: as base-pair restraints (0.7.5) and as contacts (C1′–C1′ within 12 Å, new). On R2307
both make the models as compact as the experiment (radius of gyration 28 → 24 Å, experiment 23 Å) and
neither makes them more accurate (TM-score 0.23 with, 0.23 without); the helix itself forms in no model. On
14 library chains for which a crossing helix is proposed (`benchmark/pseudoknot_models.py`; right for 7,
wrong for 7): model 1 0.245 without, 0.249 with contacts (+0.005, 95% interval −0.017 to +0.025), 0.252 with
base-pair restraints (+0.007, −0.015 to +0.027). No measurable effect; the option exists
(`--pseudoknots contacts`) and stays off. The reason is visible in the designed targets: the error is already
inside each junction domain (TM-score 0.25 and 0.33–0.41 for the two halves of R2307 taken alone), so a
correct contact between the domains has nothing correct to hold together.

**Choosing models by coaxial stacking.** In the designed targets the helices that meet without an unpaired
nucleotide were not stacked in RCV's models, and the one model of five with the right arrangement in a
junction was not ranked first. Would the engine's stacking term pick better models? On the 20 development
chains without a template (`benchmark/runs/dev_templates/all075`, every valid model scored against the
experiment): the rank correlation of the stacking reward with the TM-score inside a chain is −0.06 (positive in
7 of 16 chains), and ranking by score plus any multiple of the stacking term lowers the mean TM-score of
model 1 (0.2255 → 0.2240 … 0.2097). Not adopted. The same data say what the Nucleo paper says about its own
confidence: the score picks 0.2255, a random model 0.2226, the best of the candidates 0.2631.

**A wider gate for distant templates.** CASP17 R2316 has a template (6DVK, the designed tetraloop–receptor RNA
it was derived from) that RCV does not accept: 20 of 27 template pairs fit the query, 23 after the register
correction, and the rule asks for 90%. Lowering the limit because one blind target would gain is tuning on
the test set; the limit stays where the library calibration of 0.7.4 put it.

### 5.3 What RCV does not have

* **Covariation and probing data at scale.** The largest single gains of Nucleo (alignments, distillation on
  probing data) come from information RCV does not read. RCV accepts an alignment or a reactivity profile from
  the user for one RNA (`docs/RCV.md`); it does not search for homologues.
* **Template-free tertiary structure.** For RNAs without a relative in the library RCV's models have the
  right secondary structure and a TM-score near 0.2–0.3, where the deep-learning methods reach 0.3–0.35 on
  the same targets and nobody reaches 0.5. In the four designed CASP17 targets every leading group also
  misses the first junction domain (RMSD 18–19 Å over 48 nucleotides); they are ahead of RCV in the second.
* **Complexes.** Three of the targets are homodimers (R2305, R2323, R2457); RCV models one chain.

### 5.4 RCV on the CASP17 targets

`benchmark/casp17/` (results in `benchmark/casp17/results/README.md`). Templates released before 27 April 2026;
40 trajectories, five models, 1–16 minutes per target on 15 cores. CASP17 has not released the experimental
structures: five targets have a PDB entry and are scored exactly as CASP scored the groups; eight are scored
against the best submitted model (official TM-score ≥ 0.85), an estimate with a measured error of 0.005–0.05.
The other 21 cannot be scored yet.

| TM-score of model 1 (mean) | RCV 0.7.6 | RCV 0.7.7 | Median CASP17 group | Nucleo (frozen) |
|---|---|---|---|---|
| 5 targets with a PDB entry (four designed RNAs, one ribozyme) | 0.229 | 0.229 | 0.327 | 0.387 |
| 8 targets with a stand-in reference (all have a template) | 0.693 | 0.776 | 0.774 | 0.914 |

Paired over the 13 targets: +0.051 (95% interval +0.000 to +0.115). Three targets changed: R2429 0.44 → 0.80
(the permuted intron, rearranged template), R2351 0.74 → 0.94 (a Tetrahymena ribozyme mutant; a template
found with one block in another order is now ranked first), R2318 0.54 → 0.64 (glycine riboswitch,
multi-segment alignment of 6WLM). The other ten are identical or within 0.003.

How to read this:

* R2429 and R2318 are the targets on which the two rules were found. Their gain shows that the rules do what
  they were written for, not how much a new target gains. R2351 was not looked at before.
* The untouched check is CASP16: 15 targets, model 1 0.501 with 0.7.6 and 0.501 with 0.7.7, best of five
  0.527 → 0.530. No target there has a rearranged or a remote template that the rules change.
* Where there is no template (the designed RNAs), 0.7.7 is 0.7.6: 0.23 against 0.33 for the median group.
  Nothing tested in this version moved that number (5.2).
* With a template RCV is at the level of the median group and 0.14 below Nucleo.

### 5.5 Since then: Nucleo itself, and RCV 0.7.8

Nucleo became public on 9–10 December 2026. [`docs/NUCLEO.md`](NUCLEO.md) compares RCV with it on 21 RNAs
that are blind for both programs and records what the comparison changed in RCV: three faults of models
built on a template in large RNAs, fixed in 0.7.8 (engine 2.7.0), the RNA family as a source of templates
where the search finds none, and an option to start from another program's model (`--template-model`).
CASP17 was not looked at for these changes. The 15 targets with template trajectories were run again with
2.7.0:

| TM-score of model 1 (mean) | RCV 0.7.7 | RCV 0.7.8 | Median CASP17 group | Nucleo (frozen) |
|---|---|---|---|---|
| 5 targets with a PDB entry (four designed RNAs, one ribozyme) | 0.229 | 0.230 | 0.327 | 0.387 |
| 8 targets with a stand-in reference (seven have a template; R2316 has none) | 0.776 | 0.779 | 0.774 | 0.914 |

Paired over the 13 targets: +0.003 (95% interval −0.000 to +0.007). The largest changes are R2318 +0.019 and
R2317 −0.008; the four *Tetrahymena* ribozymes are each 0.001 to 0.004 higher (0.944 to 0.965), and the
targets without a template give the same models. The table of 5.4 says "all have a template" for the eight
stand-in targets; R2316 is modelled without one. Of the three fixes, the third (the kinematic tree,
`docs/NUCLEO.md` 5.8) changes the models of one CASP17 target, R2428, which cannot be scored yet; the family
profiles change none.

## 6. To do when CASP17 releases the experimental structures

Written 2026-12-05. Today 13 of the 34 single-chain RNA targets can be scored (5 with a PDB entry, 8 against
a stand-in); 21 wait: R2301, R2302, R2308, R2314, R2315, R2322, R2323, R2326, R2327, R2328, R2329, R2330,
R2341, R2345, R2365, R2387, R2390, R2428, R2452, R2454, R2457.

**When.** CASP has announced no date. The folder
https://predictioncenter.org/download_area/CASP17/targets/ was empty on 2026-12-05, the last day of the
CASP17 conference (Rome, 1–5 December 2026). For CASP15 the public targets were put there on 20 December
2022, a week after its conference; targets whose authors had not released them followed much later (the
complete set in 2025). So: look from mid-December 2026, then every few weeks; expect part of the targets
first. A target can also become scorable earlier through its PDB entry.

**What to do.**

1. `python benchmark/casp17/compare.py fetch` — it looks in the targets folder first and downloads what is
   there. The file names and layout of the CASP17 archive are not known yet: if nothing is recognised
   although files are listed, `casp_reference_listing` and the unpacking in `cmd_fetch` need a look.
2. `python benchmark/casp17/compare.py verify` — the official scores of submitted models must be
   reproduced on the new references, as for the five PDB targets (difference 0.000).
3. `python benchmark/casp17/compare.py evaluate --runs benchmark/casp17/runs_v077 --runs-prev
   benchmark/casp17/runs_v076` and `paired` with the same folders. The models are stored; nothing has to
   be predicted again. Targets with a real reference leave the stand-in table by themselves.
4. Compare the eight stand-in scores with the real ones: the estimate was given with an error of 0.005–0.05.
5. Update the numbers: section 5.4 and section 1 of this file; `README.md` (*CASP17 (2026)*); a new
   `CHANGELOG.md` entry in the version then current (the 0.7.7 entry stays as it was measured).
6. Remove "the most recent one whose experimental structures are public" where CASP16 is introduced:
   `README.md`, `benchmark/casp16/compare.py`, and on the website the Benchmark section of `site.src.html`.
7. Website: a CASP17 table on the Benchmark page, the accuracy answer of the FAQ, the benchmark paragraph
   of `scripts/seo/llms-full.txt.in` and `BENCHMARK_VERSION` in `scripts/build_site.py`; then
   `python scripts/build_site.py`.
