# Nucleo and RCV: the comparison, what could be learnt from Nucleo, and what RCV 0.7.8 takes from it

Written for RCV 0.7.8 (engine `rnafold3d` 2.7.0), December 2026. Nucleo (Das lab) came first in the RNA category
of CASP17; [`docs/CASP17.md`](CASP17.md) describes the assessment and the rules behind the leading methods.
This page is about Nucleo itself, which became public on 9–10 December 2026: what it is on a computer without
a GPU, how RCV compares with it on targets that are blind for both, and four ways of carrying its knowledge
over into a physics and template method, each tried and measured.

Sources: Joshi et al., *Improved global accuracy in RNA structure prediction with Nucleo*, bioRxiv
10.64898/2026.12.07.771142; the code (<https://github.com/RNA-Structure-AI-HHMI/nucleo>, commit `d5261d6`,
Apache-2.0); the weights (Hugging Face `RNA-Structure-AI-HHMI/nucleo`, release v1.0.3); the evaluation inputs
(`datasets/RNA-Structure-AI-HHMI/nucleo-eval`). Numbers of Nucleo are its published ones unless a line says
"made here"; numbers of RCV are measured here.

## 1. The results in short

* **The comparison** (section 6). 21 RNAs that are blind for both programs: Nucleo's first model has a mean
  TM-score of 0.600, RCV 0.7.8's 0.471. Where RCV finds a template (12 RNAs) the two are close, 0.634 against
  0.700, and RCV is the more accurate one on three, the two largest among them. Where it finds none (9 RNAs)
  it is not competitive, 0.253 against 0.466.
* **What the comparison did for RCV** (5.6 to 5.8). It exposed three faults in models built on a template,
  all in RNAs above about 150 nucleotides: a model was thrown away when one loop could not be closed; the
  last steps of a trajectory undid the fit to the template; and two parts of a template could be left joined
  only through helices that have none, which the fit then bent onto each other. All three are fixed in the
  engine (2.7.0) and act by default; a first fit that does not reach the template, seen in one large rRNA,
  has a rescue (5.9). On 16 library chains of 152 to 210 nucleotides the first model goes from
  0.648 to 0.724; on the evaluation set, together with the family profiles below, from 0.394 to 0.471; on
  CASP16, whose RNAs are small, from 0.501 to 0.504. CASP17, 13 scorable targets: 0.565 to 0.568. No target
  of the two blind CASP sets lost more than 0.01.
* **Nucleo without a GPU** (3). It runs on a laptop CPU, 3 to 9 minutes for one seed up to 165 nucleotides,
  and reproduces its published accuracy when it is given its published alignment (0.591 against 0.590 on 19
  targets). From the sequence alone, which is what a laptop has for a new RNA, it scores 0.43 where it has
  0.51 with the alignment, and RCV 0.40.
* **Four ways of learning from the model, tried** (4). What its pair representation knows beyond the local
  structure comes from the alignment and cannot be taken over without one; the diffusion model is not an
  energy that RCV could use; a predicted structure can be used as a template, and this is now an option
  (`--template-model`): given the Nucleo model made on this laptop, RCV's first model has its fold (TM-score
  0.59 against the experiment for both, on 19 targets) with valid all-atom geometry (80 of 80 models, where
  1 of 80 of Nucleo's pass as written); counting what RCV's models lack against experiments
  (contacts, stacked helices) gave no parameter that makes them more accurate.
* **Remote relatives** (5.2, 5.4). Nucleo reads the family of an RNA from the alignment. RCV now asks the
  family too: profiles of the 172 Rfam families that have a solved member come with the engine, and where the
  built-in search finds no template, a solved member that covers the sequence becomes one. This is on by
  default. Four of 255 library chains without a template get one this way and their first model goes from
  0.25 to 0.52; the yjdF riboswitch of the evaluation set goes from 0.20 to 0.51. With Infernal installed the
  covariance models of Rfam do the same more surely, and also beside a remote template (`--family infernal`):
  a group I intron without a template goes from 0.15 to 0.43, and the evaluation set as a whole from 0.471 to
  0.488.

## 2. What Nucleo makes public, and what it does not

| Public | What it is good for here |
|---|---|
| Code and weights: one default checkpoint (*Nucleo post-CASP*, 1.6 GB), the five checkpoints of the *CASP fleet* (7.7 GB) and two specialists | Nucleo can be run; its trunk, its structure generator and its confidence head can be called one by one (section 4) |
| The inputs of 32 of its 60 evaluation targets (sequences, alignments, templates) and their experimental structures; its per-target scores for all 60 | a benchmark that is blind for Nucleo and for RCV (section 6) |
| The scorer of the paper | RCV's models are scored exactly as Nucleo's were |
| Its CASP17 records: inputs, recipes and submitted models of 25 targets | what was done per target |
| The *agentic playbook*: the written rules its AI agent follows when it prepares inputs and selects models, each with the measurement behind it | rules stated in words; several are about templates and about what an admissible model looks like (sections 4.4 and 5) |

Not public: the training data, among them the 815,064 predicted structures that Nucleo was distilled on ("not
released yet"); the sequence databases and the program (rMSA) that make the alignment of a new sequence; the
template search of its CASP fleet. The alignments and templates of the 32 public targets are given as files.

## 3. Nucleo runs on a laptop CPU

Its documentation asks for Linux with an NVIDIA GPU. The code has a fallback for a computer without one, and
with a CPU-only PyTorch it ran here unchanged (Intel Core Ultra 9 285H, 16 cores, no GPU; the checkpoint loads
with `missing=0, unexpected=0`).

**One setting decides everything.** With the default of one thread per core, the 73-nucleotide tutorial RNA
was not finished after 23 minutes. This processor has six fast cores, eight efficiency cores and two low-power
cores that run about eight times slower, and every parallel step of PyTorch waits for its slowest thread. One
pass through the trunk takes 118 s with 16 threads, 1.3 s with 12, 1.5 s with 6 and 5.2 s with one.

| RNA | Nucleotides | Time, one seed of five models (12 threads) |
|---|---|---|
| tutorial pre-miR-20a (9OBM), alignment of 4,194 sequences | 73 | 2.5 min (of which 45 s to start, 15 s trunk, 89 s structure generation) |
| evaluation targets with alignment and templates | 47–59 | 2.8–3.2 min |
| | 68–81 | 4.3–5.0 min |
| | 100–101 | 4.8–7.1 min |
| | 129 | 6.5 min |
| | 165 | 8.5 min |
| | 198 | 22 min |

Memory: 4–5 GB. The published protocol uses 15 seeds per target (75 structures) and keeps the five with the
highest confidence; one seed is what the table times.

**It is the same Nucleo.** The tutorial target scores TM 0.54 here (documented: 0.536). Nineteen of the 21
evaluation targets were predicted here with their published inputs (one seed, five models; the two GOLLD RNAs
of 378 and 476 nucleotides were left out for their run time); the first model has a mean TM-score of 0.591
against the experiment, the published first model (chosen among 75 structures) 0.590 on the same targets,
with a mean absolute difference of 0.022 per target, and the overall fold is right for the same 15 of 19.

**What a laptop does not have** is the alignment of a new sequence: rMSA searches RNAcentral and the NCBI
nucleotide collection, which are not part of the release. The evaluation targets come with their alignments;
for another RNA Nucleo runs on the sequence alone. That was measured here on the 14 targets up to 198
nucleotides (`tools/specs/nucleo_post_casp_seqonly.yaml`: the post-CASP checkpoint with the alignment and the
templates switched off): first model 0.43 against 0.51 with the alignment, the overall fold right for 6 of 14
targets against 10. The natural RNAs lose most (0.44 against 0.57 for the six of them; the raiA RNA 9E75 falls
from 0.82 to 0.27), the designed and selected ones little (0.42 against 0.46). RCV on the same 14 targets:
0.40 (0.36 with the engine as in 0.7.7).

**Relaxation is part of a Nucleo prediction.** Its documentation says that raw structures "carry clashes and
strained covalent geometry" and that the model after an OpenMM energy minimisation is what is to be reported
as Nucleo. OpenMM runs on the CPU: 15 s per model on one core for these targets (at most 43 s), moving the
atoms by 0.23 Å on average. Section 4.3 checks the geometry before and after.

Setup used here (kept outside the repository, in `~/.rcv/benchmarks/nucleo/`): Python 3.11, `torch==2.7.1`
from the CPU wheel index and the other packages of Nucleo's `environment.yml` except the CUDA ones; run with
`OMP_NUM_THREADS=12 LAYERNORM_TYPE=openfold` and `--dtype fp32 --triangle_attention torch
--triangle_multiplicative torch` (`fleet_predict.py` sets the last two by itself).

## 4. Four ways to learn from the model, tried

The question was whether the knowledge inside Nucleo can be moved into RCV, which has no neural network at run
time: from its attention, from its diffusion model, from its predicted structures, or as energy parameters.

### 4.1 From the pair representation: which nucleotides the model puts near each other

What Nucleo "knows" about a sequence before it builds any structure is in the pair representation of its
trunk; its distogram head turns that into a distribution of the distance between every two nucleotides. A
forward hook reads it without running the structure generation (`tools/nucleo_trunk.py` beside the checkout),
which takes 15 s for 73 nucleotides.

The maps were made for the 17 evaluation targets up to 270 nucleotides, once from the sequence alone and once
with the alignment of the evaluation, and compared with the experimental structures
(`benchmark/nucleo_eval/distance_maps.py`, `benchmark/pair_sources.py`). Two nucleotides count as predicted
together when the map gives a probability above 0.5 that they are closer than 8 Å.

| Read from | Base pairs right (F1) | Pairs of pseudoknots found | Of the K most probable tertiary contacts, real |
|---|---|---|---|
| ViennaRNA, minimum free energy (where the RCV engine starts) | 0.61 | none (nested structures only) | – |
| RCV's pseudoknot option (one crossing helix, off by default) | 0.64 | 19% | – |
| Nucleo map, sequence alone | 0.71 | 56% | 40% |
| Nucleo map, with the alignment | 0.79 | 81% | 55% |

A tertiary contact is a pair of nucleotides within 8 Å in the experiment that is neither a base pair nor next
to one, at least six nucleotides apart; K is their number in the experiment. Natural RNAs (9): base pairs
0.55 (ViennaRNA), 0.64 (sequence alone), 0.78 (alignment); tertiary contacts 43% and 69%. Designed and
selected RNAs (8): base pairs 0.67, 0.78, 0.79; tertiary contacts 36% and 39%: for them the alignment adds
nothing, there being no relatives to align.

Which contacts does the map know? Sorted by how far apart the two nucleotides are in the secondary structure
(steps along the chain or across a base pair), the share of the experiment's contacts that is found:

| Tertiary contacts of the experiment (17 targets) | Number | Nucleo map, sequence alone | Nucleo map, with alignment | Nucleo model 1, with alignment | RCV 0.7.8 model 1 |
|---|---|---|---|---|---|
| next to a helix (up to 3 steps) | 135 | 59% | 79% | 84% | 45% |
| inside one loop or junction | 159 | 37% | 58% | 74% | 47% |
| around one junction (4–6 steps) | 123 | 20% | 54% | 66% | 38% |
| long range (more than 6 steps) | 246 | 11% | 54% | 64% | 47% |
| all | 663 | 29% | 60% | 71% | 45% |

(A contact counts as found in a 3D model when the two nucleotides are within 8 Å in it. On the 14 of these
targets for which Nucleo was also run from the sequence alone, its first model has 37% of the contacts, RCV's
40%. RCV's column is that of 0.7.8; with the engine as in 0.7.7 it read 36%, 35%, 24%, 29% and 31%: the fixes
of 5.6 to 5.8 brought back the contacts that the templates carry.)

What this says about "learning the rules of interaction from the model":

* **From a sequence alone the network knows the local structure, not the long-range one.** It finds 59% of the
  contacts beside helices and 11% of the long-range contacts. A rule of molecular interaction that the network
  had learnt and could apply to any sequence would show here; it does not.
* **The long-range knowledge arrives with the alignment** (11% to 54%), that is, from evolution: positions that
  vary together, and families the network has seen during training.
* **Where RCV stands.** Its first models hold more of the contacts (45%) than Nucleo's map from the sequence
  alone (29%), most clearly the long-range ones (47% against 11%), which RCV gets from templates. What it lacks
  is local: the contacts beside helices, 45% against 59% from the sequence alone and 84% in Nucleo's models.
  These are the places where a helix goes on beyond its last Watson–Crick pair, by a non-canonical pair or by
  stacking on the next helix (section 4.4 counts the stacking). On designed RNAs, which have no relatives,
  the maps stay where they are and Nucleo's own 3D models are its weakest (first model 0.47 on the eight
  designed and selected targets, 0.68 on the natural ones).
* **Part of that information needs no network.** The alignments of RNA families are public (Rfam), with
  covariance models and consensus structures; section 5 uses them for templates and measures what the
  consensus structure gives (base pairs 0.56 to 0.75 and 63% of the pseudoknot pairs on the targets that are
  in a family).

Not built: the map as restraints for RCV's own search. The complete model of Nucleo holds the same information
in a form the engine already reads (4.3), and the map alone saves less than half of the time (60 s of 153 s
for 73 nucleotides).

### 4.2 From the diffusion model: an energy landscape

The structure generator is a denoiser: given noisy coordinates and the trunk's representation it returns
cleaner ones, and the difference is the slope of a landscape. Two facts limit what can be taken from it.

* The landscape belongs to one sequence. It is conditioned on the trunk's representation of that sequence at
  every step; there is no force field in it that could be lifted out and applied to another RNA.
* As a judge of RCV's own models it would address the wrong problem. On the 18 development chains without a
  template the first model of RCV has TM 0.229, a random one of its candidates 0.225 and the best of them
  0.270 (section 4.4): the right fold is not among the candidates, so a better judge can gain 0.04 at most.
  And a computer that can run the judge can run Nucleo itself.

Not pursued further for these reasons. What the generator gives directly is its structures, which is 4.3.

### 4.3 From predicted structures: 3D restraints

**New in the engine (2.7.0): a model from another program as a template.** `rnafold3d predict
--template-model FILE` (`PredictConfig.template_models`, `extmodel.py`) takes a 3D model of the query from
any source, a Nucleo or AlphaFold 3 prediction, a homology model, an earlier run. It enters the search the way
a library template does: its canonical base pairs are the secondary structure, its C4′–C4′ distances are
restraints with a tolerance that grows with the distance, its torsions start the chain, its atoms guide the
final fit, and crossing pairs become base-pair restraints. The other hypotheses keep their share of the
trajectories, so the ensemble still holds alternatives.

**Measured** on the 19 targets of the evaluation set for which Nucleo was run on this laptop with its published
alignment (section 3). RCV was given the first of Nucleo's five models and nothing else new
(`compare.py run --template-models`, then `compare.py follows`):

| 19 targets | Mean TM-score of the first model | Models that pass RCV's all-atom validation (16 targets, 80 models) |
|---|---|---|
| RCV 0.7.8 by itself | 0.441 | 80 of 80 |
| Nucleo on this CPU, its first model as written | 0.591 | 1 of 80 |
| ... after its own energy minimisation | | 61 of 80 |
| **RCV given that model** | **0.591** | **80 of 80** |

The first model of RCV is built on the given model for all 19 targets and agrees with it to a TM-score of 0.985
on average (0.90 for the 32-nucleotide aptamer, 0.95 to 1.00 for the others). Against the experiment it scores
what the given model scores (difference +0.000, 95% interval −0.002 to +0.003). Compared with RCV by itself
that is +0.15 (17 targets better, 2 worse). The two that are worse show what the option does: for the xanthine
aptamer 9M6C and the Mango scaffold 9NAM, RCV's own template gives a better model (0.65 and 0.63) than the
Nucleo model made here (0.53 and 0.53), and the given model is still put first. The geometry is where RCV adds
something: Nucleo's models as written fail the validation for overlapping atoms and bond angles, and a quarter
still fail after its own minimisation.

**Without an alignment**, which is the case of a new RNA on a laptop (the model Nucleo makes from the sequence
alone; 14 targets up to 198 nucleotides): Nucleo's first model scores 0.429, RCV given it 0.428, RCV by itself
0.399. The first model gains little (11 targets better, 3 worse: where RCV has a good template of its own, a
sequence-alone model in first place costs, 0.77 to 0.27 for the raiA RNA 9E75). The five models, though, now
hold the models of both programs, and the best of five rises from 0.43 to 0.50 (95% interval of the gain
+0.03 to +0.12). The two programs fail on different RNAs.

What this is and is not: the first conformation then has the fold of the given model, right or wrong. The
accuracy is Nucleo's; RCV adds exact bond geometry, its validation, and the alternative conformations.

A second form of the same idea needs no Nucleo at run time: a library of predicted structures of RNA families
that have no experimental structure, used as templates. Nucleo was itself trained on such a set (2,129 Rfam
families, 13,914 families of the Weinberg database), which is not released; making one here would take about
three weeks of this computer's daytime. Not done; the mechanism for it exists (section 5.2 finds the family, a
predicted structure would be one more chain of the library).

### 4.4 From the model to energy parameters: where RCV's physics departs from real RNA

Nucleo has no energy terms to read off. What it has in words is its playbook, whose selection rules name
physical properties of an admissible model. `benchmark/shape_descriptors.py` measures six of them on
experimental structures and on RCV's models (26 development chains, every valid candidate of the run
`all075`; 18 chains have no template):

| Property (18 chains without a template) | Experiment | RCV, all candidates | RCV, model 1 |
|---|---|---|---|
| Radius of gyration / (5.5 N^⅓ Å) | 0.95 ± 0.09 | 1.07 ± 0.14 | 1.12 |
| Nucleotides within 12 Å of a nucleotide (chain neighbours left out) | 2.2 | 1.1 | 1.0 |
| Unpaired nucleotides outside hairpin loops whose base touches no other base | 30% | 75% | 74% |
| Nucleotides whose base touches no base at all | 3.6% | 16% | 14% |
| Consecutive bases stacked | 70% | 61% | 65% |
| Helix ends stacked on another helix | 22% | 17% | 19% |

RCV's models without a template are too open: half the contacts of a real RNA, and three quarters of the
unpaired nucleotides of junctions and internal loops left without a partner, where the playbook's rule (and
the experiment) is that nearly every base is engaged. The one Nucleo model compared on the same axes (9CFN)
is at the experimental values (radius ratio 0.89 against 0.83; contacts 2.8 against 2.3; RCV 1.37 and 0.6).

Does this give a term for the score? Not as a filter: choosing the best-scored candidate among those inside
the experimental range of any of the six properties changes the first model by −0.003 to +0.003. Inside one
chain the more compact candidates are not the more accurate ones (rank correlation of the contact number with
the TM-score −0.16, negative in 9 of 17 chains). This repeats what 0.7.7 found with pseudoknot contacts: a
model can be made as compact as the experiment without becoming more accurate, because what is missing is the
specific tertiary structure, not compactness. No energy parameter was changed.

Two further counts of the same kind, made for this comparison:

* **Helices that continue each other.** Where a strand passes from one helix into the next without an unpaired
  nucleotide, the two helices are stacked on each other in 60% of 2,072 such places of the experimental
  structures of the library (`benchmark/junction_stacks.py`; with one unpaired nucleotide between them 14%,
  with two 5%, with more almost never). RCV's models built without a template have the stack in 24% (CASP17),
  43% (CASP16) and 28% (development chains) of these places; its models built from a template in 60%. Two
  causes: the junction shapes that the engine copies from unrelated library structures carry the stack in 31%
  of the draws, and for junction shapes that are not in the library (14 of 71 places on CASP17, large
  multi-helix junctions) the models have it in 7%. But again accuracy does not follow: on the four development
  chains that have candidates of both kinds, those with all the stacks of the experiment score −0.003 against
  those with none.
* **Which contacts the models lack**, by the classes of 4.1: RCV's first models have 45% of the contacts that
  lie next to a helix (Nucleo's models 84%), 46% of those inside one loop (74%), 36% of those around one
  junction (66%) and 48% of the long-range ones (64%). The long-range ones RCV has from templates; where it
  has no template it has few of any class. The largest gap is the most local one: nucleotides one to three
  steps beyond the last pair of a helix, which in the experiment stay close to the helix (a non-canonical
  pair, a stacked base) and in RCV's models swing away. This is the term to look for next; nothing was
  changed for it in 0.7.8.

## 5. What the comparison exposed in RCV itself

Putting RCV on Nucleo's evaluation set showed three things that have nothing to do with neural networks.

### 5.1 The benchmark library hid earlier structures

The template library keeps one structure per class of equivalent molecules (the best-ranked one of the BGSU
list, and the best one released before 1 May 2024 for CASP16). Under another cutoff date the best-ranked
structure of a class can be too new and an earlier structure of the same molecule, which a predictor would
have had on that day, is not in the library at all. `tools/build_template_library.py --dated-supplement`
collects these: every class member that was the best-ranked one of its class at some date and is not in the
library (745 chains of 355 classes since 2021, 11 MB). `Library.extend` appends them; `allowed()` admits one
only under a cutoff date and only when no better-ranked member of its class is admitted. Without a cutoff the
library is as before, so the installed program does not change; the file is not shipped. The E-value of a hit
keeps counting the residues of the main library, so a search under a cutoff scores as it did.

Effect: none on CASP16 and CASP17 (no target gets another template). On the Nucleo set four targets get the
template that existed before them: the GOLLD RNAs 9LEC and 9LEL (9L0R, the same molecule) and the raiA RNAs
9E74 and 9E75 (9ELY). For the two raiA RNAs this changes nothing that can be measured, because another
structure of the family is in the library anyway: first model 0.60 and 0.78 without the supplement, 0.60 and
0.77 with it. For the two GOLLD RNAs it is the difference between a template and none. Without the supplement
the search finds nothing for them (their hypotheses were listed, the 3D runs not repeated; the free models of
9LEL score 0.12 to 0.15), and with it they are the two targets on which RCV is ahead of Nucleo by most (0.84
and 0.68 against 0.73 and 0.65). A predictor working on the day before their release would have had 9L0R.

### 5.2 Remote relatives: templates through the covariance model of the family (2.7.0, optional)

For the yjdF riboswitch 9EBP the library holds a solved relative (8UIW, released two years earlier) that the
built-in search does not find: the two sequences agree in 64% of their nucleotides and the search, which
aligns by sequence and predicted secondary structure, has no significant hit. Rfam knows both as members of
the family *azaaromatic*; its covariance model says which positions correspond.

`rnafold3d predict --family auto` (`PredictConfig.family`, `family.py`): when Infernal and Rfam are installed,
the engine finds the family of the query (`cmscan`, the family's own threshold), the library chains of that
family (`cmsearch`, once per family, cached), aligns both to the model (`cmalign`) and joins the two
alignments at the consensus positions. The result enters the template step as an alignment from outside; from
there on the template is used as any other (date rule, gates on coverage and on base pairs that can form,
ranking, fit).

**When it is used.** Not always: for close relatives the built-in alignment, which follows the two sequences
themselves, is as good or better. The rule was set on 916 library chains released since 2021, each searched
against the structures released before it (`benchmark/template_selection.py --family`; the value of a
template is the TM-score its aligned residues reach on the experimental structure of the query):

| First template of the built-in search | Chains | Value before | With the family alignment | Better / worse |
|---|---|---|---|---|
| none | 8 | 0 | 0.40 | 8 / 0 |
| identity below 0.65 | 14 | | +0.25 to +0.31 | 11 / 0 |
| identity 0.65–0.8 | 57 | | +0.035 | 23 / 6 |
| identity 0.8 and above | 288 | | +0.004 | 14 / 6 |

The engine uses the family alignments when the built-in search found no template or a first template below
70% identity (`template_alignments_below`). Under this rule the first template changes for 17 of the 916
chains, from 0.350 to 0.557 on average, 12 better and none worse; over all 916 the mean rises from 0.431 to
0.435 (95% interval +0.002 to +0.007).

**In 3D** (`--family infernal`; the targets of the blind sets on which the rule lets the covariance models act;
first model / best of five):

| Target | nt | RCV 0.7.8 as it comes | With the covariance models | Template through the family |
|---|---|---|---|---|
| 9K9G, *Anabaena* pre-tRNA-Leu with its group I intron | 334 | 0.15 / 0.25 (no template) | **0.43 / 0.43** | the group I intron of 2RKJ, 58% identical over 55% of the chain, with a tRNA-Leu (2BTE) for the rest; 9KGH |
| 9EBP, yjdF riboswitch | 81 | 0.51 / 0.54 (through the profiles of 5.4; 0.20 without any family) | 0.56 / 0.56 | 8UIW, 64% identical over 93% |
| 9KGG, T4 td intron | 267 | 0.59 / 0.61 | 0.61 / 0.61 | 9MQT and 7YGA beside 2RKJ |
| 9K9J, *Anabaena* group I intron | 251 | 0.68 / 0.68 | 0.68 / 0.68 | 2RKJ as a third template |
| CASP17 R2317, glycine riboswitch | 129 | 0.55 / 0.57 | 0.58 / 0.58 | 6WLM, the template the built-in search has, aligned through the family |

Three of the five gain, none loses; over the 21 RNAs of the evaluation set the mean of the first model would
be 0.488 where it is 0.471. The largest gain is the RNA the profiles leave alone: a group I intron whose solved
relatives cover half of it. For CASP17 R2318, where the rule does not let the family act (first template 74%
identical), switching the rule off changes nothing (0.658 both ways). No CASP16 target is acted on.

What it needs and what it cannot do. Infernal (BSD licence) and Rfam (CC0; `Rfam.cm` 330 MB, and
`Rfam.seed.gz` for the pseudoknot annotation) are not part of RCV and Infernal has no Windows build, so on
Windows the option works under WSL only. A family without a solved member gives no template; a designed RNA
belongs to no family.

Fairness of the test. The covariance models are those of Rfam 15.1, built between July 2024 and November
2025. They decide only which residues are aligned; the 3D templates are restricted to the date as always. For
CASP16 the models are later than the cutoff, but there the rule lets them act on no target.

### 5.3 The family also knows the secondary structure

The consensus structure of an Rfam family, laid onto a member by `cmalign` (`family.Bridge.consensus`; the
pseudoknots come from the seed alignment), is a better starting point than the folding energy
(`benchmark/pair_sources.py`). On the nine targets that are in a family whose model was built before their
structure was known:

| Base pairs read from | Right (F1) | Pairs of pseudoknots found |
|---|---|---|
| ViennaRNA, minimum free energy | 0.56 | none |
| RCV's pseudoknot option | | 7% |
| the family's consensus structure | 0.67 | 63% |
| the consensus kept, the rest of the chain folded by ViennaRNA | 0.75 | 63% |

Two targets were left out of this count because Rfam rebuilt their family models in October 2025, after
their structures had been released in July (salivarius-1 for 9G4Q, DUF2693-FD for 9G4R; pair F1 1.00 and
0.83): there the family is not blind. Nucleo's own training used the same source: its distillation set from
Rfam was filtered by agreement with the Rfam consensus structure.

The engine does not use the consensus structure yet. All nine targets have a template once 5.1 and 5.2 are
in place, and a template brings its own pairs.

How much would the right secondary structure be worth in 3D? An upper bound was measured on the ten targets of
the evaluation set for which the built-in search has no template: predicted without templates, once from
RCV's own secondary structures and once with the base pairs of the experiment given (`compare.py run
--templates off --structures`). First model 0.247 and 0.284 (+0.037, 95% interval +0.004 to +0.073; nine
better, one worse), best of five 0.290 and 0.317; Nucleo has 0.47 on these ten. So the secondary structure is
a small part of what is missing without a template, about 0.04 of 0.22; the rest is the arrangement of the
helices in space. The run shows a cost as well: the experimental structures hold more multiloops and
long-range helices than the predicted ones, and fewer trajectories end in a valid model (3 of 40 for the
334-nucleotide intron, 9 to 21 of 40 for three others).

### 5.4 The family without Infernal: profiles inside RCV (2.7.0, on by default)

Infernal has no Windows build, and RCV is mostly used on Windows. The family profiles (`profiles.py`,
`--family profiles`, the default) carry a lighter form of the same knowledge inside the engine, made once from
the seed alignments of Rfam 15.1 (CC0; `tools/build_family_profiles.py`, Infernal is not needed for it either):

* **What is stored.** For each of the 172 Rfam families that have a chain in the template library: the
  profile of its seed alignment (log-odds of the four nucleotides per consensus column, and what a deletion and
  an insertion cost there), its consensus structure, and the consensus column of every residue of its library
  chains (1,146 chains). 0.21 MB.
* **Finding the family** (`scan`). The query is aligned to every profile at once, a local alignment of sequence
  against profile, in bits; 0.1 s. Against all 4,216 families of Rfam the same scan takes 0.3 s for 80
  nucleotides, and the best wrong family reaches about 24 bits.
* **Aligning to it** (`align`). The best families are aligned again with the structure: the profile scores plus,
  for every column, how well the query's own pairing probabilities fit the consensus state of that column, with
  the engine's own aligner in several collinear segments; a helix whose pairs fall on nucleotides that cannot
  pair is moved by up to three positions. Sequence alone was not enough: with it the yjdF template 8UIW was
  lost (its pairs fell out of register), with the structure it is kept.
* **Accepting it** (`assign`). At least 30 bits; at least 8 standard deviations above the score of the same
  nucleotides in random order (simple repeats and homopolymers, which score by composition alone, are left out
  this way and by a check of their complexity); and at least 75% of the family's base pairs able to form where
  the alignment puts them.
* **Templates.** Two residues on the same consensus column are aligned to each other. The result is used under
  a stricter rule than the covariance models: only where the built-in search finds no template at all
  (`PredictConfig.family_profiles_below`), and only when the alignment covers 60% of the sequence
  (`family_profiles_min_coverage`), which is what the built-in search asks of a remote relative. Both limits
  come from the tests below.

Measured against Infernal on the 916 library chains of 5.2 (each against the structures released before it):

| | Infernal (5.2) | Profiles | Both (`auto`) |
|---|---|---|---|
| Chains put into a family | 469 | 575 | |
| ... with an earlier chain of the family to align to | 440 | 520 | 573 |
| The same family, where both name one | | 384 of 387 | |
| Of the residue pairs Infernal aligns, the same in the profile alignment | | 93% (median 94%) | |
| First template: better / worse under its rule | 12 / 0 | 4 / 0 | 13 / 0 |
| Value of the first template, all 916 | 0.431 to 0.435 | 0.431 to 0.433 | 0.431 to 0.435 |
| ... for the chains without a template before | 0 to 0.40 (8 chains) | 0 to 0.52 (4 chains) | 0 to 0.42 (9 chains) |

**The two limits.** Without them the profiles changed the first template of ten chains. Four had a remote
template of the built-in search already: a 5.8S rRNA gained (0.67 to 0.85), two moved by +0.01 and +0.03, and
a 5S rRNA whose built-in template was good lost (0.92 to 0.82). A profile aligns less surely than a covariance
model, so beside a template of the built-in search it is not used. The other six had no template, and these
were predicted in 3D without and with the profile alignment (`benchmark/template_models.py`, labels `famp_off`
and `famp_on`):

| Library chain without a template | nt | Profile template covers | First model without | with |
|---|---|---|---|---|
| 2′-dG-III riboswitch (8KEB) | 72 | 93% | 0.29 | **0.61** |
| Rhinovirus C15 replication element (8VMA) | 88 | 91% | 0.38 | **0.60** |
| yjdF riboswitch (9EBV) | 81 | 88% | 0.19 | **0.52** |
| U6 snRNA of a trans-spliceosome (9IF7) | 100 | 92% | 0.13 | **0.36** |
| RsmZ RNA with its proteins (7YR7) | 118 | 58% | 0.21 | 0.22 |
| Coxsackievirus B3 cloverleaf (8DP3) | 90 | 39% | 0.28 | 0.25 (best of five 0.48 to 0.28) |

The four whose template covers the chain gain 0.22 to 0.33. The two others gain nothing: in RsmZ the solved
relative has the same stem-loops in another arrangement, and for the cloverleaf it is one stem-loop of four.
One stem-loop is not a template: the engine builds that helix anyway, and the trajectories it takes are lost
to the free search. Two CASP16 targets say the same (stem-loop II of the HIV-1 RRE, R1209 and R1296; the
profiles align 29 of their 72 nucleotides to a structure of one hairpin, 1I9F): first model 0.34 to 0.23 and
0.31 to 0.27. Hence the second limit; with it the profiles give four of the 255 library chains without a
template one, worth 0.52 on average, and change nothing else among the 916.

Where the two differ. A profile knows the sequence of a family and where its pairs are; a covariance model also
scores the pairs themselves. Families whose members share a fold and little sequence are found and aligned less
well by the profile: group I introns, some tRNAs (30 of the 53 chains that only Infernal aligns), the large
ribosomal RNAs. In the other direction, Rfam's threshold is set for a whole member of the family, and a
fragment falls below it: the stem-loop II of the HIV-1 RRE (72 of 337 columns), single-guide RNAs against the
tracrRNA family (21 of the 133 chains that only the profiles align), the SARS-CoV-2 SL5 against the 5′ UTR of
the sarbecoviruses. The profile search is local and finds these. `--family auto` uses both: the profiles under
their rule, and Infernal as well where it is installed, under its own (5.2); for a chain both align, the
alignment of the covariance model is taken.

**On by default.** The profiles need nothing installed, take 0.1 s, and under their rule they act only where
RCV would otherwise have no template. In the three blind sets that is one target, the yjdF riboswitch 9EBP
(81 nt): the profiles name the family (RF01764, 57 bits) and align the one earlier structure, 8UIW (68%
identical over 88% of the chain); the first model goes from 0.20 to 0.51 and the best of five to 0.54, where
Nucleo has 0.53. This target is not blind for the profiles: the yjdF family is the example on which the
alignment step was completed (above). For the *Anabaena* group I intron 9K9G the profiles find the family and six solved
introns, each covering 32 to 58% of the chain, and leave them unused; that RNA gets a template only through
the covariance models (5.2). No other target of the evaluation set, of CASP16 or of CASP17 changes: either it
has a template of the built-in search, or no family with a solved member is found, or (R1209, R1296) the
solved member is too small a part.

### 5.5 Models relaxed with OpenMM could not be read

OpenMM writes mmCIF files without label numbering (`label_seq_id` is "." in every row, the residue numbers
are in `auth_seq_id`). RCV's reader took such a file for a set of ligands and found no RNA chain. Every model
relaxed with OpenMM is written this way, among them all relaxed Nucleo models and many relaxed AlphaFold 3
models. Fixed in the reader (`structure_io._mmcif_model`): a file without any label number takes its residue
numbers from the author column. Files with label numbers are read as before.

### 5.6 Template models were thrown away at the last step (fixed in 2.7.0)

The first run on the evaluation set showed two targets where RCV had a template and did not use it: the T4 td
intron (9KGG; template 2RKJ, 65% identical over 71% of the chain) and the GOLLD RNA with tRNA (9LEL; template
9L0R, identical over 71%). Their first models came from the free search and scored 0.18 and 0.12, where Nucleo
has 0.92 and 0.65. All 28 trajectories built on the template had been rejected, each for the same reason, *loop
closure failed*. Counted over the 21 targets:

| Trajectories (engine as in 0.7.7) | Number | Valid | Rejected: a loop could not be closed | Rejected: other |
|---|---|---|---|---|
| built on a template | 308 | 92 (30%) | 200 (65%) | 16 |
| free search | 532 | 430 (81%) | 58 (11%) | 44 |

The earlier runs have it too: 45% of the template trajectories of the CASP17 run of 0.7.7 (R2323 and R2351 kept
no model of their first template), 15% of CASP16, 6% of the 48 library chains used in development. It grows with
the size of the RNA, because one loop is enough to lose the model, and the development set has no chain above
140 nucleotides.

**Why.** The engine builds helices as rigid blocks and closes every loop exactly (0.03 Å). A template can place
two helix ends where the loop between them only just reaches, or does not reach: the template has a slightly
different helix, or one more nucleotide in that loop. The search then leaves the loop with a small gap, held
open by the template restraints. Measured on saved states of such trajectories: in 9NAM a 2-nucleotide loop has
to span 18.6 to 19.3 Å between C4' atoms, close to the most two nucleotides can span; the loop's own torsions
get within 0.07 to 0.17 Å of closure and no further, and growing the loop again never closes it (0 of 200
attempts). For that the whole model was dropped.

**The fix** (`loops.joint_close`, on by default, `PredictConfig.closure_rescue`). When a loop of a template
trajectory cannot be closed, the rest of the chain gives way: every torsion that moves one end of the loop
against the other takes part, and so do the torsions of the other loops that this would open. The loops are
closed together by Gauss–Newton steps, each chosen to move the atoms as little as possible. On the saved states
this takes 2 to 6 steps and 1 to 8 seconds, and moves the model by 0.1 to 1.5 Å (RMSD after superposition).
Free trajectories are not touched, so a target without a template gives exactly the models it gave before
(checked on 9G4R and 9CFN: the five files are identical byte for byte).

**Rescued models rank second.** A first version ranked the rescued models by score like the others, and 9E75 got
worse (first model 0.76 to 0.69). With every valid model of that run scored: the models of the first template
that closed by themselves have a mean TM-score of 0.71, those that needed the rescue 0.61, and the rescued ones
have the *lower* score (they fit more of the template restraints, by having left one loop open). A loop held open
by the restraints marks a search that ended in a strained state. So within a template the models that closed by
themselves come first, and the rescued ones after them; they lead only where a template has no other model.

**What it gives by itself** (eight of the eleven template targets were run with this fix alone, before the
fix of 5.7 was added): the template trajectories that end in a valid model go from 90 to 168 of 224, and those
lost to loop closure from 124 to 1. The T4 td intron gets its template back: first model 0.18 to 0.50, best of
five 0.60 (six valid template models, where there had been none). The first model of the other seven targets
is the same as before, by the ranking rule. A run takes 10 to 25% longer on these targets, because the
trajectories that used to stop at the failed loop now go on through refinement and validation.


### 5.7 The end of a template trajectory threw the fit to the template away (fixed in 2.7.0)

With the template models back, a second question could be asked of them: does a model built on a template
actually follow it? For the small RNAs, yes. For the large ones, no:

| First model (engine as in 0.7.7) | Template restraints met | RMS deviation from the template distances | Atoms moved by the final Cartesian fit |
|---|---|---|---|
| 9E74, 255 nt (template 9G7C, 79% identical) | 22% | 24.4 Å | 10.2 Å |
| 9NAM, 129 nt (9DID, 90%) | 42% | 13.1 Å | 8.9 Å |
| 9E75, 165 nt (9ELY, 76%) | 44% | 10.8 Å | 12.4 Å |
| 9LEC, 378 nt (9L0R, identical) | 49% | 6.1 Å | 7.9 Å |
| 9G4J, 334 nt (3IGI, identical) | 57% | 4.3 Å | 6.7 Å |

A template model of 9NAM scored 0.46 where the template alone, laid on the experiment, is worth 0.59.

**Where it is lost.** One trajectory of 9NAM, with the template restraints measured after every stage: 24.3 Å
before the first fit, 2.5 Å after it, 1.7 Å at the end of the search. Then the final closure grows a 12-nucleotide
loop again from the loop library (3.8 Å), and the last step, the clash relief, relaxes seven loops and the two
chain ends by their clashes and torsions alone: 14.3 Å. A second trajectory goes from 1.6 Å to 28.7 Å, a
trajectory of 9E74 from 2.8 Å to 30.5 Å. The Cartesian refinement that follows pulls the atoms back onto the
template, by 12 to 22 Å, and what comes out is strained: the second 9NAM trajectory was rejected for its bond
angles and chirality. Over all valid template models of the first run, 73% of the loops of seven or more
nucleotides had been grown again at the final closure (5% in free trajectories), and the loop residues that
were grown again lie at a median of 9 Å from the experiment, those that kept their shape at 5 Å.

**The fix** (`PredictConfig.template_loops = 'keep'`). From the final closure on, the loops and chain ends of
a template model move only under the template restraints: a loop that closes with close contacts is closed again
from its own shape (the restrained closure that the growth stage already uses), and the relief counts the
restraints in the score of every move. The same two trajectories of 9NAM now end at 1.7 and 1.6 Å, the
Cartesian fit moves the atoms by 3.4 and 2.8 Å, both are valid, and the second scores 0.62. One trajectory
each of 9E74 and 9LEC, tried the same way: 0.59 (first model before: 0.47) and 0.85 (0.82).

**A valid model comes first.** A model that keeps the shape of its template also keeps the overlaps that the old
relief used to remove by moving things away, and a long loop can be left with a hundred of them. On the first
longer library chains tried (141 to 250 nucleotides), 32 of 77 template trajectories were rejected for this, and
two chains lost every template model. Two things were added. The Cartesian regularisation, which removes
overlaps while holding every atom near its place, is repeated up to three times for these models: one pass
typically left a single bond angle out of range, and the second pass repairs it. And when a model still fails
validation, the trajectory is finished once more from the state the search left, the way 2.6.0 finished it;
such a model is valid but follows its template loosely, so it ranks after the models of the same template that
kept their shape.

**Decided on library chains, before the blind sets were run again** (`benchmark/template_models.py`: chains
of the template library predicted from structures released before them, their own entry excluded):

| Library chains with a template | Engine as in 0.7.7 | Engine 2.7.0 | Difference (95% interval) | Better / worse by more than 0.02 |
|---|---|---|---|---|
| 16 chains of 152 to 210 nt: first model | 0.648 | **0.724** | +0.077 (+0.027 to +0.136) | 8 / 1 |
| ... best of five | 0.665 | 0.737 | +0.073 (+0.022 to +0.136) | 7 / 1 |
| ... first model built on a template | 14 of 16 | 16 of 16 | | |
| 48 chains of 40 to 140 nt: first model | 0.607 | 0.608 | +0.001 (−0.002 to +0.004) | 2 / 1 |
| ... best of five | 0.624 | 0.629 | +0.005 (+0.002 to +0.009) | 6 / 0 |
| ... template trajectories that end valid | 488 of 528 | 527 of 528 | | |

On the longer chains, the largest gains: a 5.8S rRNA 0.51 to 0.86, a chain that had no valid template model
0.15 to 0.43, three chains from 0.70–0.88 to 0.92–0.95. One chain lost 0.04 (0.93 to 0.89). Of 176 template
trajectories, 135 ended as kept models, 24 as models finished the old way and 17 were rejected (two chains of
this set have the tree of 5.8; with the old tree the counts are 133, 24 and 19 and the means the same to the
third decimal). With the engine as in 0.7.7, 91 were valid and 85 rejected: 38 for a loop that could not be
closed, 35 for bond angles and chirality after the long pull of the Cartesian fit, 12 for other reasons. The
run takes 12% longer.

On the 48 shorter chains the faults hardly mattered, and the first models are as accurate as they were; what
changes is that 527 of the 528 template trajectories now end in a valid model (520 keeping the shape of their
template), where 40 were lost, 34 of them to a loop that could not be closed. The best of five is 0.005
higher (six chains better, none worse) and the run takes 17% longer, because those 40 now run to the end.

**On the evaluation set** (the eleven targets with template trajectories; first model / best of five):

| Target | nt | Engine as in 0.7.7 | Closure rescue alone (5.6) | Engine 2.7.0 | Nucleo, published | Template alone |
|---|---|---|---|---|---|---|
| 9M6C | 32 | 0.65 / 0.65 | 0.65 / 0.65 | 0.65 / 0.65 | 0.65 / 0.67 | 0.65 |
| 9E9Q | 101 | 0.55 / 0.55 | 0.55 / 0.55 | 0.55 / 0.55 | 0.59 / 0.61 | 0.53 |
| 9NAM | 129 | 0.46 / 0.48 | 0.46 / 0.48 | **0.63** / 0.63 | 0.51 / 0.53 | 0.59 |
| 9E75 | 165 | 0.76 / 0.77 | 0.76 / 0.76 | 0.77 / 0.78 | 0.82 / 0.83 | 0.72 |
| tC19Z | 198 | 0.35 / 0.35 | 0.35 / 0.35 | 0.36 / 0.36 | 0.44 / 0.46 | 0.34 |
| 9K9J | 251 | 0.69 / 0.69 | 0.69 / 0.69 | 0.68 / 0.68 | 0.84 / 0.85 | 0.58 |
| 9E74 | 255 | 0.47 / 0.48 | 0.47 / 0.48 | **0.60** / 0.60 | 0.92 / 0.92 | 0.56 |
| 9KGG | 267 | 0.18 / 0.18 | 0.50 / 0.60 | **0.62** / 0.62 | 0.92 / 0.92 | 0.57 |
| 9G4J | 334 | 0.75 / 0.75 | not run | 0.77 / 0.79 | 0.80 / 0.80 | 0.76 |
| 9LEC | 378 | 0.82 / 0.82 | not run | 0.84 / 0.86 | 0.73 / 0.76 | 0.85 |
| 9LEL | 476 | 0.12 / 0.15 | not run | **0.69** / 0.69 | 0.65 / 0.65 | 0.68 |
| **mean of the 11** | | **0.527** / 0.534 | | **0.650** / 0.654 | 0.715 / 0.727 | |

"Template alone" is what the first template is worth when its aligned residues are laid on the experiment
(TM-score of the C4' atoms, normalised like the others; an estimate, the models are scored on C1'): what a
pure copy would reach. Before, the models of 9NAM and 9E74 were below it by 0.13 and 0.09; now every model
is at the level of its template or above it, the part without a template being modelled.
Over all 21 targets the first model goes from 0.394 to 0.458 and the overall fold is right for 11 instead
of 9 (with 5.8 and the family profiles of 5.4, which came after this run, the final figures of section 6 are
0.471 and 12). Of the 308 template trajectories, 244 now end in a valid model (92 before): 219 kept the
shape of their template and 25 were finished the old way; 137 of the 244 needed the closure rescue. The eleven
runs take 143 minutes together where they took 115. The largest RNA shows what is left to do: for 9LEL
(476 nt) one template trajectory of 28 passed validation, the others kept overlaps between the part built on
the template and the part built without one, with either ending. That one model is the first model. Section
5.8 is about these 27.

These eleven are not all blind for the fixes: the closure fault was found on 9KGG, 9LEL and 9E75, the lost fit
on 9NAM and 9E74. The longer library chains above were used to decide, and the two safeguards ("a valid model
comes first") were added because of what the first of them showed. CASP16 and CASP17 were not looked at while
the fixes were made. **CASP16** (15 RNAs of 58 to 247 nt, run again with 2.7.0): first model 0.504 against
0.501 with 0.7.7, best of five 0.530 against 0.530; the six targets without a template give the same models,
and none of the nine with a template has a worse first model (the largest change is +0.012). These are small
RNAs, for which neither fault mattered. **CASP17** (the 13 targets that can be scored, `docs/CASP17.md`; the 15
targets with template trajectories were run again): first model 0.568 against 0.565, best of five 0.581 against
0.580. The eight targets scored against a stand-in, seven of them with a template, go from 0.776 to 0.779; the
four *Tetrahymena* ribozymes of 389 to 394 nucleotides, which 0.7.7 already modelled at 0.94 to 0.96, are each
0.001 to 0.004 higher, and the largest changes are +0.019 (R2318) and −0.008 (R2317). The targets without a
template are unchanged. So the two blind sets show what they can show, that nothing got worse; the gain is
where template models had been lost or had drifted from their template, and that is measured on the library
chains and on the evaluation set.

### 5.8 Two parts of a template were joined through helices that have none (fixed in 2.7.0)

After the two fixes one target stood out. For 9LEL (476 nt) 27 of the 28 trajectories built on the template
were still rejected, each with 800 to 2,500 atoms overlapping, whichever way the trajectory was ended. Its
template (9L0R) is the same RNA in another complex with 71% of it resolved: it has nothing for a hairpin of 40
nucleotides (64–103) and nothing for the last 98, which fold into four hairpins.

**Where the overlaps are.** One of these trajectories, with the atom pairs closer than 2.2 Å counted after
every stage and split by whether the two residues have a template: after the first search 848, of which 530
between two residues *without* a template; the helices 415–433 and 452–468 lay on top of each other. A second
search of 10,000 steps over the torsions of the residues without a template alone, added as a test, left 499.
These helices could not move.

**Why.** The engine builds the chain as a tree: helices are rigid blocks, the linkers between them carry the
torsions, and a move of one torsion moves everything beyond it. A multiloop is a ring of helices, so one of its
linkers is left out of the tree and closed afterwards. Which one: the longest, whatever the template says. In
9LEL the large multiloop was opened at a 13-nucleotide linker (258–272) that the template covers. The two
halves of the template (1–258 and 272–378) were then connected only the long way round, through the four 3′
hairpins and the stem that pairs the two ends of the chain, none of which has a template. The fit to the
template holds the two halves where the template has them, and it could do that only by bending what lies
between them: the hairpins were folded onto each other, and none of their torsions could change afterwards
without tearing the halves apart.

**The fix** (`fold.FoldModel(known=)`, `PredictConfig.template_tree`, on by default). With a template, the
linkers between two helices the template places are taken into the tree first, and a multiloop is opened next
to a helix the template says nothing about. The helices of the template stay joined to each other directly;
what has no template hangs on them as free ends and can be searched without moving the template part. Where
this opens the same linkers as before, the tree is kept exactly as it was, so that most predictions do not
change at all: of 648 library chains of 40 to 250 nucleotides with a template (each against the structures
released before it), 19 have a template hypothesis with another tree, 1.7% of all template trajectories. It
grows with the size of the RNA: of 23 library chains of 251 to 450 nucleotides, six, and 17% of the template
trajectories (`benchmark/template_tree.py scan`). Among the blind sets: three targets of the evaluation set
(9KGG, 9G4J, 9LEL), one of CASP17 (R2428) and none of CASP16.

The same trajectory of 9LEL with the new tree: 203 overlaps after the first search (one between residues
without a template), the template restraints met to 2.2 Å at the end of the search instead of 3.6 Å, a valid
model that keeps the shape of its template, in 342 s instead of 530 s.

**Decided on library chains** (`benchmark/template_models.py`, labels `tree_off` and `tree_on`; the 19 chains of
40 to 250 nucleotides whose tree changes, each predicted from structures released before it, with the old and
the new tree):

| 19 library chains (56 to 226 nt) | Old tree | New tree | Difference (95% interval) | Better / worse by more than 0.02 |
|---|---|---|---|---|
| First model | 0.520 | **0.536** | +0.016 (−0.001 to +0.038) | 3 / 1 |
| Best of five | 0.598 | 0.601 | +0.004 (−0.002 to +0.013) | 1 / 0 |
| Template models whose fit to the template atoms failed | 15 of 79 | 8 of 81 | | |
| Run time | 55 min | 52 min | | |

Three chains gain (a pegRNA 0.24 to 0.41, two guide RNAs of Cas enzymes 0.15 to 0.22 and 0.61 to 0.67), one
loses 0.03 (an aptamer, 0.37 to 0.35), and the others move by less than 0.02. A 213-nucleotide rRNA of a
mitochondrial ribosome, the chain of this set that lost most trajectories with the old tree, keeps 10 of 16
where it kept 7 (first model 0.75 and 0.74).

The 19 chains are small for this fault. Of the six longer library chains whose tree changes (251 to 450 nt),
the three whose first template is affected and a tmRNA were run the same way (`tree_long_off`, `tree_long_on`):

| Library chain | nt | Valid trajectories of 16, old → new tree | First model | Best of five |
|---|---|---|---|---|
| Circular intron (9KGH), the molecule of the target 9KGG | 264 | 8 → 12 | 0.61 → 0.60 | 0.61 → 0.61 |
| rRNA of a 60S assembly intermediate (7NAF) | 378 | 0 → 1 | no model → 0.30 | no model → 0.30 |
| rRNA of a mitochondrial ribosome (7PKQ, chain 3) | 393 | 8 → 8 | 0.54 → 0.54 | 0.54 → 0.54 |
| tmRNA (7ABZ) | 363 | 10 → 10 | 0.21 → 0.21 | 0.28 → 0.33 |

Accuracy is the same within 0.004 where both trees give models, and more trajectories survive. The second row
is a prediction that failed altogether, and with the new tree nearly does: this is another fault, 5.9.


**On the evaluation set** (the three targets whose tree changes; the old tree is the run of 5.7):

| Target | nt | Template trajectories that end valid (of 28) | ... keeping the shape of the template | First model | Best of five | Of the five models, built on the template |
|---|---|---|---|---|---|---|
| 9KGG | 267 | 15 → **25** | 7 → 20 | 0.62 → 0.59 | 0.62 → 0.61 | 5 → 5 |
| 9G4J | 334 | 25 → 27 | 24 → 25 | 0.77 → 0.77 | 0.79 → 0.79 | 5 → 5 |
| 9LEL | 476 | 1 → **19** | 1 → 9 | 0.69 → 0.68 | 0.69 → 0.69 | 1 → 5 |

What changes is how many models survive, not how accurate the first one is. The prediction of 9LEL no longer
hangs on one trajectory in 28, and its five models are five models of the template (0.66 to 0.69) where four
had been free models at 0.12 to 0.15. The first models of 9KGG and 9LEL are 0.03 and 0.01 lower than in the
run before, which is within the spread of the models of one template (0.59 to 0.62 and 0.66 to 0.69); the
library chains above are the measure of accuracy, and these three targets are not blind for the fix, which
was found on 9LEL. The run of 9LEL takes 34 minutes where it took 36.



### 5.9 The first fit to the template can fail (rescue in 2.7.0)

One of the longer library chains of 5.8, a 378-nucleotide rRNA of a 60S assembly intermediate (7NAF chain 1;
three templates, identical over 65 to 69% of it), gave no valid model with the old tree and one in sixteen
trajectories with the new. Every model built on a template ended with 1,200 to 3,700 overlapping atoms.

**Where it goes wrong.** A template trajectory begins by setting the torsions of the template, drawing the
others, and fitting all torsions at once to the distances of the template (`search.fit_restraints`,
Levenberg–Marquardt, no torsion moving more than 25° in a step). For this RNA the template distances are 35 to
58 Å (RMS) away at the start and 15 to 36 Å away after the fit, in all eight trajectories looked at: the helices
never arrive where the template has them, and nothing that follows can repair that. A survey of this first fit
(`fit_scan`: three trajectories per template for 14 longer library chains and the 12 template targets of the
evaluation set) shows two kinds: fits that end 0.6 to 7 Å from the template, which the search then tightens,
and these.

**The rescue** (`search.place_on_template`, `PredictConfig.template_placement = 'rescue'`). When the first fit
ends more than 10 Å from the template, the trajectory goes back to where it started and places the helices one
after the other, in the order of the kinematic tree: the torsions of the linker that carries a helix are fitted
to the distances between this helix and the part already placed. That is a problem of a few torsions with a
clear answer, and the residues of the linker are drawn again when the answer stays poor. Then the fit of all
torsions is repeated, and the better of the two results is kept. For the first trajectory of 7NAF: 49.6 Å at
the start, 6.5 Å after the placement (3 seconds), 2.6 Å after the fit, where the fit alone ended at 25.1 Å. The
trajectory, rejected before with 2,100 overlapping atoms, ends in a valid model (TM-score 0.40; the one valid
model of the run without the rescue, from another template: 0.30).

**Measured** on this chain (16 trajectories with the rescue, label `place_on`; without it, the run of 5.8 with
the new tree). The first fit ends 15 to 36 Å from the template in all eleven template trajectories, and 1.8 to
5.0 Å from it after the rescue. The first model is now a model of the first template and scores 0.45; the one
valid model of the run without the rescue came from the second template and scored 0.30. The number of valid
models does not rise: ten of the eleven template trajectories are still rejected at the end for overlaps (760
to 2,240 overlapping atoms; 1,500 to 3,600 without the rescue). This RNA is a piece of a ribosome and a third
of it has no template; what still goes wrong for it comes after the fit and is left for later.

**Why only as a rescue.** Started from the placement, every fit is better and faster: 9KGG 3.6 Å to 1.5 Å, 9LEL
2.1 Å to 1.2 Å. But a trajectory of 9KGG that starts this way ends where the others end (template distances met
to 3.1 Å after the clash relief against 2.8 Å, TM-score 0.60 against 0.61): the search reaches the same state
from either start. So the placement is used where the fit fails, and every other prediction is left exactly as
it is. In the three blind sets that is every prediction: the first fit of each of their 1,008 template
trajectories (36 targets) was looked at, and the largest distance left is 8.0 Å (a *Tetrahymena* ribozyme of
CASP17), most are below 3 Å, none is above the limit.


## 6. The benchmark: 21 RNAs that are blind for both programs

Nucleo's paper evaluates it on 60 RNA-containing structures released after its training data end (30 June
2025). The inputs and experimental structures of 32 of them are public; 21 are a single RNA chain without
protein or DNA, which is what RCV models (`benchmark/nucleo_eval/targets.json`): 13 natural RNAs (riboswitches,
introns, viral elements, the raiA and GOLLD RNAs) and 8 designed or selected ones (aptamers, three computed
designs, a polymerase ribozyme), 32 to 476 nucleotides. CASP16 cannot serve for this comparison: most of its
structures were released before Nucleo's cutoff and are in its training data.

**Rules.** RCV: the sequence only, five models from 40 trajectories, templates and junction shapes only from
structures released before the target itself (the rule of the Nucleo evaluation), the template library with
its dated supplement (5.1). Nucleo: its published scores (the alignments of rMSA, templates under the same date
rule, 75 structures per target, the five with the highest confidence, relaxed). Score: the TM-score of the
Nucleo paper, US-align on C1′ atoms with the residues paired by number, normalised by the experimental
structure. It reads 0.002 to 0.03 higher than the C3′ convention of CASP, so these numbers are not to be
mixed with the CASP16 and CASP17 tables. The scorer here gives the same TM-scores as the scorer of the Nucleo
repository on its own reference files (80 models of 16 targets, largest difference 0.0001).

One detail of the references. A reference holds the observed nucleotides only, and the scorer of the paper
lets US-align place them on the target sequence by their letters. Next to an unobserved stretch that can put a
nucleotide on the wrong side: in the design 10ZT (mol9) A67, which is bonded to C66, is scored as A71 behind
the unobserved loop 68–71; in 10ZU (mol14) C66 as C72; in 9NAM two nucleotides. The tables follow the paper,
so that the numbers compare with the published ones; with the nucleotides numbered by their bonds the same
models score up to 0.016 higher on these three targets (Nucleo's own: 0.531 to 0.547, 0.406 to 0.411, 0.513 to
0.519). The base-pair and contact analyses of section 4 use the numbering by the bonds.

| Targets | n | RCV 0.7.8, model 1 | best of 5 | RCV as in 0.7.7, model 1 | best of 5 | Nucleo, model 1 | best of 5 | Fold right (TM ≥ 0.45): RCV 0.7.8 / as in 0.7.7 / Nucleo |
|---|---|---|---|---|---|---|---|---|
| All | 21 | **0.471** | 0.497 | 0.394 | 0.418 | 0.600 | 0.616 | 12 / 9 / 17 |
| Natural RNAs | 13 | **0.530** | 0.558 | 0.419 | 0.443 | 0.682 | 0.697 | 9 / 6 / 12 |
| Designed and selected RNAs | 8 | **0.375** | 0.397 | 0.353 | 0.378 | 0.466 | 0.483 | 3 / 3 / 5 |

By what RCV has to work with (RCV 0.7.8 against Nucleo on the same targets):

| Targets | n | RCV model 1 | best of 5 | Nucleo model 1 | best of 5 | Fold right, RCV / Nucleo |
|---|---|---|---|---|---|---|
| RCV found a template | 12 | **0.634** | 0.644 | 0.700 | 0.713 | 11 / 11 |
| RCV found no template | 9 | **0.253** | 0.301 | 0.466 | 0.486 | 1 / 6 |

(Eleven templates come from the built-in search and one, for 9EBP, through the family profiles of 5.4. The
engine as in 0.7.7 scores 0.499 on these twelve and 0.254 on the nine.)

Every target (first model / best of five; "Nucleo on this CPU": one seed of five models, with its published
alignment and templates):

| Target | nt | RNA | Origin | RCV model 1 / best of 5 | RCV template (released) | Nucleo post-CASP | Nucleo CASP fleet | Nucleo on this CPU, one seed |
|---|---|---|---|---|---|---|---|---|
| 9cfn | 59 | tlaRNA xrRNA (9CFN) | natural | **0.24 / 0.35** | – | 0.40 / 0.40 | 0.43 / 0.43 | 0.43 / 0.51 |
| 9e74 | 255 | raiA RNA, Nocardioides (9E74) | natural | **0.60 / 0.60** | 9G7C_A (2024-10-30) | 0.92 / 0.92 | 0.84 / 0.84 | 0.92 / 0.92 |
| 9e75 | 165 | raiA RNA, M. pumilum (9E75) | natural | **0.77 / 0.78** | 9ELY_A (2025-04-23) | 0.82 / 0.83 | 0.65 / 0.83 | 0.82 / 0.83 |
| 9e9q | 101 | SARS-CoV-2 SL5 (9E9Q) | natural | **0.55 / 0.55** | 8UYS_A (2023-12-06) | 0.59 / 0.61 | 0.39 / 0.60 | 0.59 / 0.60 |
| 9ebp | 81 | yjdF riboswitch (9EBP) | natural | **0.51 / 0.54** | 8UIW_N (2024-04-10), through the family | 0.53 / 0.57 | 0.48 / 0.54 | 0.56 / 0.56 |
| 9g4j | 334 | O. iheyensis intron D1-3 (9G4J) | natural | **0.77 / 0.79** | 3IGI_A (2009-12-22) | 0.80 / 0.80 | 0.79 / 0.80 | 0.81 / 0.81 |
| 9g4qmono | 52 | salivarius-1 motif (9G4Q) | natural | **0.21 / 0.25** | – | 0.53 / 0.54 | 0.41 / 0.55 | 0.51 / 0.52 |
| 9g4r | 47 | DUF2693-FD motif (9G4R) | natural | **0.31 / 0.31** | – | 0.53 / 0.61 | 0.43 / 0.43 | 0.53 / 0.56 |
| 9hrdmono | 68 | GTP aptamer class V (9HRD) | selected | **0.30 / 0.32** | – | 0.46 / 0.46 | 0.41 / 0.41 | 0.42 / 0.53 |
| 9k9g | 334 | Anabaena pre-tRNA-Leu (9K9G) | natural | **0.15 / 0.25** | – | 0.60 / 0.61 | 0.65 / 0.66 | 0.62 / 0.62 |
| 9k9j | 251 | Anabaena group I intron (9K9J) | natural | **0.68 / 0.68** | 9X6B_B (2026-03-25) | 0.84 / 0.85 | 0.83 / 0.86 | 0.85 / 0.86 |
| 9kgg | 267 | T4 td intron (9KGG) | natural | **0.59 / 0.61** | 2RKJ_C (2008-01-08) | 0.92 / 0.92 | 0.88 / 0.90 | 0.91 / 0.91 |
| 9lec | 378 | GOLLD RNA (9LEC) | natural | **0.84 / 0.86** | 9L0R_G (2025-03-19) | 0.73 / 0.76 | 0.32 / 0.34 | – / – |
| 9lel | 476 | GOLLD RNA with tRNA-Ser (9LEL) | natural | **0.68 / 0.69** | 9L0R_G (2025-03-19) | 0.65 / 0.65 | 0.21 / 0.36 | – / – |
| 9m6cmono | 32 | xanthine aptamer (9M6C) | selected | **0.65 / 0.65** | 9M6E_B (2026-09-16) | 0.65 / 0.67 | 0.29 / 0.52 | 0.53 / 0.62 |
| 9m6dmono | 42 | xanthine aptamer, long P1 (9M6D) | selected | **0.50 / 0.50** | – | 0.55 / 0.58 | 0.47 / 0.47 | 0.58 / 0.60 |
| 9nam | 129 | RNA scaffold with Mango (9NAM) | designed | **0.63 / 0.63** | 9DID_B (2025-04-09) | 0.51 / 0.53 | 0.52 / 0.63 | 0.53 / 0.54 |
| mol13 | 100 | Struct2SeQ design (11EH) | designed | **0.18 / 0.21** | – | 0.24 / 0.26 | 0.26 / 0.28 | 0.25 / 0.26 |
| mol14 | 100 | MPNN-fixbb design (10ZU) | designed | **0.17 / 0.18** | – | 0.41 / 0.44 | 0.26 / 0.32 | 0.41 / 0.42 |
| mol9 | 100 | gRNAde design (10ZT) | designed | **0.21 / 0.33** | – | 0.46 / 0.46 | 0.34 / 0.37 | 0.51 / 0.51 |
| tc19z | 198 | tC19Z polymerase ribozyme (37SO) | selected | **0.36 / 0.36** | 8T2P_B (2024-01-24) | 0.44 / 0.46 | 0.49 / 0.49 | 0.46 / 0.46 |

**Reading.**

* **Nucleo is ahead, by 0.13 on average** (0.600 against 0.471), and gets the overall fold right for 17 of the
  21 RNAs where RCV gets it right for 12.
* **Where RCV has a template the two are close**: 0.634 against 0.700 on those twelve RNAs, the fold right for
  eleven of them with either program. RCV is the better one on three: the two GOLLD RNAs (0.84 and 0.68 against
  0.73 and 0.65), for which an earlier structure of the same molecule exists, and the Mango scaffold 9NAM (0.63
  against 0.51). Nucleo is far ahead on two RNAs whose template is a relative, 79% and 65% identical: the
  raiA RNA 9E74 and the T4 td intron (0.92 against 0.60 and 0.59). It reads the family from the alignment;
  RCV copies one member of it.
* **Where RCV has no template it is not competitive**: 0.25 against 0.47, the fold right for one RNA of nine
  against six. This is the same picture as on CASP17. One of the nine is in a family with solved members that
  cover half of it (the group I intron 9K9G); the family profiles leave those unused, the covariance models
  use them (5.2).
* **The designed and selected RNAs are hard for both** (0.375 and 0.466): three of the eight are below 0.45
  with Nucleo too, five with RCV.
* **What the gain of 0.7.8 is.** The engine as in 0.7.7 scores 0.394 on the same 21 RNAs. The difference comes
  from five RNAs: four through the fixes of 5.6 to 5.8 (9KGG +0.41, 9LEL +0.56, 9NAM +0.17, 9E74 +0.13) and
  one through its family (9EBP +0.31, 5.4). The other sixteen first models are within 0.02 of what they were.
  None of the five is a blind gain: the faults were found on the four, and the profile alignment was completed
  on the family of the fifth.
* **Time.** RCV: 37 seconds to 34 minutes per RNA on 15 cores of a laptop, median 3.6 minutes, 2 hours 49
  minutes for all 21. Nucleo's published numbers are the best 5 of 75 structures (15 seeds) on a GPU; one seed
  on this CPU takes 3 to 9 minutes up to 165 nucleotides and close to three hours on one thread for 334.

## 7. What RCV 0.7.8 takes from this

**Changed in the engine (2.7.0), for every prediction that finds a template:**

1. *Template models are no longer dropped for one loop that cannot be closed* (5.6). The rest of the chain
   gives way by the smallest motion that closes it.
2. *The end of a template trajectory keeps the fit to the template* (5.7): final closure and clash relief
   count the template restraints; a model that cannot be kept valid that way is finished as before.
3. *The parts of a template stay joined to each other* (5.8): a multiloop is opened next to a helix without a
   template, and no longer wherever its longest linker is.
4. *A first fit that ends far from the template is repeated from a helix-by-helix placement* (5.9).
5. *The first models of a template are those that needed neither rescue*: within a template, models that kept
   their shape come before those finished the old way, and models that closed by themselves before the rescued
   ones.

**Changed for predictions that find no template:**

6. *The RNA family is asked* (5.4): the family profiles that now come with the engine name the family, and a
   solved member that covers 60% of the sequence becomes the template (`--family profiles`, the default;
   `--family off` switches it off).

A prediction for which no template is found, by the built-in search or through the family, is unchanged, file
for file. With `closure_rescue=False`, `template_loops='regrow'`, `template_tree=False`,
`template_placement='off'` and `family='off'` the engine is 2.6.0 for every prediction.

**New options (command line):**

7. `--template-model FILE`: a 3D model from another program as a template (4.3).
8. `--family infernal | auto`: the family through the covariance models of Rfam with Infernal, also beside a
   remote template of the built-in search (5.2).

**Fixed on the way:**

9. mmCIF files without label numbering, as OpenMM writes them, are read (5.5).

**For benchmarks only:** the dated supplement of the template library (5.1) and `benchmark/nucleo_eval/`.

**Measured and not adopted:** Nucleo's predicted distance maps as restraints (4.1: what they add comes from
the alignment, which a laptop does not have for a new sequence), its diffusion model as an energy (4.2), a
stronger compaction term and a rule for helices that continue each other (4.4: models can be made to match
the experiment's counts without becoming more accurate), the consensus structure of the family as a secondary
structure hypothesis (5.3: measured on pairs, not yet wired into the engine).

**Seen and left for later:** free trajectories lose more and more models to a single loop that cannot be
closed as the RNA grows (4% of them below 200 nucleotides, 25% from 200 to 300, 45% above 300, counted over
the three blind sets); the rescue of 5.6 acts on template trajectories only and could be extended to them.
A profile alignment to the same structure that the built-in search found is sometimes the better alignment
(an RNase P of 373 nt: template value 0.52 to 0.64); under the rule of 5.4 it is not used there.
The contacts next to helices that RCV's models lack (4.4); the clash relief at
the end of a free trajectory still ignores the restraints of loop fragments taken from the library (the
omission of 5.7 in another place, not measured); one model of ten checked differs in the third decimal of one
base between runs with 2 and with 15 workers (also in 0.7.7).

## 8. Reproduce

RCV on the evaluation set (ViennaRNA and US-align installed; about 2 hours 50 minutes on 15 cores):

```bash
python benchmark/nucleo_eval/compare.py fetch            # references from the Nucleo repository (pinned commit)
python tools/build_template_library.py --dated-supplement benchmark/data/pdb_rna_dated_v2.npz   # once, 15 min
python benchmark/nucleo_eval/compare.py run --workers 15                                        # -> runs_v078
python benchmark/nucleo_eval/compare.py evaluate                                                # -> results/
python benchmark/nucleo_eval/compare.py run --runs benchmark/nucleo_eval/runs_v078_family --set family=infernal \
    --only 9ebp,9k9j,9kgg,9k9g                           # the covariance models (5.2; Infernal and Rfam installed)
python benchmark/nucleo_eval/compare.py run --runs benchmark/nucleo_eval/runs_v078_nucleo \
    --template-models ~/.rcv/benchmarks/nucleo/runs/template_models     # RCV given the Nucleo models (4.3)
python benchmark/nucleo_eval/compare.py follows --runs benchmark/nucleo_eval/runs_v078_nucleo
python benchmark/nucleo_eval/compare.py paired --runs-prev benchmark/nucleo_eval/runs_v078 --runs benchmark/nucleo_eval/runs_v078_family
```

The engine as it was in 0.7.7 (`--set` takes `PredictConfig` fields; with these five switched off the engine
is 2.6.0), against the engine as it is, on the library chains and on the evaluation set (5.6 to 5.9):

```bash
OLD=closure_rescue=false,template_loops=regrow,template_tree=false,template_placement=off,family=off
python benchmark/template_models.py run --label v078_final                                   # 48 chains of 40-140 nt
python benchmark/template_models.py report --labels final,v078_final                         # `final` is 0.7.7
python benchmark/template_models.py run --label long_v078_final --min-len 141 --max-len 250 -n 16
python benchmark/template_models.py run --label long_v077cfg --min-len 141 --max-len 250 -n 16 --set $OLD
python benchmark/template_models.py report --labels long_v077cfg,long_v078_final --min-len 141 --max-len 250 -n 16
python benchmark/nucleo_eval/compare.py run --runs benchmark/nucleo_eval/runs_v078_before_fix --set $OLD \
    --only 9m6cmono,9e9q,9ebp,9nam,9e75,tc19z,9k9j,9e74,9kgg,9g4j,9lec,9lel
python benchmark/nucleo_eval/compare.py paired --runs-prev benchmark/nucleo_eval/runs_v078_before_fix --runs benchmark/nucleo_eval/runs_v078
```

The tree (5.8) and the fit rescue (5.9) by themselves:

```bash
python benchmark/template_tree.py scan --workers 15              # which library chains get another tree -> changed.txt
python benchmark/template_models.py run --label tree_off --queries @benchmark/runs/template_tree/changed.txt --set template_tree=false
python benchmark/template_models.py run --label tree_on --queries @benchmark/runs/template_tree/changed.txt
python benchmark/template_models.py report --labels tree_off,tree_on --queries @benchmark/runs/template_tree/changed.txt
python benchmark/template_models.py run --label tree_long_off --queries 9KGH_U,7NAF_1,7PKQ_3,7ABZ_4 --set template_tree=false
python benchmark/template_models.py run --label tree_long_on --queries 9KGH_U,7NAF_1,7PKQ_3,7ABZ_4 --set template_placement=off
python benchmark/template_models.py run --label place_on --queries 7NAF_1
```

The family profiles and their tests (5.4):

```bash
python tools/build_family_profiles.py --seed Rfam.seed.gz --workers 15 --supplement benchmark/data/pdb_rna_dated_v2.npz
python benchmark/family_profiles.py library --out benchmark/runs/family_profiles/library_alignments.json
python benchmark/template_selection.py run --family benchmark/runs/family_profiles/library_alignments.json \
    --set STRUCT_SEGMENTS=1,SNAP_HELICES=1 --out benchmark/runs/template_selection/v078_profiles.json
python benchmark/template_selection.py report benchmark/runs/template_selection/v078_profiles.json
python benchmark/template_models.py run --label famp_off --queries 8KEB_A,8VMA_C,9EBV_A,9IF7_N6,8DP3_R,7YR7_A --set family=off
python benchmark/template_models.py run --label famp_on --queries 8KEB_A,8VMA_C,9EBV_A,9IF7_N6,8DP3_R,7YR7_A \
    --family benchmark/runs/family_profiles/library_alignments_unlimited.json   # made with `library --no-limits`
python benchmark/family_profiles.py targets
```

The analyses of section 4 and 5 (each prints its table):

```bash
python benchmark/pair_sources.py --maps ~/.rcv/benchmarks/nucleo/runs/trunk      # base pairs: energy, family, Nucleo maps
python benchmark/nucleo_eval/distance_maps.py --maps ~/.rcv/benchmarks/nucleo/runs/trunk --rcv-runs benchmark/nucleo_eval/runs_v078
python benchmark/nucleo_eval/validity.py --raw ... --relaxed ... --rcv RCV=benchmark/nucleo_eval/runs_v078
python benchmark/shape_descriptors.py dev --label all075
python benchmark/junction_stacks.py library ; python benchmark/junction_stacks.py runs benchmark/casp17/runs_v077
```

Nucleo itself was run from a checkout beside this repository (`~/.rcv/benchmarks/nucleo/`: `setup_cpu.sh` for
the CPU environment, `tools/run_eval_postcasp.sh` for the published inputs, `tools/run_eval_single.sh` for the
sequence alone, `tools/nucleo_trunk.py` for the distance maps, `tools/relax_models.sh` for its relaxation).
These scripts are not part of RCV; they call Nucleo's own programs with `OMP_NUM_THREADS=12` and the CPU
options of section 3.
