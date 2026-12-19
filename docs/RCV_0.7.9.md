# RCV 0.7.9 requirements and changes

**An integrated platform for end-to-end RNA conformational switching analysis**

This source update connects RNA prediction, structural comparison, experimental checks and reproducible reporting. The website keeps the published 0.7.8 installers and their original benchmark and citation records until 0.7.9 binaries are available.

## What changed

| Requirement | Where to use it | Result |
| --- | --- | --- |
| Website and start page | Home | The new headline and introduction follow the switching workflow. The homepage places the introduction beside an expandable viewer image on wide screens and stacks them at 820 px and below. Home and Statistics omit likes and make no counter requests. |
| Linked 2D and 3D views | 2D inset, sequence bar and 3D viewer | Hover to distinguish Watson–Crick and G–U wobble pairs. Double-click a nucleotide in 2D to select and zoom to it and its partner in 3D. Choose **Backbone tube** or press **6** to hide base slabs. |
| Conformation comparison | **Conformation → Compare conformations and quality** | Pick a reference and another model from the same ensemble or a second RNA of equal length. Rotate aligned C4′ traces together, overlay them or scrub through a geometric morph. The comparison lists paired positions gained and lost, pair identity changes, stems, hairpins and large movements. |
| Regional analysis | Select residues before comparing, or enter positions such as `2-8,13-17` | Compare the global fit with a separate fit of the selection. Jump from a large displacement back to the reference structure. The JSON report includes per-position displacements, local fits, shifts of reference stems and contiguous runs moving over 3 Å. |
| WT and variant scanner | Start page or **Conformation → Predict WT and variant** | Provide a full variant sequence, bracketed modification notation or substitutions such as `G3C+A6U`. Two FASTA records on the start page fill the WT and variant fields in order. Both RNAs are predicted sequentially with the same settings. Open the comparison from Jobs. The batch folder contains two projects and `comparison.json` against the first WT model. |
| Multi-job management | **Jobs** on the start page or **File → Jobs** | Run a prediction in the background while RCV stays open. Monitor stages, elapsed time and estimates, cancel active jobs, open completed results, inspect failure guidance and export the session notes and recent engine output. Prediction folders have unique identifiers. |
| Experimental constraints | Start page → Advanced settings | Select SHAPE or DMS. DMS uses A and C positions. Eligible profiles guide the 2D hypotheses through pseudo-energies and travel with the prediction into the viewer. A supplied dot-bracket overrides automated hypothesis generation. |
| Conformation landscape | **Switch** | Inspect relative 2D energy against base-pair distance from the lowest displayed state. Larger points indicate a higher share among displayed states. Select a point to see a model. Probing data produce a separately labelled, data-informed estimate. |
| Reports and projects | **Export → Structure quality report** and **File → Save as .rcv file** | Export the full comparison as JSON or the model table as CSV. A saved project includes a readable `quality.json`, the ensemble, provenance and session information when available. |

## How to interpret the three report layers

1. **Structure quality.** Global RMSD uses a least-squares C4′ fit. Local RMSD refits the selected positions independently. The moving profile uses up to five neighboring positions including the center. Fits need at least three matching atoms. The fixed-correspondence C3′ TM-score estimate uses [US-align RNA length scaling](https://github.com/pylelab/USalign/blob/master/param_set.h). It can differ from a full alignment search. Pair F1 measures agreement with the chosen reference, which may itself be a prediction. Heavy-atom overlaps per 1,000 atoms are a clash proxy. Stack counts and candidate hydrogen bonds in annotated canonical and wobble pairs are geometry-based. The 3.5 Å contact cutoff does not establish a bond experimentally.
2. **Prediction confidence.** Per-model and per-nucleotide values identify the source, either RCV predicted lDDT or imported AlphaFold 3 pLDDT, on a 0–100 scale. Missing measurements remain empty in the summary table.
3. **Experimental consistency.** Reports include SHAPE or DMS agreement by AUC and available SAXS or FRET fit statistics or cryo-EM map correlations. A profile used to guide prediction is not independent validation.

Model-specific 2D energies describe nested base pairs. MFE and ensemble free energy describe the sequence as a whole under unconstrained ViennaRNA defaults at 37 °C. They are included when supported. Positions are counted from 1 in sequence order, independent of PDB author numbering. Verify correspondence before comparing imported structures. Insertions and deletions are outside this comparison workflow.

## Existing capabilities retained

- The viewer already provides cartoon, sticks, ball-and-stick, labels, custom palettes, confidence and region coloring, motif and noncanonical-contact inspection, automatic rotation, reset and orthographic projection. Existing panel exports support more than two models.
- Use **Energy** and the plot studio for topology maps, RMSD matrices, RMSF and energy plots. **Switch** estimates Boltzmann shares of 2D states. **Pathway** examines routes, candidate traps, rigid modules, barriers and approximate rates. The rates depend on a kinetic prefactor. The morph has no physical time scale. Individual 3D conformers sharing one secondary structure do not have independently established populations.
- RNA–protein docking and interface analysis, SHAPE/DMS reweighting, SAXS, FRET and cryo-EM fitting remain available. Docking is experimental.
- **Project library** reopens saved predictions. New built-in predictions retain the entered sequence, settings, elapsed time, software and engine provenance, model and template information where available, and results. Saving the viewer session preserves the latest 500 edit summaries, selection, scenes, annotations and command history. Jobs and their live logs belong to the current session. Closing RCV can interrupt unfinished work.

## Acceptance checklist

The desktop downloads still provide 0.7.8. The website tutorial in the companion RNAconfViewer_website repository marks features in the source preview separately. The following checks cover the requested workflows and distinguish the available measurements from stronger claims.

| Request | How to verify it | Scope |
| --- | --- | --- |
| Home, Statistics and mobile layout | Check the new headline, introductory text, preview links, viewer image and stacked layout at 820 px. Check the generated pages and shared script for counter requests. | Likes are hidden. The server endpoint and any stored counts remain intact. |
| 3D display and annotations | Press 1–6 to switch representations, L to cycle residue labels, T to annotate, A to rotate or R to reset. Choose View → Orthographic. | The main viewer supports atom and cartoon views. The comparison dialog uses synchronized C4′ traces. |
| Linked selection and interaction inspection | Hover in the sequence bar, 2D inset and 3D view. Double-click a paired base in 2D. Select a row in Details → Structural motifs. | The viewer distinguishes canonical, wobble and candidate non-canonical interactions. Candidate hydrogen bonds in the quality report cover canonical and wobble pairs. |
| Palettes and regions | Use Color → Structure elements, Reliability, or Palettes and custom colours. Select residues and choose Conformation → Zoom to selection. | Region numbering in a comparison follows sequence order. A file’s author numbering can differ. |
| Multiple models and statistics | In Export → Plot studio, inspect the clustered pairwise RMSD matrix, RMSD to a reference and per-residue RMSF. Compare each model in B against one model in A. | Two models can be manipulated side by side. Use the model table, matrix or exported panels for larger sets. |
| Domain and stem motion | In a comparison, expand Reference stem movements to inspect each stem and select both strands. Use Pathway for rigid modules, hinges, relative rotations and translations within one ensemble. | Shortening a stem replaces one exact stacked run with another. The report also lists hairpin ranges gained and lost. A rigid module is a geometric estimate. |
| Mutations and modifications | Use Switch → Variants for several substitution candidates. Use Predict WT and variant for two complete predictions. Inspect edited sites, their displacements, local fits and the automatic JSON report. | One WT and one variant per paired job. Multiple substitutions in the same variant use a plus sign. Indels require a separate alignment. |
| State populations, intermediates and rates | Compare Switch shares with the 2D landscape, then use Pathway for direct and indirect paths, competing basins, traps and estimated rates. | Rate estimates depend on the searched pathways and the kinetic prefactor. A state can have several 3D models. Model counts are not equilibrium populations. |
| RNA–protein complexes | View → Bound molecules displays available context. Tools → RNA–protein docking ranks poses and reports interface contacts, footprint, and helix and loop contributions. | Experimental rigid-protein docking. Scores rank candidates and cannot establish binding affinity. |
| Experimental inputs | Attach SHAPE, DMS or a homolog alignment before prediction. In the viewer, compare profiles and examine SAXS, FRET and map fits. | SAXS, FRET and cryo-EM are post-prediction checks and reweighting inputs. Keep map files for refitting. |
| Jobs and recovery | Start two predictions, move one to the background, inspect logs, cancel or reopen a result. Check individual batch errors when a run fails. | Background execution depends on RCV staying open. Saved projects persist. Live jobs cannot resume after quitting. |
| Project records and reports | Save from the viewer, reopen the project and inspect the ZIP contents. Check run settings, provenance, coordinates, session when present, and quality.json. Save JSON and CSV separately for cross-ensemble comparisons. | Input metadata depends on its availability. Edit summaries record actions, changed fields and selections, not a replayable history. |

## Reproducible checks

- Open the bundled TAR prediction, choose model 1 as A and model 2 as B, and fit positions 12–17. Expect about 8.95 Å global RMSD, 2.29 Å local RMSD, 4.65 Å centroid shift and pair F1 of 1. With the first TAR NMR model as B, expect about 5.85 Å global RMSD and loss of pair 6–24.
- At standard conditions the TAR prediction has two displayed 2D states, separated by three pairs and about 3.2 kcal/mol. The second state has two models and approximately 0.6% share.
- Predict WT `GGGAAACCC` with `A4U`. Check that both projects reopen, that the report has an A-to-U edit at position 4 and that the edited-site values match the appropriate entries in the displacement and local RMSD profiles.
- Run `python -m pytest tests/test_v079.py` with the source package available. Build the website with `python scripts/build_site.py` in the website repository and verify it with `python scripts/build_site.py --check`.
