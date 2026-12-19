# RCV — RNA Conformation Viewer · user guide

![RCV](images/rcv-wordmark.svg)

RCV predicts, explores and presents the conformations of an RNA. It combines the rnafold3d prediction engine
(physics-inspired; no deep learning in the prediction) with an interactive viewer in one desktop application: paste
a sequence or a FASTA file, or open your own structures; pull and morph between conformations while the energy and
the 2D structure follow; analyse which mutations shift a switch, **how one conformation turns into another** — the
barrier, the feasible routes, the base pairs and coordinated motions that form the bottleneck, and the mutations
that speed it up or slow it down —, see the whole ensemble on a **topology-aware map**, fit it to **SHAPE or DMS
data**, and read a per-nucleotide **confidence** from a small optional neural network; then share the result as one
`.rcv` file, publication figures, videos or an interactive web page. **Everything runs on your computer**: predictions use your CPU
cores, the 3D view uses your GPU; no data leave the machine (except *Fetch from the PDB*, which downloads an entry
only when you ask for it). RCV does not check for updates and never downloads or installs programs.

Version 0.7.9 (engine 2.7.1). Earlier names: RNAconfSwitch (0.4), RNAconformer Viewer (0.3). Free and open-source
software (GPL-3.0). **Author:** Zixiang Wang (princewang2018@gmail.com).

When reporting results from RCV 0.7.9, cite the [archived release on Zenodo](https://doi.org/10.5281/zenodo.25411125).
The [citation page](https://www.rnaconfviewer.com/about#cite) provides BibTeX and RIS files.

![Viewer: TAR ensemble with the sequence bar, the 2D window and the Switch tab](images/rcv_viewer.png)

---

## 1. Install and start

**Desktop installers** — download them from **[www.rnaconfviewer.com](https://www.rnaconfviewer.com/download)**.
They include Python, the engine, ViennaRNA and the demo data (licences of the bundled software:
`THIRD-PARTY-NOTICES.txt`); nothing else needs to be installed.

* **Windows 10/11 (64-bit)** — `RCV-<version>-Windows-x64-Setup.exe`. Setup speaks English, German, Spanish,
  French, Italian, Japanese, Korean, Portuguese or Russian, installs RCV for you or for all users and adds
  Start-menu entries: **RCV**, **RCV with demo ensembles**, **RCV User Guide**, **What is new in RCV** and the
  **Plugin Developer Guide**; a desktop shortcut and opening `.rcv` files with a double-click are options.
  *(0.7.7)* Structure files (`.pdb`, `.cif`, `.mmcif`, `.ent`) open in RCV with a double-click as well; this
  option is ticked in Setup and can be unticked. RCV is also listed under *Open with* for these files and for
  `.zip` (AlphaFold Server results). The Store version and the Linux packages register the same file types;
  on Linux the file manager offers RCV for them (it stays your choice which program is the default).
  The installer is not code-signed yet, so Windows SmartScreen may warn: choose *More info ▸ Run anyway*.
* **Windows, Microsoft Store** *(0.7.6)* — the same program, signed by Microsoft and installed, updated and
  removed by the Store ([www.rnaconfviewer.com/store](https://www.rnaconfviewer.com/store)). Settings and plugins
  it creates stay in its package folder (removed with it); projects in `Documents\RCV` are shared.
* **macOS 14 (Sonoma) or later** (Apple Silicon or Intel) — open the `.dmg` and drag RCV to *Applications*; the
  disk image also holds the user guide. The app is not notarised yet: the first time, right-click RCV ▸ *Open*
  (or *System Settings ▸ Privacy & Security ▸ Open Anyway*).
* **Linux (64-bit x86)** — `RCV-<version>-Linux-amd64.deb` for Debian, Ubuntu and Linux Mint
  (`sudo apt install ./RCV-<version>-Linux-amd64.deb`) or `RCV-<version>-Linux-x86_64.rpm` for Fedora,
  RHEL, Rocky, AlmaLinux and openSUSE (`sudo dnf install ./RCV-<version>-Linux-x86_64.rpm`); Ubuntu 20.04,
  Debian 11, Fedora 32, RHEL 9 or newer. They add the `rcv` command and a menu entry (with *RCV with demo
  ensembles* and *RCV User Guide*) and open `.rcv` files. RCV opens in a Chrome, Chromium or Edge app window
  when one is installed, otherwise in your default browser, and quits when that window is closed.
  Remove it with `sudo apt remove rcv` or `sudo dnf remove rcv`.

To build the installers yourself, see `packaging/README.md`.

**From the source folder** (Python ≥ 3.10 with numpy and scipy; ViennaRNA for predictions and the switch
analysis; optional `pip install pywebview` for a native window):

```bash
cd RCV
pip install -e .                 # or: export PYTHONPATH=src
rcv                              # start page
rcv tar.rcv                      # open an .rcv file (with its saved view)
rcv runs/my_rna                  # open an rnafold3d run (keeps engine scores)
rcv models/*.pdb                 # several files of one RNA: one ensemble, one conformation per file
rcv models/                      # the same from a folder
rcv 1ANR.cif                     # multi-model file: one conformation per model
rcv --demo                       # HIV-1 TAR NMR ensemble + two predictions
python -m rcv ...                # same without installing the command
```

**Several structure files** given on the command line open together as **one ensemble**, in file-name order
(`model_2` before `model_10`); the first is the reference for superposition. Wildcards such as `models\*.pdb`
work in every shell, also in the Windows Command Prompt and PowerShell, which do not expand them themselves.
Every `.rcv` file, prediction folder or folder of structures opens as an ensemble of its own. Files of different
RNAs given together open as one ensemble per RNA; `--separate` opens every file on its own.

Options: `--shell auto|webview|window|browser|none`, `--port 8765`, `--projects-dir DIR` (default
`Documents/RCV/projects`, also in View ▸ Preferences), `--chain B`, `--separate`, `--keep-running`, `--verbose`.

Command-line tools (no window) — the same tools are in the **Tools** menu of the window (section 4):

| Command | What it does |
|---|---|
| `rcv convert PATH… -o x.rcv` | structures, an NMR file or a prediction folder → one `.rcv` file |
| `rcv info x.rcv [--methods]` | sequence, conformations, 2D structures, size, stored methods text |
| `rcv extract x.rcv -o DIR [--multi]` | one PDB per conformation (or one multi-model PDB) |
| `rcv ss INPUT [-o x.dbn] [--format dbn\|ct\|bpseq]` | sequence and 2D structure of the conformations as dot-bracket, CT or BPSEQ text (section 14) *(0.7.6)* |
| `rcv batch seqs.fasta [-o DIR]` | predict every sequence of a FASTA file, one `.rcv` each, plus `batch_summary.csv`; Ctrl+C stops the running prediction |
| `rcv html x.rcv -o page.html` | interactive single-file web page (section 14) |
| `rcv pathway x.rcv --a 1 --b 5 [--scan] [-o r.json]` | transition A → B: barriers, routes, bottleneck, rigid modules, φ values (section 8.1) |
| `rcv probing x.rcv --data r.shape [--dms]` | agreement of every conformation with SHAPE/DMS data, reweighting (section 8.4) |
| `rcv confidence x.rcv` | predicted per-nucleotide accuracy of every conformation (section 8.5) |
| `rcv engine predict …` | the prediction engine itself (same as the `rnafold3d` command) |

| Tools menu | Same as |
|---|---|
| Convert structures to .rcv… | `rcv convert` (choose files or a folder, name the output) |
| Inspect an .rcv file… | `rcv info` (contents, conformations, 2D structures, stored methods text) |
| Extract conformations as PDB… | `rcv extract` (one ZIP of PDB files, or one multi-model PDB) |
| Batch prediction from a FASTA file… | `rcv batch` |
| Fetch a structure from the PDB… | console `fetch` (`Ctrl+Shift+F`) |
| Pathway A → B (barriers, bottleneck, motions) | the Pathway tab, `rcv pathway` (section 8.1) |
| Conditions (temperature, Na⁺, ligand)… | console `conditions` (section 8.3) |
| Load probing data (SHAPE / DMS)… | console `probing`, `rcv probing` (section 8.4) |
| Interactive HTML page · Figure panels · Plot studio | `rcv html` · Export menu |

**Updates.** RCV does not contact any server to look for new versions and never downloads or runs an installer.
Copies installed from the **Microsoft Store** are updated by the Store; for the other installers, download the new
version from [www.rnaconfviewer.com](https://www.rnaconfviewer.com/download) and install it over the old one
(settings, plugins and projects are kept). *(0.7.6: the update check of 0.7.5 was removed.)*

Settings, logs and plugins live in `%APPDATA%\RCV`, `~/Library/Application Support/RCV` or `~/.local/share/rcv`;
settings, plugins and projects of RNAconfSwitch 0.4 are still found.

## 2. Start page

![Start page: the two ways to use RCV](images/rcv_welcome.png)

The start page shows the **two ways to use RCV**, side by side:

**1 · Predict RNA conformations from sequence(s)**

* **Paste a sequence** (plain or FASTA; T is read as U) and press **Predict conformations** (or `Ctrl+Enter`).
  The line under the box checks the input as you type and estimates the run time. A sequence copied from a
  database record can be pasted as it is: position numbers, spaces and the closing `//` are ignored *(0.7.6)*.
  * **Nothing entered?** *Predict* runs the **demo sequence** (HIV-1 TAR, 29 nt) and says so.
  * **Several sequences** (multi-record FASTA; a dot-bracket line after a sequence is used as its known 2D):
    RCV lists them with a check per sequence and offers **Predict N sequences** — a **batch** run, one
    prediction after another, each on all chosen cores (up to 100 sequences).
* **Load a FASTA file…** — fills the box from a file (a FASTA file dropped on the box works too).
* **Ψ Modified nucleotides…** *(0.7.6)* — put m6A, pseudouridine, inosine (A-to-I editing), 8-oxo-G, 2′-O-methyl,
  LNA and some 90 other modifications on the sequence (section 3.3). They can also be typed in brackets:
  `GGC[m6A]CU[Y]A*G`.
* **Engine** *(0.7.3)* — **RCV engine** (built in, runs on the CPU; section 3.1) or **AlphaFold 3 (local)**, your
  own AlphaFold 3 installation (section 3.2).
* **Advanced settings** (closed by default): name, number of conformations to keep, sampling depth (Fast /
  Standard / Thorough = 2 / 4 / 8 trajectories per kept conformation), CPU cores, a known secondary structure
  (dot-bracket; checked before the run *(0.7.6)*: same length as the sequence, every bracket closed, hairpin
  loops of at least 3 nt), the random seed (0 is a seed like any other), optional **probing data** (SHAPE, DMS) and an **alignment of homologs** that
  guide the 2D structures *(0.7.4, section 3.1)*, **Use related experimental structures (templates)** (on by
  default; section 3.1), *Fill in the demo sequence*.

**2 · View experimental or predicted structures of one RNA**

* **Open files…** (or drop files on the card, or anywhere on the window) — PDB/mmCIF files, a multi-model (NMR)
  file, an `.rcv` file, a prediction folder or a workspace. Several structure files, or the models of one
  multi-model file, open together as **one ensemble** of the same RNA (section 11). Ligands, ions and
  protein, DNA or other RNA chains of the file are shown next to the RNA *(0.7.6, section 11)*.
* **AlphaFold Server results** *(0.7.3)* — open the `.zip` you download from the
  [AlphaFold Server](https://alphafoldserver.com/) (*AlphaFold Server…* opens the site). All sampled models of
  the job open as one ensemble, best ranking score first, with the pLDDT of every nucleotide (colour by
  *Confidence*), the ranking score, pTM and the fraction disordered as metrics. The output folder of a local
  AlphaFold 3 run (`seed-*_sample-*` subfolders) opens the same way.
* **Fetch PDB…** — type a 4-character PDB ID (e.g. `1ANR`, `1EHZ`), optionally a chain; RCV downloads the mmCIF
  from the RCSB PDB into `projects/fetched/` and opens it. Nothing is downloaded unless you do this.
* **Demo ensembles** — the HIV-1 TAR NMR ensemble and two predictions.
* *Browse folders…* and *All prediction runs…* open folders and earlier predictions.

**Recent predictions** below the cards lists the latest runs in the projects folder (including RNAconfSwitch 0.4
runs).

## 3. Prediction progress and batch results

Choose **Run in background** to use the viewer or start another prediction. Open **Jobs** on the start
page or **File ▸ Jobs** to check progress, cancel a job, save its log or open a result. Keep RCV open
while jobs run. After restarting RCV, use **Project library** to reopen saved results.

**Predict WT and variant** accepts a wild type and substitutions such as `G3C+A6U`, or a complete
variant of the same length. Use brackets for modified nucleotides. With two FASTA records on the start
page, RCV fills the wild type from the first and the variant from the second. Check both sequences before
choosing **Predict both**. RCV runs them in order with the same settings. In **Jobs**, choose
**Compare WT and variant**. The batch folder contains both projects and a report against WT model 1.

A prediction shows its stages (secondary structures → 3D sampling → validation and selection → opening the
viewer) with live details, a progress bar with the time left, and plain-language **notes** (ViennaRNA
hypotheses and energies, cores used, rejected trajectories and why, conformations kept). The notes follow the
newest one; scroll up to read older notes and they stay where you put them. *Cancel* stops the engine and
all its worker processes within seconds *(0.7.6)*; a run older than a minute asks first, because what was
computed is discarded and cannot be continued. If the window loses the connection to the engine, the card says
so and keeps the last known state until the connection is back. When finished, the viewer opens; the run folder contains PDB + mmCIF + manifest and **`<name>.rcv`**,
which makes reopening it from *Recent predictions* instant.

A **batch** shows one stage per sequence with its current step and an overall time estimate. When it ends, a
results table lists every sequence (conformations, best score, MFE ΔG, number of 2D states, time, status), and
**you choose the prediction to open** (radio button or double-click, then *Open selected in the viewer*). All
others stay in the batch folder as `.rcv` files (with `batch_summary.csv` and `batch.json`) and can be opened
later. A failed sequence does not stop the batch.

Run time grows with length and sampling: on an 8-core laptop a 29-nt hairpin with Standard sampling takes about
5–7 minutes, a 12–14-nt hairpin with Fast sampling 10–60 s.

### 3.1 How the RCV engine builds 3D models *(0.7.3)*

1. **Related experimental structures (templates).** RCV carries a library of about 4,000 RNA chains from the
   Protein Data Bank (one per non-redundant class of the BGSU RNA 3D Hub; coarse coordinates, torsions and base
   pairs; 21 MB, no network needed). The sequence is aligned to all of them in 1–3 s. A chain counts as a
   template when the alignment is significant (E-value ≤ 10⁻³, or ≤ 10⁻² when it covers ≥ 60%) and covers at
   least 45% of the sequence; templates are ranked by identity × coverage × their 3D agreement with the other
   hits, so a structure in an unusual state (for example a tRNA bent by an enzyme) moves down. When the best
   template leaves a part uncovered (an insert in a scaffold), another template is looked up for that part.
   *(0.7.4)* **Relatives whose sequence has drifted** are found as well: chains with only a weak sequence match
   (E-value up to 10) are aligned by sequence and secondary structure together, and kept when the alignment
   covers ≥ 60% of the sequence, at least 10 of the template's base pairs map onto it, ≥ 90% of those can pair in
   your sequence and ≥ 45% of the aligned nucleotides are identical (for example a tRNA of another species, a
   riboswitch of another organism). The same alignment extends sequence hits that stopped where the sequences
   diverge. In a test on 916 RNAs of the library (each one searched against the structures released before it)
   this raised the agreement of the first template with the true structure from 0.416 to 0.428 on average, and
   of templates whose alignment was extended from 0.57 to 0.66 (`benchmark/template_selection.py`).
   *(0.7.7)* **A template in another order.** When a part of your sequence is not covered, the unused part of
   the same template is tried in any order; it is taken when at least 25 nucleotides align with at least 90%
   identity. A circularly permuted construct, or a domain moved to another place in the chain, gets the whole
   template, and the parts are placed against each other as in it. The note of the template then says
   "1 part(s) in another order".
   *(0.7.7)* **Remote relatives are aligned by their helices.** The alignment of a relative by sequence and
   secondary structure continues before and after its best segment, so a relative whose domains are joined
   by a different linker is aligned in all of them. For a relative that sequence alone does not prove, each
   template helix whose pairs fall on nucleotides that cannot pair is moved by up to three positions to the
   place where your sequence can form it. On the library RNAs whose template this changes (25 of 40–140 nt),
   the agreement of the first model with the true structure rose from 0.43 to 0.48 (TM-score); the others
   are unchanged. Two further steps were tested and are not switched on because the 3D models did not gain
   (`docs/CASP17.md`, section 5.2).
   Both can be switched off from the command line of a benchmark (`template_rearranged`, `template_refine`);
   with both off the engine gives the results of 0.7.6. What CASP17 showed about templates, and how these
   rules follow from it, is in `docs/CASP17.md`.
2. **3D model from a template.** The template gives the base pairs, distance restraints between the aligned
   nucleotides, starting torsions and atom positions. The fold-tree search satisfies the restraints, loops are
   closed in the template's shape, and a final Cartesian refinement moves every atom onto the template while
   keeping exact bond lengths and angles; parts without a template are modelled by the physics search.
   Notes in the progress panel name the templates; *Details* shows the template of each conformation (with a
   link to the PDB entry). 70% of the trajectories use templates (most of them the best one); the rest explore
   other folds, so the ensemble still shows alternative conformations. *(0.7.4)* The kept conformations start
   with the best model of each template in turn, so the first models show the different related structures
   rather than one of them several times. *(0.7.6)* When the refined model fails the geometry checks — the
   template asks for a shape the chain cannot take, typically next to a gap of the alignment — the nucleotides
   at fault and their neighbours are released from the template and the refinement is repeated (up to three
   more times, at most 35% of the chain released). Models whose refinement still fails keep the shape of the
   search and are listed after the others. On 48 RNAs with a template this raised the agreement of the first
   model with the experimental structure from 0.58 to 0.61 (TM-score), at no measurable cost in run time.
   *(0.7.8)* **Large RNAs follow their template.** Three faults of this step were found when RCV was compared
   with Nucleo, and fixed. A model was thrown away when a single loop could not be closed exactly, which a
   template causes when it places two helices a little further apart than the loop between them reaches: of
   the template models of RNAs above 150 nucleotides, most were lost this way, and some RNAs lost all of
   them. Now the rest of the chain gives way by the smallest motion that closes the loop. And the last steps
   of a model, which close the loops exactly and remove overlaps, did not look at the template: they moved
   loops and chain ends away from it, by 10 to 30 Å in a large RNA. Now they keep to the template, and a model
   that cannot be made free of overlaps that way is finished as before and listed after the others. Third,
   when a template covers only part of an RNA, two parts of the template could end up connected only through
   helices that have no template, and these were bent onto each other to hold the two parts in place. Now the
   helices of the template stay connected to each other directly and the rest hangs on them freely.
   For the 476-nucleotide RNA this was the difference between one template model in 28 attempts and 19.
   And when the very first step, fitting the model to the template, ends far from it (seen in one
   378-nucleotide rRNA), the helices are now placed one after the other and the fit is repeated.
   On 16 library RNAs of 150 to 210 nucleotides, each predicted from structures released before it, the
   agreement of the first model with the experiment rose from 0.65 to 0.72 (TM-score; 8 better, 1 worse),
   and all 16 first models are built on a template where two had none.
   On the 21 RNAs of the Nucleo evaluation set the mean rose from 0.39 to 0.47 (with the family step of 3
   below): an intron and a 476-nucleotide RNA that had lost every template model went from 0.18 and 0.12 to
   0.59 and 0.68.
   Small RNAs were hardly affected by these faults (CASP16: 0.501 before, 0.504 now; CASP17: 0.565 and 0.568)
   and their models are as before; predictions without a template are unchanged.
3. **No template.** *(0.7.8)* First the **RNA family** is asked: RCV carries profiles of the 172 Rfam families
   that have a solved member (made from the Rfam seed alignments; nothing to install, 0.1 s). Two members of a
   family can share a fold while a third of their nucleotides differ, and the search of step 1 then finds
   nothing. When your RNA belongs to such a family and a solved member covers at least 60% of it, that
   structure becomes the template and the prediction goes on as in step 2. Example: the yjdF riboswitch 9EBP,
   whose relative 8UIW (68% identical) is found this way; the first model agrees with the experiment at 0.51
   instead of 0.20 (TM-score). On library RNAs searched as on the day before their release, four of the 255
   without a template got one (first model 0.25 to 0.52 on average) and no other prediction changed.
   `rnafold3d predict --family off` switches this off.
   Otherwise the search runs on ViennaRNA 2D hypotheses as before, and the **3D arrangement of the helices
   at junctions** (internal loops, bulges, multi-way junctions) is now taken from library junctions with the same
   topology and strand lengths (any homologue of the query excluded): one per trajectory, so the ensemble samples
   the junction geometries seen in experimental structures. *(0.7.5)* **Hairpin loops** of 3–12 nt take their
   shape from library loops with a matching sequence (a GNRA or UUCG tetraloop from a GNRA or UUCG loop), one
   per trajectory, and grafted junction strands keep their backbone torsions.

*(0.7.5, command line only)* Two experimental options, off by default because they did not improve the
benchmark: `rnafold3d predict --pseudoknots auto` adds a 2D hypothesis with one crossing helix (an H-type
pseudoknot or kissing loop) when it is more stable than the nested structure — the 2D is often right, but the
crossing helix rarely forms in the 3D models yet (*0.7.7:* `--pseudoknots contacts` asks only that the paired
nucleotides of that helix are near each other; on 14 test RNAs neither form changed the accuracy); `--domains auto` folds the domains of chains of 240 nt or more
separately and assembles them. `--fragments off` switches the loop fragments off.

*(0.7.8, command line only)* Two further sources of templates; the measurements are in `docs/NUCLEO.md`.

- `rnafold3d predict --template-model FILE` (may be given several times): **a 3D model of this sequence from
  another program**, a Nucleo or AlphaFold 3 prediction, a homology model, an earlier run of RCV (PDB or
  mmCIF; the model may lack residues). It is used as a library template is: its base pairs become the
  secondary structure, its distances and torsions guide the search, its atoms guide the final refinement,
  and crossing pairs become restraints. The first conformation then has the fold of that model, rebuilt with
  exact bond geometry and checked like every RCV model; the other templates and the physics search keep
  their share of the trajectories, so the ensemble still shows alternatives. The accuracy is that of the
  model you give: RCV does not improve a wrong fold. On 19 RNAs for which Nucleo was run on a laptop CPU,
  RCV given Nucleo's first model reproduced it (TM-score 0.985 between the two) and scored the same against
  the experiment (0.59; RCV by itself 0.44), and all its models passed the all-atom validation, where one
  of 80 of the Nucleo models did as written.
- `rnafold3d predict --family infernal` (or `auto`): **the RNA family through the covariance models of Rfam.**
  The family profiles of step 3 are a light form of what Rfam knows. With Infernal and `Rfam.cm` installed
  (`conda install -c bioconda infernal`; set `RNAFOLD3D_INFERNAL` and `RNAFOLD3D_RFAM` to the two folders;
  Infernal has no Windows build) the engine aligns your RNA and the solved members of its family to the
  covariance model itself. That alignment is surer, so it is also used beside a remote template of the
  built-in search (first template below 70% identity) and for a relative that covers less of the chain.
  `infernal` uses the covariance models in place of the profiles, `auto` both. On 916 library structures,
  each searched against the structures released before it, the covariance models gave 12 RNAs a better first
  template and none a worse one; eight of them had no template before. In the Nucleo evaluation set a
  334-nucleotide pre-tRNA with a group I intron, for which the profiles find only relatives that cover half
  of it, gets a solved group I intron (2RKJ) as its template this way: first model 0.43 instead of 0.15.

**Your own data in the prediction** *(0.7.4, Advanced settings)*. *Probing data*: a file with SHAPE or DMS
reactivities (one value per nucleotide, or "position value" lines; negative or `NA` = no data) guides the 2D
structures as pseudo-energies (Deigan et al. 2009), so the 3D models start from structures that agree with
the experiment. Choose the reagent before prediction. DMS uses A and C only. RCV carries the profile
into the viewer. Agreement with a profile that guided the prediction can reflect that input.
*Alignment of homologs*: aligned sequences that include yours (FASTA with gaps, Stockholm or
Clustal); the consensus structure supported by covariation (RNAalifold) becomes the first 2D structure. Both are
ignored when you give a dot-bracket yourself. Command line: `rnafold3d predict --shape FILE --alignment FILE`.

Switch templates off (*Advanced settings*) for a physics-only prediction, for example to test whether a design
folds without relying on known structures. `rnafold3d predict --templates off`, `--template-cutoff YYYY-MM-DD`
(only structures released before a date) and `--template-exclude 1ABC,2XYZ` do the same on the command line.

### 3.2 AlphaFold 3 on this computer *(0.7.3, optional)*

If AlphaFold 3 is installed on this computer (Linux with an NVIDIA GPU; the model parameters are granted by
Google DeepMind and are not part of RCV), choose **AlphaFold 3 (local)** as the engine and fill in
**AlphaFold 3 settings…** once: the Python of the AlphaFold 3 environment, `run_alphafold.py`, the model
parameters folder and, optionally, the databases folder (without it AlphaFold 3 runs without MSA search, which
needs no 600 GB databases but is usually less accurate for RNA), the number of seeds (5 models each) and extra
flags. For Docker, WSL or a cluster, give a **custom command** with the placeholders `{json}`, `{json_name}`,
`{input_dir}`, `{output_dir}`, `{model_dir}` and `{db_dir}`. *Check* tests the installation. RCV writes the
AlphaFold 3 input, runs it, shows its log and opens every sampled model as one ensemble coloured by pLDDT; the
run folder keeps the input, the log and the AlphaFold 3 output. AlphaFold 3 runs one sequence at a time (no
batch); its terms of use apply to its output.

### 3.3 Modified nucleotides *(0.7.6)*

RNA in cells and RNA made for therapy is rarely only A, C, G and U. RCV predicts the 2D structures and the 3D
models of a sequence with **modified nucleotides**, and treats the base pairing each modification changes.

**Choosing them.** On the start page, **Ψ Modified nucleotides…** opens the editor for the sequence in the box:

* Click a nucleotide in the sequence map (`Shift`: a range, `Ctrl`/`⌘`: add more; *Select: all A / C / G / U*).
* The list shows the modifications of that base, grouped (methylation; pseudouridine and dihydrouridine;
  editing; damage; thio and halogen; hypermodified tRNA bases; sugar and backbone; synthetic analogues), with
  a search box (name, MODOMICS short name or PDB component: `m6A`, `pseudouridine`, `PSU`, `8-oxo`). Each has a
  badge for what it does to pairing — **measured** (ViennaRNA parameters), **estimated**, **blocks pairing** or
  **no change** — and, when chosen, its pairing partners, the energy change per stack, the PDB component and a
  short note on its chemistry and biology. *Apply* (or a double click) puts it on the selected nucleotides.
* *Phosphorothioate linkage before the selected nucleotides* for antisense and siRNA backbones.
* **Presets:** *m6A at DRACH motifs* (the METTL3-METTL14 consensus; not every DRACH site is methylated in a
  cell), *every U → m1Ψ* (as in mRNA vaccines), *every U → Ψ*, *clear all*.
* The table lists the modifications in the sequence; *Use in the sequence* writes them into the box. The status
  line under the box then reads, e.g., `24 nt · … · 3 modified: m6A ×1, Ψ ×2`.

**Writing them.** A modification is written in brackets in place of its nucleotide, and `*` between two
nucleotides is a phosphorothioate: `GGC[m6A]CU[Y]AG`, `A*G*C[fU]`. Names are the MODOMICS short names
(`m6A`, `Y` or `Ψ`, `m1Y`, `I`, `m5C`, `ac4C`, `8oxoG`, `Gm`, `+A` for LNA, `fU` for 2′-fluoro, `dA` for a
deoxynucleotide …), their PDB components (`6MZ`, `PSU`, `1MA`, `5MC` …) or aliases (`A>I`, `A-to-I`). The same
notation works in FASTA files, in batches and on the command line (`rnafold3d predict 'GGC[m6A]CU…'`, or
`--modifications 4:m6A,7:Y`); `rnafold3d modifications` lists all of them.

**What the 2D prediction does with them** (ViennaRNA soft and hard constraints):

* *Measured*: m6A, pseudouridine (Ψ, and m1Ψ), inosine (pairs with C and U, weaker than G), dihydrouridine,
  purine and 7-deaza-A use the nearest-neighbour parameters shipped with ViennaRNA 2.7.
* *Calculated*: **8-oxo-G** uses stacking and terminal parameters for C, U and A from the bundled
  `rna_mod_8oxoG_parameters.json` table. These values are estimates derived from duplex data.
* *Estimated*: other modifications that keep or change pairing use Turner stacks of a reference pair
  with a correction per stack. For example, m2,2G pairs with U and A but not C; 2-thio-U
  stabilises U–A and weakens U·G; 2′-O-methyl, 2′-F and LNA stabilise the pairs they are in.
* *Blocks pairing*: modifications on the Watson-Crick edge (m1A, m1G, m3C, m3U, m1I, t6A, yW …) are kept
  unpaired in every 2D structure; a known 2D (dot-bracket) that pairs them is corrected, with a warning.

**What the 3D models get.** The modifications are part of the 3D search, not added to finished models:

* **Sugar pucker.** Conformers drawn for a non-helical residue follow its modification: dihydrouridine
  (C2′-endo in about 70 % of draws) and deoxynucleotides (about 60 %) prefer C2′-endo; 2′-O-methyl, 2′-F, 2-thio-U
  and pseudouridine prefer C3′-endo; LNA is locked C3′-endo. (Unmodified loop residues are about 6 % C2′-endo.)
  Residues in a helix keep the A-form C3′-endo sugar of the stem, as DNA nucleotides in an RNA duplex do.
* **Syn/anti.** 8-substituted purines (8-oxo-G, 8-oxo-A, m8A) have their own glycosidic-angle prior with a syn
  well (preferred by 1.5 kT, m8A by 3 kT) and are drawn syn more often; LNA and 2′-F favour anti. A base paired in a
  helix stays anti; 8-oxo-G paired with A is held by restraints and can turn syn (its Hoogsteen face).
* **Contacts.** The atoms of each modification (methyls, thio and halogen atoms, side chains of hypermodified
  bases, 2′-O-methyl, LNA bridge, phosphorothioate sulfur) are placed from their parent base, sugar or phosphate at
  every step of the search and count in its steric score; atoms that a modification removes (O2′ of a
  deoxynucleotide, N2 of inosine, O2 of 2-thio-U) do not.
* **Interactions of the modification itself** (`modinteract.py`), as a free-energy-like term of the search:
  * *hydrogen bonds* of the polar groups a modification adds (the carbonyl, N-H, hydroxyl and carboxylate of the
    t6A side chain, the amines of Q, mnm5U, preQ1, the acetyl of ac4C, the carboxylates of cmo5U and cm5U; thio
    groups as weak acceptors) and of the donors it creates on the ring (N1-H of Ψ, N7-H of 8-oxo-G and 8-oxo-A),
    0.8 kT each. The parent atoms change roles too: a methyl removes the donor of G N1 or U N3 (m1G, m3U), two
    methyls that of an amino group (m2,2G, m6,6A), a methyl on N1 or N7 removes the acceptor (m1A, m7G);
  * the *water bridge* of pseudouridine: N1-H … water … oxygen of its own or the preceding phosphate (N1–O
    4.4–5.4 Å), 0.6 kT. m1Ψ has a methyl on N1 and no bridge;
  * *stacking* of residues outside helices, as a change against the parent base: Ψ and m1Ψ, m5C, m6A, 2-thio-U,
    5-halo-pyrimidines (+0.3 to +0.6 kT per stacked face), i6A, t6A and their relatives (+0.8 to +1.0),
    wybutosine (+1.2); dihydrouridine, whose ring is not aromatic, stacks less (−0.8). Residues in helices are
    left out: their stacking is part of the 2D free energy (ViennaRNA's measured parameters).

  These are small energies, as in reality: they shift the ensemble rather than force one structure. In a test
  hairpin pair (24 trajectories each), they raised Ψ water bridges from 36 to 41 of 72, the hydrogen bonds of
  modification atoms from 0.4 to 0.8 per model, the stacking of the Ψ residues by 30–160 % and of t6A from
  0.01 to 0.13 faces, and lowered that of dihydrouridine to 0. The manifest lists for every modified residue
  its hydrogen bonds (atom, partner, distance), its water bridge and its stacking partners.
* **Local relaxation.** After the global search, the torsions of the modified residues, their neighbours and the
  residues within 5 Å of a modification atom are annealed again at full steric weight (helices stay rigid).

The finished models carry the final atoms (rotamers chosen against the whole model); very large tRNA side chains
(wybutosine) are built as the base core only. The manifest reports, for every modified residue, its pucker and
syn/anti in the model next to the preferred ones, and the contacts before and after the relaxation. The PDB and
mmCIF files carry the modified residues as their PDB components (HETATM, MODRES; `_chem_comp` with the parent
base), so other programs read them. 61 entries have a component, each checked against the wwPDB chemical
component dictionary: the residue RCV builds has the component's atoms, bonds and stereocentres and is written
with the dictionary's atom names (`C9` for the methyl of 6MZ, `C6'` for the methylene of an LNA residue …).
Entries for which the dictionary has no nucleotide of exactly that chemistry (m6Am, 8-oxo-G, cmnm5U …) are
written under the parent base's name with RCV's atom names. When a structure is opened, 67 components are
recognised as their modification, among them reduced or alternative forms that PDB entries use for the same
nucleoside (7MG and G7M for m7G, QUO and 56B for queuosine).

**In the viewer**, *Colour by ▸ Modified nucleotides* colours them by kind, the hover tip names the
modification, the console selects them (`select modified`, `resn m6A`) and *Methods text* describes them.
AlphaFold 3 runs (section 3.2) pass modifications that have a PDB component to AlphaFold 3, and say which they
cannot.

### 3.4 Z-RNA: left-handed helices *(0.7.6)*

Z-RNA is a left-handed double helix. It forms from alternating purine–pyrimidine pairs (CG repeats most easily,
CA/UG less) at high salt, with 8-substituted purines (m8G, 8-Br-G) or when a Z-binding protein (ADAR1 Zα, ZBP1)
holds it, and it is a signal in innate immunity and A-to-I editing.

**Identification, on by default.** RCV marks Z-RNA wherever it appears: in still conformations, during morphs,
scrubbing and videos, and while you pull. The region gets a raspberry halo and a dashed helix axis in 3D with a
*Z-RNA C1–G12* badge, a halo and a *Z-RNA* tag in the 2D drawing, and the same marks in image, panel and video
exports. `select zrna` in the console selects it. *View ▸ Z-RNA regions* turns the marks off (and on again).

Only high-confidence regions are shown. A region needs all of:

* at least three consecutive stacked Watson-Crick pairs (C1′–C1′ 8.5–12.5 Å in the shown frame);
* every two-step window left-handed (the two twists sum to −30° or less; a single step may not exceed +25°) —
  Z-RNA has a dinucleotide repeat of about 0° and −50°, A-form RNA +33° per step;
* the purine of at least 75 % of the pairs syn (χ −20° to 120°) and at least 90 % of the pyrimidines anti.

The rules are checked on every frame in the browser (`zrna.js`, microseconds per frame) and once per model in the
engine (`zrna.py`, results in the manifest under `zrna_regions`); a test keeps the two identical. On the
experimental structures they find the whole duplex of PDB 2GXB and of all 12 NMR models of 1T4X, and no region
in the 189,572 base pairs of the 3964 chains of the built-in structure library. A distorted Z helix can be
missed (with 0.6 Å of random noise on every atom only 9 of 50 copies of 2GXB still qualify): the rules prefer
missing a region to marking a wrong one.

Z-RNA in the PDB is mostly a duplex of two chains. The viewer shows one chain of a file; to see both strands as
one, type e.g. `A+B` as the RNA chain when opening it (*File ▸ Open .rcv file or structures…*). Pairs across the break between the strands
are annotated, and the 2D energy of such a structure is the co-folding energy of the strands.

**Prediction, off by default.** RCV's helices are A-form, so a prediction contains Z-RNA only when you ask for
it: *Start page ▸ Advanced settings ▸ Predict Z-RNA (left-handed helices) when likely*, with the Na⁺
concentration and whether a Z-binding protein is present. The engine then

1. finds helix segments of at least four alternating purine–pyrimidine Watson-Crick pairs and estimates their
   A→Z free energy: per base-pair step +1.0 (CG), +1.7 (CA/UG) or +2.8 kcal/mol (AU) at 0.15 M Na⁺, −0.75
   per step and decade of salt, +3.5 per A–Z junction inside a helix and +0.5 per free end, −3.0 per m8G or
   8-Br-G (−2.0 m8A, −1.0 8-oxo-G) and −1.5 per step with a Z-binding protein. These estimates are scaled so
   that r(CG)n turns near 6 M Na⁺ and r(CGC[m8G]CG) near physiological salt, as measured;
2. if the best segment is below +3 kcal/mol (about 1 % Z), adds a hypothesis with that segment built as a
   Z-form duplex and the base pair at each A–Z junction opened (the junction extrudes a pair). Its 2D energy is
   that of its parent plus the estimate. The 3D score is calibrated on right-handed helices and scores any
   left-handed stem far worse, so for the ranking the best Z model is set level with the best model of the
   parent structure and only the estimate decides between them: the Z model is model 1 when the estimate
   favours Z (ΔG < 0, e.g. r(CG)₆ at 6 M Na⁺ or with a Z-binding protein) and follows the first A-form model
   when Z is a minor form. The manifest gives the amount taken out (`helix_form_score_excluded`) and the
   estimated Z fraction for every Z model;
3. builds the Z stem from torsions fitted with RCV's own bond geometry to 1T4X and 2GXB (syn purines with
   C3′-endo, anti pyrimidines with C2′-endo sugars). A built r(CG)₆ duplex lies 1.1–1.4 Å from those structures
   (A-form: 8 Å).

The Z hypothesis gets a quarter of the trajectories extra (at least two), and the first Z stem takes 5–15 s to
build, so the run takes about a quarter to a half longer; the start page includes it in the time estimate. The
manifest lists the candidates and their estimates (`input.zrna`), and the methods text describes the step.

## 4. The window

The window is laid out to leave as much room as possible for the 3D structure *(0.7.4)*: menu bar, toolbar,
panel headers, tab bar and playback bar are compact, and the side panels are narrower (on screens wider than
2,200 px — a 27-inch monitor and up — they are a little wider again, since there the structure has room to
spare). Panels can be hidden or maximised at any time (section 4.3).

| Area | What it does |
|---|---|
| **Menu bar** | File (new prediction, open, save `.rcv`, workspace, **Fetch from the PDB**, PDB/CSV), **Edit** (undo, redo, clear, selection, annotate), View (representation, style, projection, **mouse tool**, overlay, putty, **molecular surface**, **surface and transparency**, 2D window, sequence bar, console, panels, preferences), Color (schemes, background, **palettes**), Conformation, Export (image, figure panels, **plot studio**, video, transition A → B, PDB, CSV, interactive HTML, methods text), **Tools** (section 1, with **compound screening** and **RNA–protein docking**), Plugins (manage, **new plugin from template**, plugin folder, **developer guide**), **Window** (show or hide every part, maximise, full screen — section 4.3), Help (**user guide** `F1`, keyboard and mouse, console commands, plugin guide, methods text & citation, demo ensembles, **what is new**, website, about). The **globe button** on the right chooses the interface language |
| **Toolbar** | start page · open · new prediction · **undo · redo · clear** · **mouse tools** (Select, Pull, Paint with its colour, Label, Measure) · representation · colour scheme · style · background · overlay · putty · **surface** · reset · spin · image · video · 2D window · console |
| **Sequence bar** | the sequence coloured like the structure, numbered, with the dot-bracket of the shown conformation underneath; positions whose pairing changed since the previous conformation are underlined. Click, Shift+click or drag to select; hover to highlight in 3D and 2D |
| **Left panel** | ensembles; conformations in the chosen order with value bar, validation mark and 2D. Hover = orange ghost preview, click = morph, **right-click** = transition video, compare, save as PDB |
| **3D view** | drag rotate, right-/Shift-drag pan, wheel zoom, Ctrl-drag roll; the **left button does what the current mouse tool does** (section 4.1); double-click centre, **right-click: residue menu** (select residue, pair, helix or neighbours; sticks, spheres, hide, label, colour; zoom; measure from here — applied to the whole selection when you click inside it); title, legend, morph badge, annotations, **2D window** in a corner |
| **Console** | the command line (section 9), below the 3D view (`` ` ``) |
| **Timeline** | previous / play / next, scrubber with energy sparkline (drag to morph continuously), morph and hold times, loop |
| **Right panel** | **Energy**, **Switch** (section 7), **Pathway** (section 8.1), **Details** (selection, named selections & scenes, measurements, probing data, conformation facts, all metrics, all conformations, provenance), plugin tabs |

The Energy tab: metric selector, hero value with the change versus the previous conformation, energy profile and
landscape (funnel, topology-aware ensemble map — section 8.2 — or classical MDS) whose marker follows every morph, the additive energy terms and the two-sided
base-pair arc diagram. Measurements appear as their own metric group. The charts are drawn like journal figures
(axis lines with ticks, rotated axis titles with units, open-licence figure font); each has an **export button**
(PDF, SVG, PNG, TIFF, copy), and right-clicking any chart offers the same. Tables use a three-rule (booktabs)
layout; right-click a table to copy it as tab- or comma-separated text.

### 4.1 Mouse tools, annotations, undo

The left mouse button works like in a drawing program. Choose the tool in the toolbar or with one key:

| Tool | Key | Left button in the 3D view |
|---|---|---|
| **Select** | `V` | click selects a residue (Shift adds), drag rotates |
| **Pull** | `G` (or hold `Alt`) | drag a residue to switch conformation (section 6) |
| **Paint** | `B` | click or drag over residues to give them the paint colour (chip next to the tool: palette colours or any colour; residues or single atoms) |
| **Label** | `T` | click a residue to label it; drag labels to move them; double-click or right-click a label to edit text, colour, size, arrow and box; `Delete` removes the selected label |
| **Measure** | `M` | click two atoms for a distance |

**Annotations** are residue labels, region labels (a bracket over a selection, e.g. "anticodon stem") and free
notes or titles placed on the view (Edit ▸ Add a title / note). They follow the structure during morphs and are
included in images, figure panels and videos, and saved in `.rcv` files.

**Undo / redo** (`Ctrl+Z`, `Ctrl+Y` or `Ctrl+Shift+Z`, toolbar arrows, Edit menu) step back and forward through
the edits of the open ensemble: annotations, paint strokes and custom colours, labels, hidden residues and
per-residue representations, measurements, selection, colour scheme, representation, style, background, overlay,
putty, surface and transparency — including changes made with console commands. Each ensemble has its own
history. **Clear** (toolbar eraser, Edit menu) removes one kind at a time — custom colours, display changes,
residue labels, annotations, measurements, selection — or everything at once; clearing can be undone too.

### 4.2 It behaves like a desktop program

The RCV window is a desktop program, not a web page: text cannot be selected by accident (except in text fields
and the console), images cannot be dragged away, and the right mouse button shows RCV's own menus (residue menu
in 3D, export menu on charts, copy menu on tables, cut/copy/paste in text fields) instead of the browser's.
Browser shortcuts are replaced: `Ctrl+F` selects residues, `Ctrl+P` exports an image, `Ctrl` + wheel and
`Ctrl++ / Ctrl+− / Ctrl+0` zoom the 3D view instead of the page; reload, back/forward, view-source and
middle-click auto-scroll are blocked. The window has its own RCV profile (taskbar icon, settings), separate from
your Edge/Chrome profile. Plugin developers can turn on **Developer mode** (View ▸ Preferences) to get the
browser's developer tools back (F12, Shift+right-click).

### 4.3 Language and window layout

**Interface language.** RCV speaks English, 简体中文, 繁體中文, 日本語, 한국어, Español, Français, Deutsch,
Italiano, Português (Brasil) and Русский. Choose the language with the **globe button** (menu bar, and the top
of the start page) or in View ▸ Preferences; the switch is immediate and remembered. Until you choose, RCV
follows the language of your system. Menus, buttons, dialogs, panels, tooltips, messages and the job notes are
translated; in the notes of a run, file paths, the titles of template structures and lines printed by another
program (AlphaFold 3) are shown as they are. Kept in English on purpose, so that results look the same
everywhere: figures and charts (and therefore every exported image, PDF, video and plot), the command console
and its commands, the methods text for manuscripts, and structure data (residue and file names).

**Window layout** (Window menu). Every part of the window can be shown or hidden: the ensembles panel, the
analysis panel, the 2D structure window, the console, the sequence bar, the toolbar, the playback bar, the status
bar, and the title and legend on the 3D view. Hidden panels also have a × in their title bar; the Window menu
shows them again (*Show all panels*). A hidden side panel folds to a **rail** of icons along the window edge: click
one to open the panel again — on the right, each icon opens its tab (Energy, Switch, Pathway, Details, plugin
tabs). **Panel widths** *(0.7.5)*: drag the inner edge of a side panel to make it wider or narrower (the 3D view
keeps at least 360 px); double-click the edge for the default width. Widths are remembered for each screen size,
so a laptop screen and a large monitor each keep their own; *Window ▸ Default panel widths* undoes them. The side panels, the 2D window and the console can be **maximised** to
fill the window — with the button in their title bar, by double-clicking the title bar or from the Window menu —
and `Esc` restores them. `H` hides everything around the 3D view (press again to bring it back), `F11` switches
to full screen, and *Reset window layout* returns to the original arrangement. **Presentation mode** *(0.7.5,
`F5` or Window ▸ Presentation mode)* is for a talk or a shared screen: only the 3D view, full screen, without the
menu bar, with large residue labels, title and legend. The keys keep working (arrows and `Space` to play the
conformations, `R`, `L`, `S` …); `Esc` or `F5` leaves it, and moving the mouse shows an *Exit presentation* button. The layout is remembered between
sessions.

### 4.4 Compare conformations and quality

Select residues of interest, then open **Conformation ▸ Compare conformations and quality**. Choose a
reference model in A and a second model in B. B can be another open RNA of equal length. Verify that
the sequences correspond position by position. Region numbers start at 1, regardless of file numbering.
Enter a range such as `2-8,13-17` and choose **Apply**. Drag to rotate both traces. The morph interpolates
between aligned coordinates and has no physical time scale.

Global RMSD fits all matching C4′ atoms. Local RMSD refits the region separately. Each fit requires at
least three matches. A low local RMSD with a large centroid shift suggests the region moved as a unit.
Choose a displacement to inspect that position in A. Pair F1 measures agreement with A, which may itself
be a prediction. The C3′ TM-score estimate uses fixed correspondence.

**Export ▸ Structure quality report** opens the same comparison. Save JSON for per-position results or
CSV for the model table. The report separates structural agreement, prediction confidence on a 0–100
scale and agreement with loaded experiments. Saving a viewer project includes a `quality.json` report
for that ensemble, using the current model and selection.

## 5. The 2D structure window

A small window in a corner of the 3D view (`D`, View ▸ 2D structure window) draws the secondary structure of the
shown conformation — ViennaRNA NAView layouts computed when the ensemble is opened (a built-in radial layout
otherwise), 5′/3′ ends at the bottom, tall hairpins turned sideways — with:

* nucleotides **coloured exactly like the 3D structure** (any scheme, custom colours included);
* **linked highlighting**: hover a nucleotide in 2D to highlight it in 3D and in the sequence bar, and the other
  way round. Hover text distinguishes Watson–Crick and G–U wobble pairs. Click to select (Shift adds),
  or double-click to select and zoom to the nucleotide and its partner in 3D.
* **switching in step with 3D**: when the conformation changes, the drawing morphs to the new structure as the
  3D model morphs; pairs that break fade out during the first half, new pairs fade in during the second half,
  and new pairs (versus the previous conformation) stay orange; pseudoknotted pairs are purple arcs;
* buttons to move it to another corner and to switch between small, medium and large, and *(0.7.6)* a button
  that **exports the sequence and the 2D structure** as dot-bracket, CT or BPSEQ text (section 14).

The same drawing is used in transition videos, figure panels and the interactive HTML page.

## 6. Pull to switch

Switch on the **Pull** tool (`G`) — or hold `Alt` — and drag a residue: the structure stretches elastically,
the conformation that best reproduces the pull is previewed as an orange ghost with its energy change, and on
release the structure morphs to it (the most stable one among about equally good matches — relatively stable,
not necessarily the lowest). **Explore new conformations** runs the engine with the pull as a temporary bias,
then relaxes the models without it and adds them to the ensemble. In tests on TAR the chosen conformation put
the dragged residue 2.3–3.2 Å from the cursor (screen plane) versus about 6 Å for staying put.

## 7. Switch analysis (Switch tab)

![Switch tab: 2D states, populations and the mutation scan](images/rcv_switch.png)

For RNA switches the question is often *which state dominates, and what would change that?* The Switch tab
answers it at the secondary-structure level with ViennaRNA (Turner 2004 energies):

* **2D free-energy landscape** appears for two or more states. The axes show base-pair distance and
  energy relative to the lowest displayed state. A larger point means a greater share among the displayed
  states. Select a point to view a model. A plot using probing data is labelled as data-informed.
* **2D states** — the distinct secondary structures of the ensemble's conformations (the engine's hypothesis,
  or the canonical nested pairs annotated in 3D), each with its free energy, its probability in the full
  ViennaRNA ensemble, its **share of the population among these states** (Boltzmann) and the number of models
  (click to step through them). The temperature can be changed (0–95 °C), e.g. to look at thermo-switches.
  The MFE and the ensemble free energy are shown for reference.
* **Mutations that shift the switch** — choose states **A** and **B**: every possible point mutation is
  evaluated (3 × length mutants) and shown as a heat map of ΔΔG = ΔG(A) − ΔG(B) of the mutant minus that of the
  wild type: **blue favours A, orange favours B** (diverging scale with a neutral midpoint, saturating at
  ±4 kcal/mol). A mutation that turns a pair into a non-canonical one removes that pair from the state.
  Hover a cell for the shift of the two-state A/B equilibrium; the tables list the strongest shifts in each
  direction with the full-ensemble probabilities of A and B in the mutant (other structures can dominate).
* **Act on it** — click a cell to select the residue in 3D, copy the mutant as FASTA, or **Predict in 3D**
  (opens the start page with the mutant ready to predict). *Colour 3D by mutation sensitivity* colours every
  residue by the largest |ΔΔG| at its position; *Copy scan as table* gives all mutations as tab-separated text.

* **Conditions** — the link under the title opens the Conditions dialog (section 8.3): temperature, Na⁺, a ligand
  that binds an aptamer, and probing data as pseudo-energies. With a ligand, the **ligand response** chart shows the
  share of every state from 1 nM to 1 mM and the half-way concentration of the states that bind.

These are 2D-level estimates; the 3D model scores are not used, and populations are not experimental.

## 8. Transitions, ensemble map, probing data and confidence

![Pathway tab: verdict, routes on the ensemble map and the refolding path of the tRNA prediction](images/rcv_pathway.png)

### 8.1 Pathway tab: how A turns into B

Choose two conformations A and B in the Pathway tab (or *previous → shown*, or Shift+click a point of the map).
RCV answers three questions.

**Is the switch feasible, and along which route?** At the secondary-structure level (ViennaRNA Turner energies under
the conditions of section 8.3) RCV first lets A and B relax into their **basins** — the local minima they reach by
steepest descent. A structure that is not itself a minimum (a frayed NMR model, a model with a strained pair) slides
into its basin before anything else happens, so barriers and rates are measured **between the basins**, as in
barrier-tree analyses. If A and B reach the same basin, no barrier separates them: the verdict says so and shows how
far each lies above the shared minimum (they are fluctuations of one fold, not separate states). Otherwise RCV
computes the direct refolding path (*findpath*: only pairs of A open and only pairs of B form) and routes through
intermediates — the basins of the ensemble's other 2D states and local minima reached by gradient descent from
Boltzmann-sampled structures (fixed seed: the same result every time). The basins and the saddles between them
form a network with Arrhenius rates k = k₀·exp(−(saddle − E)/RT) (k₀ adjustable, default 10⁶ s⁻¹): **transition
path theory** gives committors, the reactive flux and the routes ranked by flux, and the **time to switch** is the
mean first-passage time (MFPT) from the basin of A to the basin of B. The verdict card shows the effective barrier
(RT·ln(k₀·MFPT)), the barriers of the direct path between the structures A and B and of the best single route
between the basins, ΔG(A→B), the half-life of A and a plain-language feasibility statement; a **trap** note
appears when wells deeper than the basin of A — on the A side, or on the way to B — hold the RNA for most of the
switching time (the expected time spent in every node before B is reached comes with the MFPT) and make the switch
at least twice as slow as crossing the best single route. The map shows the routes through 3D conformations (2D-only intermediates are
listed, not drawn); the energy profile shows every base-pair move — the relaxation into the basins (dotted), the
route (solid), the direct path (dashed) and the saddle. Hover a step to see the structure and the pairs that open
or form, highlighted in 3D.

**Which coordinated motions are the bottleneck?** The **cooperative unit** is the set of base pairs that must open
together on the climb to the highest saddle; the **nucleus** is the set of B pairs that form right after it. In 3D
RCV splits the molecule into **rigid modules** — groups seeded by the helices that A and B share, merged while they
still move as one body (fit within 2 Å) — and reports each module's turn (degrees), shift (Å) and screw axis
relative to the largest module, and the time window of its base-pair events along the route; **hinges** are the
flexible residues with the largest backbone change. The module that carries the cooperative unit is named the
**rate-limiting coordinated motion**. *Colour by mechanism*, *by event order* or *by module* paints the view;
**Play the mechanism** morphs A into B with the modules turning in the order of their events (each module keeps its
shape and a distance-geometry refinement keeps the chain connected — an illustration of the analysed mechanism, not
a simulation; *Rigid-module morph* moves all modules together); *Mechanism video…* records it (section 14).

**Which mutations change the switching rate?** The **φ-value scan** evaluates all 3 × length point mutations along
the route: ΔΔG‡ (change of the barrier: blue = faster switching, orange = slower), ΔΔG (change of the A/B balance)
and φ = ΔΔG‡/ΔΔG where |ΔΔG| ≥ 0.6 kcal/mol — φ near 1 where the nucleotide already looks as in B at the saddle
(its A pairs open or its B pairs formed), near 0 where it still looks as in A. The lists name the mutations that
speed the switch up or slow it down most, with the factor on the rate; *Colour 3D by kinetic sensitivity* and
*Copy scan as table* work as in the Switch tab.

Console: `pathway A, B` · `phiscan` · `mechanism [staged|rigid]`. Command line:
`rcv pathway x.rcv --a conf_001 --b conf_005 --scan -o result.json`.

### 8.2 Ensemble map

The **Map** view of the Energy tab (also in the Pathway tab, the plot studio and the HTML page) places
conformations so that map distances follow their C4′ RMSD **under a topology constraint**: every
secondary-structure topology — the abstract shape of its 2D structure, helix nesting only (`[]` one hairpin,
`[][]` two hairpins, `[[][]]` a multibranch helix) — has its own disk that no other topology enters, labelled
T1, T2, … with a small drawing of its 2D structure. Disks are arranged by 3D similarity and linked when the
topologies differ by one helix; inside a disk conformations are placed by RMSD and 2D states stay together. The
caption reports how well neighbourhoods are kept (trustworthiness and continuity; Venna & Kaski 2001) and the
topology purity of map neighbours, for this map and for classical MDS (still available as *MDS*). See
`docs/V07_VALIDATION.md` for a comparison.

### 8.3 Conditions: temperature, salt and ligands

The **Conditions** dialog (Tools menu, or the conditions link in the Switch and Pathway tabs) sets the temperature,
the **Na⁺ concentration** (ViennaRNA salt correction; 1021 mM is the standard state of the Turner parameters) and a
**ligand** that binds an aptamer forming a hairpin or interior loop (motif soft constraint; preset: theophylline
aptamer, Kd 0.32 µM; or your own motif and Kd). Every structure that forms the motif gains −RT ln(1 + c/Kd)
(two-state binding, ligand in excess). Conditions are kept per ensemble, saved in `.rcv` files and used by the
Switch and Pathway tabs. Console: `conditions 25, 150 mM, theophylline 10 µM` · `conditions standard`.

### 8.4 Probing data (SHAPE, DMS)

Tools ▸ **Load probing data** reads a reactivity profile — position and value (RNAstructure `.shape` and most lab
formats), ShapeMapper `.map`, CSV with a *reactivity* column, or one value per line; −999 and NaN mean no data —
and normalises it by the 2–8 % rule unless you switch that off (DMS: A and C only). RCV then

* colours the structure by reactivity (scheme *Reactivity*), and the Details tab shows the profile under the
  pairing of the shown conformation;
* scores every conformation: the area under the ROC curve of reactivity as a predictor of unpaired nucleotides
  (metric *SHAPE agreement (AUC)*);
* reweights the ensemble by maximum entropy to fit the data (metric *SHAPE data weight*; θ sets how far the data may
  move the weights; χ² before and after and the effective number of conformations are reported);
* optionally uses the reactivities as pseudo-energies for the 2D-state populations (Deigan et al. 2009; Conditions
  dialog). These are data-informed estimates, not free energies.

The profile, the fit and the weights are saved in `.rcv` files. Console: `probing file.shape, SHAPE` ·
`probing clear`. Command line: `rcv probing x.rcv --data file.shape [--dms]`.

#### SAXS, FRET and cryo-EM maps *(0.7.5)*

Tools ▸ **Load SAXS, FRET or cryo-EM data…** follows the same path for three more kinds of data: RCV computes
what every conformation predicts, scores its agreement, and reweights the ensemble by maximum entropy so that its
average fits the data. The results appear in a closed section of the Details tab (*Experimental data*).

* **SAXS profile** — `q I [error]` columns (q in Å⁻¹; a file in nm⁻¹ is recognised and converted). Each
  conformation's profile is computed from all heavy atoms (Debye formula, atomic form factors minus the
  displaced solvent; no hydration shell, so a scale and a constant background are fitted, and the fit is most
  meaningful below q = 0.25 Å⁻¹). Shown: the experimental curve with the shown conformation's and the ensemble's,
  reduced χ² and Rg. Metric *SAXS χ²*.
* **FRET distances** — one pair per line: `i j distance [sd]` (Å), or `i j E=0.45 R0=54 [sd=0.05]` for an
  efficiency (the ensemble average of the efficiency is fitted, as measured); `atom=C5'` names another atom than
  C4′. Dye linkers are not modelled; the default error is 5 Å. Metric *FRET χ²*.
* **Cryo-EM map** — MRC/CCP4 file, with its resolution (guessed from the voxel size when not given) and contour
  level. Every conformation is placed in the map (principal axes, then a local search of rotation and shift), its
  density is simulated at the map's resolution and compared with the map above the contour. Metric *Map
  correlation*. A map of a complex should be cut to the RNA first.

Several datasets (SAXS, FRET and a map together) are fitted jointly, from uniform weights; θ sets how far the data
may move the weights (metric *Data weight (SAXS/FRET/EM)*). The SHAPE reweighting above stays separate. Datasets, fits and weights are saved in `.rcv` files. These data
reweight the conformations RCV already has; they do not build new ones.

### 8.5 Reliability: how much of a model to trust *(0.7.6, rewritten in 0.7.8)*

When an ensemble opens, RCV predicts the **local accuracy of every nucleotide** of every conformation — the lDDT it
would have against the true structure — with a small neural network that runs on the local engine in the
background: two dense layers, about 3,200 parameters, numpy only, a fraction of a second per ensemble on a laptop;
no GPU, nothing to download. It reads only the coordinates (41 features per nucleotide: identity, pairing,
stacking, backbone pseudo-torsions, sugar pucker, glycosidic torsion, packing, clashes, chain breaks, and their
averages over the spatial neighbourhood). It is not part of the prediction engine and never changes a structure; it
only scores. RCV then shows

* the metric **Reliability (predicted lDDT)** — the mean over the nucleotides, higher is better — in the Energy
  tab, the conformation list, the plot studio and the HTML page. *(0.7.8)* It is reported on the **0–100 scale the
  field reads as pLDDT**, because it is the same quantity: a structure opened from AlphaFold 3 carries its own
  per-nucleotide pLDDT and that is shown instead of the model's, so one number and one legend cover both;
* the colour scheme **Reliability (predicted lDDT)**, in the four colours of the AlphaFold convention — dark blue,
  light blue, yellow, orange. The band edges are those of whichever produced the number: 90 / 70 / 50 for an
  AlphaFold pLDDT, and 80 / 65 / 50 for the RCV confidence model, which are the edges it was checked at;
* *(0.7.8)* **Details ▸ Reliability: how much of this model to trust** — the same index split into the part a
  prediction gets right and the part it does not: the mean in the **helices**, the mean in the **loops and free
  ends**, a row per region (stem, hairpin, internal loop, bulge, junction, exterior), how many nucleotides fall in
  each band, and the weakest stretches with the element they belong to. On the benchmark the two halves differ by
  about a factor of two — paired nucleotides reach a true lDDT of 0.56–0.63 and unpaired ones 0.30–0.32 — so a
  single mean over a whole RNA hides what matters, and the two are reported apart. *Colour 3D by reliability*
  applies the scheme; *Copy as table* gives the per-nucleotide values.

Switch it off in View ▸ Preferences. Command line: `rcv confidence x.rcv -o confidence.json`; in the window,
`POST /api/reliability` is the same report.

The model was trained on engine models of 132 RNA chains from the BGSU non-redundant set (4 Å) that are kept apart
from the benchmark — no shared equivalence class, below 80 % sequence identity, no benchmark family named in the
entry title — (1,121 models and the native structures; labels: per-nucleotide all-atom lDDT). Cross-validated per-nucleotide correlation r = 0.82; on the benchmark, never
seen in training, r = 0.75 (test split) and 0.84 (dev split), and native structures score 0.86 on average against
0.49 for engine models. Picking the top model by confidence is not reliably better than the engine's own ranking
(better on the test split, worse on the dev split), so the engine's ranking is kept and confidence is shown as an
additional guide to which parts of a model to trust. *(0.7.6)* Checked blind on the 15 CASP16 targets: the four
bands are in the right order (true lDDT 0.42 / 0.59 / 0.69 / 0.71 for very low / low / medium / high), so the
*high* band is somewhat optimistic there. **For a model built on a template, confidence says how native-like
the geometry is, not whether the template was the right one**: a model fitted onto a distant relative can be
shown high and be wrong (one CASP16 target: shown 0.86, true 0.48), so read it together with the template's
identity and coverage in the Details tab.

*(0.7.8)* Two more things were measured on the held-out split and are worth knowing before reading a number.
**The index is not recalibrated**: on models it is already nearly unbiased (mean predicted 0.47 against a true
0.46), and a monotone calibration fitted on the development split did not improve it (mean absolute error 0.117 →
0.121), so none is applied. **It is biased in one place**: an experimental structure scores about 86 rather than
100, because the top of the scale is compressed — a value of 86 on a crystal structure and a value of 86 on a
model do not mean the same thing. The index is also a little less sharp inside a helix than across a whole RNA
(per-nucleotide r on the test split: 0.75 overall, 0.61 among paired nucleotides, 0.54 among unpaired ones), which
is what one would expect when most of the signal is the difference between the two.
Details: `docs/V07_VALIDATION.md`; retraining: `tools/qa_model/`; the region split: `src/rcv/reliability.py`.

### 8.6 Advanced analyses inside the tabs *(0.7.4, 0.7.5)*

Seven further analyses sit at the bottom of the Switch, Pathway and Details tabs as closed sections marked
*advanced*. The interface is otherwise unchanged; nothing is computed until you open a section and press its
button, and results stay while you work. A click on a row or chip selects the nucleotides in 3D and 2D; every
table can be copied (tab-separated, pastes into a spreadsheet).

**Switch tab — Experiments that tell A from B.** For the two states chosen in the mutation scan:

* **Disrupt and rescue.** Double mutants for the classic proof that a helix exists and matters: the first
  mutation breaks a base pair that only one state has (the balance moves to the other state), the second, at the
  partner, restores the pair (the balance moves back). Only designs that leave the other state's pairs intact,
  shift ΔG(A) − ΔG(B) by ≥ 1 kcal/mol and are rescued by ≥ 50% are listed, the strongest first, one per pair;
  *3D* opens the start page with the double mutant.
* **Chemical probing.** The runs of nucleotides that are paired in one state and unpaired in the other: where
  SHAPE or DMS reactivity should differ.
* **Distance labels.** Pairs of nucleotides whose C4′–C4′ distance differs most between the 3D models of the two
  states, ranked by the difference in FRET efficiency (R₀ = 50 Å) minus the spread inside each state; also a
  guide for PELDOR/DEER spin labels. Dyes and linkers add their own length.

**Switch tab — Variants.** Paste substitutions (`G34U`, `34U`, `34G>U`, several changes joined with `+`:
`A12C+G30C`; separate variants with commas or spaces). Positions are the residue numbers RCV shows (for a
structure whose file starts at residue 17, the first nucleotide is 17). An entry that cannot be read is listed
with the reason under the table and the others are analysed *(0.7.6)*. For each variant RCV reports the change of the pairing profile
(1 − Pearson correlation of the per-nucleotide unpaired probabilities of wild type and variant, the measure used
in riboSNitch studies), how many base pairs of the most stable structure are gained or lost, the nucleotide
around which the change is largest and, with two states chosen, ΔΔG and the A share. *Effect* is *small*,
*moderate* (change ≥ 0.1 or ≥ 3 pairs) or *large* (≥ 0.3 or ≥ 8 pairs). Substitutions only: insertions,
deletions and modified nucleotides (m⁶A, Ψ) are not modelled.

**Pathway tab — Folding during transcription.** The most stable structure of every nascent transcript, from
the 5′ end one nucleotide at a time. The chart has one row per transcript length: blue marks a pair that the
full-length structure keeps, orange a temporary one. The curves show how much of conformations A and B (those
chosen at the top of the tab) has formed at each length, and the chips list the lengths at which three or more
pairs break at once (a rearrangement). Each length is at equilibrium: the section shows what the growing RNA
can form, not how fast; polymerase speed and pausing are not modelled.

**Details tab — Structural motifs** of the shown conformation: hairpin loops by type (GNRA, UNCG, CUUG
tetraloops, tri-, penta-, hexaloops), bulges and internal loops with the bend between the flanking helices
(helices of three or more pairs; a 3-nt bulge with a bend ≥ 50° is called *kink-turn-like*), multi-way
junctions with their coaxial stacks, pseudoknot helices, and contacts found from the atom positions:
non-canonical pairs and base triples (two or more hydrogen bonds between coplanar bases, with the base edges:
Watson–Crick, Hoogsteen, sugar) and A-minor contacts (an unpaired adenine reaching the O2′ of a paired
nucleotide). In tRNA-Phe (1EHZ) this finds, for example, the U8·A14 and U54·A58 reverse-Hoogsteen pairs and the
acceptor/T-stem stack. cis/trans is not assigned. Predicted models have few tertiary contacts; experimental
structures show them.

**Details tab — Pockets: where a compound could bind** *(0.7.5)*. Open space on the surface of the shown
conformation that is enclosed enough to hold a small molecule. The structure is put on a 0.8 Å grid; a grid
point is free when no atom's van der Waals sphere plus a 1.4 Å probe covers it, and it is *buried* in a
direction when the RNA closes the space on both sides within 12 Å, along the three axes and the four cube
diagonals (the LIGSITE scan). Free points buried in at least five of the seven direction pairs are clustered,
and a cluster of at least 100 Å³ is a pocket. The threshold was chosen by measuring: on thirty experimental
RNA–compound complexes with the compound removed (`benchmark/screening/pocket_sites.py`), the site it
occupied is the top-ranked pocket in 21 of them and among those found in 24; at six of seven it is 9 and 12,
because most RNA sites are shallow. For each: the volume, how enclosed it is, how much of the lining
lies **outside a Watson–Crick helix** (compounds bind loops, bulges and junctions; the groove of an A-form
helix is where docking programs collect their false positives), the nucleotides lining it, and a **score**
(enclosed × outside-a-helix × size, 0 to 1) that ranks the sites. *only deep pockets (6 of 7)* keeps the
closed sites only: tidier, better separated, and missing the shallow ones that most RNA binders use.

Choose a conformation under *Compare with* and the same sites are measured in both: for the nucleotides that
line a pocket, how much open volume they hold in each conformation (`screening.pockets.volume_near`, so a
pocket that merges with its neighbour or splits in two is still compared, and the superposition of the two
structures does not matter). *Sites that differ between the two conformations* lists them, largest change
first: a site open in one conformation and closed in the other is what a conformation-selective compound
would use. *Colour 3D by pocket* colours each nucleotide by the score of the best pocket it lines.

This is geometry and nothing else: a ranking of sites, not an affinity, and a pocket in a predicted model is
only as reliable as the model — the numbers above come from experimental structures of complexes, where the
compound itself shaped the site. Docking compounds into these pockets is the screening window of §8.7, which
takes its pockets from here. The analysis is also available without the interface:
`from rnafold3d.screening import pockets; pockets.find(xyz, elements=..., residue_of=...)`, and as
`POST /api/insight/pockets` (`conformation`, `other`, `burial_min`).

**Details tab — Target sites.** For antisense oligonucleotides, siRNAs and hybridisation probes: the free
energy needed to open every window of 14–25 nt (ensemble free energy with the window single-stranded minus the
unconstrained one, ViennaRNA; all windows in one pass since 0.7.6, a fraction of a second for 300 nt), the
share of the conformations in which the window is unpaired, GC content and
the antisense DNA sequence (click to copy). The best non-overlapping windows are listed; *Colour 3D by
accessibility* colours every nucleotide by its unpaired probability. Binding strength of the oligonucleotide,
off-targets and chemistry are outside this ranking.

**Details tab — Compare with another ensemble** of the same RNA that is open in RCV (wild type and mutant,
with and without ligand, RCV and AlphaFold 3, a prediction and the experiment; sequences of different length
are matched). The shown conformation is superposed on the first conformation of the other ensemble with weights
that follow the part that stays the same, so a moving domain stands out: displacement per nucleotide, the regions
that moved, RMSD and TM-score, the **local agreement** (share of the distances to neighbours within 15 Å that
agree within 0.5, 1, 2 and 4 Å; insensitive to domain movements — where two independent predictions agree
locally, the region is more trustworthy), the regions whose base pairing differs across the two ensembles, and
the closest pair of conformations between them. Two buttons colour the 3D view by displacement or by local
agreement.

### 8.7 Compound screening window *(0.7.5, experimental)*

**Tools ▸ Compound screening…**, or the button in the Switch tab. A screen is a long job with many
settings, so it opens as a window of its own and the main interface stays exactly as it was. The question
it answers is the one an ensemble with two states makes possible and a docking program cannot ask: *which
compounds fit conformation A much better than conformation B* — the ones that would hold the switch in A.

Four cards, then the table:

1. **Target.** The two conformations (A, the one to stabilise; B, the one to block; B may be left out, and
   then the list is ranked by score alone) and the site: a pocket from §8.6, or the nucleotides selected in
   the main window. Under the site the window says how big the box is, how many nucleotides line it, and
   warns when the site is so wide that only its centre can be screened.
2. **Library.** An SDF, MOL or MOL2 file with 3D coordinates; it says how many compounds were read, how
   many records were rejected and why, and the range of size, weight and charge. **No library ships with
   RCV**; four small compounds (adenine, theophylline, caffeine and preQ1, 3D conformers from PubChem,
   public domain) are included as an example so that a first run takes a minute. A compound is
   docked as the file draws it, so the file has to be prepared (3D, hydrogens, one conformer per record).
3. **Parameters.** Search depth (quick / standard / thorough), poses kept per compound and state, how many
   compounds keep their coordinates, cores, and a limit. Compounds are ionised at pH 7.
4. **Run.** Start and stop, progress with compounds per second and time left, and the table filling from
   the top. Stopping keeps what is already done.

The table is sortable and filterable (selectivity, weight, name) and exports as CSV, or as an SDF of the
kept poses with the scores in it. **Show in 3D** draws the pose in the main window and selects the
nucleotides it touches. *Selectivity* is score(B) − score(A), positive when the compound prefers A; ties
go to the compound whose worse score is better, because a compound that binds neither state selectively is
of no use.

**What the numbers are.** A ranking to choose a few compounds to test. Not an affinity, never kcal/mol, and
not a claim that a compound will bind or block anything. The window itself shows what the scoring function
was measured at, and `docs/SCREENING_STATUS.md` has the benchmarks, including the cases where it fails.
The RNA is rigid in both conformations, so an induced fit is invisible here; what the two-state difference
buys is that the error of the model is largely the same in A and in B.

### 8.8 RNA–protein docking window *(0.7.8, experimental)*

![RNA–protein docking: the RNA, the protein and the parameters of a run](images/rcv_rnpdock.png)

**Tools ▸ RNA–protein docking…**. Give RCV a protein structure and it places it against the conformations of
the open RNA: where it binds, which conformation it prefers, and what that does to the RNA. Like the compound
screening it is a window of its own and the main interface does not change.

The idea behind it is one sentence: **an RNA is not one rigid body.** Its helices are rigid, come out of every
conformation of an ensemble nearly the same, and are the part a prediction gets right; its loops, bulges,
junction linkers and free ends move, are what a prediction gets wrong, and are where a sequence-specific
RNA-binding protein reads the bases. So the two halves are treated differently everywhere: during the search a
protein may press into a loop and not into a helix (a loop can swing out of the way); after a pose is found the
loop and single-stranded nucleotides it touches are **re-sampled in torsion space with the helices held fixed**
and closed again, so the rest of the RNA does not move; and every number is reported for the two parts apart.

Four cards, then the result:

1. **RNA.** Which conformations to dock — every one (the answer to *which one binds*), only the one on screen,
   or the first five — and whether the search is blind or restrained to poses that touch the nucleotides
   selected in the main window. The card says how many nucleotides are in helices and how many are not.
2. **Protein.** A PDB or mmCIF file: one domain or a few. Its metal ions are kept (a zinc finger without its
   zinc is a different molecule), its chains can be chosen, and the card reports residues, net charge and the
   Arg/Lys against Asp/Glu count — an RNA-binding domain is almost always positive, and a negative total is
   usually a sign that the wrong chains were given. **The protein is rigid and is docked in the shape the file
   draws it**, so give it in the shape you expect it to bind in; an AlphaFold model of the domain works.
3. **Parameters.** Search depth (quick / standard / thorough: the protein is turned in steps of about 22°, 18°
   and 13°), poses kept, cores, an optional **expected motif** in IUPAC letters (`AUUGCAC`, `UGCAUG`, `YYYYY`)
   for the mapping score, and the two switches that make this different from docking a rigid RNA — *re-sample
   the loops* and *let the protein press into a loop* — so that you can measure on your own case what they buy.
4. **Run.** Progress per conformation, then the result below.

What the result holds:

* **Which conformation the protein binds**: every conformation with its docking score, next to the rank the
  RNA-only prediction gave it. When the best-scoring conformation is not the one the prediction put first, the
  window says so — that is the shape the protein prefers, chosen from the shapes RCV predicted. **Read the
  whole table, not only its first row.** Measured on the benchmark with the RNA predicted from its sequence,
  the run picked the conformation nearest the bound RNA in only 4 of the 14 cases where it had a choice; on
  U1A it preferred a model 6 Å from the experimental RNA while a 1.7 Å model sat in the same ensemble, and
  its own best pose was on that better model. The ensemble often holds a near-native shape; this score does
  not reliably point at it.
* **The poses**, with the numbers a docking paper reports: buried surface area, atom contacts, hydrogen bonds,
  salt bridges, the **single-stranded share** of the interface, how many of the search's starting points ended
  in that pose, and the score of the **stem half** and the **loop half** of the interface computed on their own.
  *Show in 3D* draws the protein backbone over the structure in the main window and selects the nucleotides it
  touches.
* **The footprint**: the sequence with every nucleotide shaded by how often the kept poses touch it (helices
  underlined), and the **mapping score** — the F1 of that footprint against the motif you gave, with its
  precision and recall. On the U1A–U1 snRNA complex a blind run lands on the AUUGCAC loop with a mapping score
  of 0.88.
* **Does the protein make this RNA more defined?** What the fold pays to keep the bound site single-stranded
  (ViennaRNA, the ensemble free energy with that site forced open minus the unconstrained one), how far the
  nucleotides it pins move across the ensemble against how far the helices move, and what the reliability index
  (§8.5) says about the part it covers. A loop pinned by a protein is more defined than the same loop alone —
  which is a statement about the complex, not a new prediction of the free RNA.

Exports: the poses as CSV, the best complex as a PDB file (RNA as chain R, protein as chain P).

**What the numbers are.** A ranking of poses. Not an affinity, never kcal/mol, and not a claim that this
protein binds this RNA. Measured on fifteen complexes of splicing factors with the intron elements they read
(U1A, U2B'', Nova-2, U1-70K, Sex-lethal, U2AF65, HuD, SF1, PTBP1, SRSF1, SRSF2, hnRNP A1, hnRNP C, TDP-43,
MBNL1):

* with **both molecules from the experimental structure**, the answer is acceptable or better at rank 1 for
  11 of 15 and essentially the experimental complex for 10 of them;
* with the **RNA predicted from its sequence** — what you have when you dock your own prediction — it is 3
  of 15 at rank 1. The benchmark says why: a *ceiling* computed per target (what a perfect pose on that
  predicted RNA could score) has a median of 0.55, so the RNA, not the docking, is usually the limit;
* but the **footprint survives that**: it lands on the experimental interface with a median F1 of 0.97, 0.8
  or better for 12 of 15. On a predicted RNA, read which nucleotides are covered rather than the pose.

A stem-loop whose loop carries the sequence is the case it does well; a bare six-nucleotide single strand
has almost no shape to hold on to, and the benchmark shows that split plainly. Everything, including the
failures, is in `docs/RNP_DOCKING.md`.
Command line: `rnafold3d rnpdock --rna x.rcv --protein p.pdb --motif AUUGCAC`.


## 9. Command console

![Console: selections, colours, labels and measurements](images/rcv_console.png)

Open it with `` ` `` or the terminal button. One command per line, arguments separated by commas; `↑/↓`
history, `Tab` completes commands, keywords, names and conformation ids; pasting several lines runs them as a
script; `help` and `help <command>` explain everything. RCV's command language is its own; its verbs follow the
common vocabulary of molecular viewers, so users of other programs feel at home.

**Selection language** (residue level; combine with `and`, `or`, `not`, parentheses):

| Selection | Meaning |
|---|---|
| `all`, `none`, `sele` | everything, nothing, the current interactive selection |
| `resi 5-12+20` · `pos 1-10` | author residue numbers · sequence positions (`12-18` alone = positions) |
| `resn A+G` · `A`, `C`, `G`, `U` · `chain A` | nucleotide type · chain |
| `paired`, `unpaired`, `pk` | base-paired / unpaired / pseudoknotted in the shown conformation |
| `zrna` | in a left-handed Z-RNA helix of the shown frame (section 3.4) |
| `helix H2` | residues of a helix family |
| `switching` · `changed` | pairing partner differs between conformations · between previous and shown |
| `rmsf > 3` · `moved > 2` | flexibility across the ensemble · displacement since the previous conformation (Å) |
| `within 6 of resi 20` | residues with an atom within 6 Å (shown coordinates) |
| `name P` · `first`, `last` · `<name>` | residues having an atom · ends · a named selection |

Atoms (measurements) are written `residue/atom`, e.g. `34/N1`, `12/C4'`, `pos 5/P`.

**Commands** (aliases in parentheses):

| Command | Example |
|---|---|
| `select [name,] selection` (`sel`) · `deselect` · `count` | `select loop, resi 23-27 and unpaired` |
| `show` / `hide what[, selection]` — cartoon, sticks, spheres, ballstick, labels, everything, ensemble, putty, 2d, sequence | `show sticks, switching` · `hide cartoon, resi 1-3` |
| `rep`, `style`, `projection` | `rep cartoon+atoms` · `style illustrative` |
| `color colour or scheme[, selection]` (`colour`) · `bg colour` | `color orange, loop` · `color elements` · `color default, all` |
| `label selection[, text]` · `label off` | `label resi 34, anticodon` |
| `zoom`, `center`, `orient [selection]` · `reset` · `turn x\|y\|z, deg` · `spin on\|off` | `orient helix H2` · `turn y, 90` |
| `conf id\|number\|first\|last\|previous` (`goto`) · `next`, `prev`, `play`, `stop` · `morph a, b[, s]` · `order`, `metric` | `morph conf_001, conf_005, 2` |
| `distance [name,] a, b` (`dist`) · `angle` · `dihedral` (`torsion`) · `measurements [clear]` | `distance d1, 22/N1, 27/N3` |
| `align a, b[, sel]` (`super`) · `rms a, b[, sel]` · `fit selection\|reset` · `pairs [conf]` · `info` | `align 1, 4, helix H1` |
| `view save name` · `view name` · `view list` · `view delete name` (`scene`) | `view save closeup` |
| `ls` · `delete name` · `set setting, value` | `set morph, 2` · `set labels, every10` |
| `png [w[, h[, dpi]]]` · `save rcv\|pdb\|pdb all\|csv\|workspace` · `video transition a, b` | `png 3000, 2000, 600` |
| `load path` · `fetch PDBID[, chain]` · `run script.rcvs` (`@`) · `echo text` | `fetch 1ANR` |
| `pathway A, B` (`transition`) · `phiscan` · `mechanism [staged\|rigid]` | `pathway conf_001, conf_005` |
| `conditions [°C][, Na mM][, ligand µM \| no ligand \| standard]` (`cond`) · `probing path[, SHAPE\|DMS] \| clear` | `conditions 25, 150 mM, theophylline 10 µM` |

`fetch` downloads mmCIF from the RCSB PDB (internet needed) into `projects/fetched/`. Scripts are text files
(`.rcvs`, `.cmd` or `.txt`) with one command per line (`#` comments); `examples/scripts/tar_switch_figure.rcvs` is an example. Every command run on an ensemble is kept
with it and saved in its `.rcv` file — the *Methods text* dialog shows it as a reproducible figure recipe.

### 9.1 Plain language *(0.7.5)*

When a line is not a command, the console tries to read it as plain English and shows the commands it stands
for before running them: *colour by flexibility* → `color flexibility`; *show the switch at 25 degrees with
150 mM salt* → `conditions 25, 150 mM` and `tab switch`; *compare models 1 and 3* → `align 1, 3`; *make the
guanines orange*, *show sticks for residues 22 to 25*, *label every 10th residue*, *how does conformation 1 turn
into 3*, *zoom in on helix H2*, *save a picture*, *make a video of the transition from 1 to 4*. Several requests
can share a line (*colour by flexibility and show the 2D structure*). It works with patterns on this computer —
no language model, nothing is sent anywhere — so it understands common requests, not everything; `help plain`
lists examples. The command log keeps the commands, not the sentence, so it stays a script that reproduces the
figure. A command that takes no arguments followed by words (*reset the colours*, *stop rotating*) is read as a
sentence, never run with the words ignored.

### 9.2 Recipes *(0.7.5)*

A **recipe** is a named analysis — prediction settings plus the steps that follow (console commands or plain
English: conditions, colours, tabs, views, comparisons) — kept as a small `.rcvrecipe` file (JSON) that a lab can
share, so everyone looks at an RNA the same way. *Tools ▸ Recipes…* lists the built-in recipes (*Riboswitch
report*, *Pull and compare*, *Flexibility overview*, *Publication figure*) and your own: **Run on this
ensemble**, **Use for the next prediction** (its settings fill the start page and its steps run on the result —
also chosen under *Advanced settings ▸ Recipe*), *Save*, *Duplicate* (to change a built-in one), *Export file…*,
*Import file…*, and **From this ensemble's commands**, which turns what you did by hand into a recipe. The
console runs one with `recipe name` (`recipe list`). Your recipes are files in the `recipes` folder of RCV's
settings folder.

## 10. Measurements, named selections and scenes

* **Measure** (`M`, ruler button): click two atoms for a distance; the console adds angles and dihedrals.
  Measurements are drawn as dashed lines with live values that **follow every morph**, and each one is a
  metric, so its value per conformation can be plotted in the energy panel and exported with the CSV table.
* **Named selections** (console `select name, …` or *+ Selection* in Details) are chips you can click to
  reselect, zoom to or delete; any command accepts them by name.
* **Scenes** (`view save name`, *+ Scene*) remember camera, conformation, colours, representation, overlay,
  putty and selection; recalling one flies the camera there and morphs to its conformation.

All of these, plus custom colours, labels and hidden or highlighted residues, are saved in `.rcv` files.

## 11. Files: .rcv, structures, workspaces

* **`.rcv` (File ▸ Save as .rcv, `Ctrl+S`)** — one file per RNA with *all* its conformations and everything
  RCV knows about them. Typically **10–14× smaller than the same models as PDB** (e.g. 20-model TAR NMR
  ensemble: 77 kB vs 1.0 MB), while also containing energies, 2D structures and layouts, validation reports,
  provenance and your view. Opening it is instant (no re-evaluation).
* **Structures**: PDB, mmCIF, multi-model files, rnafold3d run folders. Files opened together form one ensemble,
  in file-name order (`model_2` before `model_10`). All conformations must be the same RNA (matched by position
  when the sequences are identical, else by author numbering).
* **What is bound to the RNA** *(0.7.6)*: a PDB entry often holds more than the RNA chain that RCV analyses.
  Ligands are drawn as sticks (magenta carbons), ions as spheres, and protein, DNA and other RNA chains as thin
  traces (one point per residue); hovering names them (`SAM 301 · ligand`, `ALA 45 · protein`). They move with
  their conformation, also in morphs, figures, videos, `.rcv` files and the interactive page. *View ▸ Bound
  molecules* switches them off and on. They are context only: energies, 2D structures and every analysis use the
  RNA chain alone; hydrogens and water are left out. In an ensemble, only what every conformation has is shown
  (a note says so when something was left out); above 6000 ligand and ion atoms or 30 000 residues of other
  chains, the ones nearest to the RNA are kept. A file without any RNA is refused with a message that says
  what it holds instead.
* **More structures open** *(0.7.6)*: models that a file labels by alternate conformer (e.g. 1ZEV), mirror-image
  L-RNA (0A/0C/0G/0U; opened with a note that the analyses are made for natural D-RNA), nucleotides whose
  component declares a DNA parent although they carry a 2′ substituent (2′-fluoro, 2′-O-methyl …), and
  components without a declared parent, whose base is read from their atoms. Of the two alternate positions
  of an atom, the first in the file is used.
* **Workspace** (`Ctrl+Shift+S`): every open ensemble in one JSON file (larger; opens without the engine).
  RNAconfSwitch sessions (`.rnaconf.json`) and older `.rnaview.json` files still open.
* **Project library** *(0.7.5, File ▸ Project library…, `Ctrl+L`, or the start page)* — every prediction run,
  `.rcv` file and structure you have opened, plus the runs and `.rcv` files in the **watched folders** (the
  projects folder and any folder you add), each with a thumbnail of the structure, its length and number of
  conformations, and the run parameters (engine, models, trajectories, seed, templates). Search by name,
  sequence (paste a stretch of it), folder or parameter; filter by kind; sort by last use, name, length or how
  often opened; one click opens it. Nothing is copied: the library points to the files where they are, and a
  file that was moved or deleted is marked so (× removes it from the library, not from the disk).

### The .rcv format (`rcv/1`)

An `.rcv` file is a ZIP archive — rename it to `.zip` to look inside:

| Entry | Content |
|---|---|
| `mimetype` | `application/vnd.rcv+zip` (first entry, stored) |
| `rcv.json` | manifest (format, app version, sequence, counts, coordinate encoding and SHA-256) and the ensemble document without coordinates: residues, atom names, per-conformation pairs, dot-brackets, energies and terms, validation, helix families, RMSD matrix, similarity map, RMSF, 2D layouts, provenance (engine version, parameters, seeds, source-file checksums), warnings |
| `coords.bin` | coordinates as `rcv-coords/1`: int32 little-endian milli-ångström values per conformation in three planes (x, y, z); conformation 0 stored as differences along the atom order, the others as differences to conformation 0; byte-shuffled; deflated by ZIP. Precision 0.001 Å (as PDB) |
| `bonds.bin` | covalent bonds, uint32 atom-index pairs |
| *(in `rcv.json`)* `context` | *(0.7.6)* what is bound to the RNA: ligand and ion atoms with elements and bonds, one point per residue of other chains, and their coordinates for every conformation |
| `session.json` | the view: camera, representation, style, colours, metric, order, conformation, selection, named selections, custom colours/labels, hidden residues, measurements, annotations, scenes, command log, plugin state (e.g. Distance tracker distances) |
| `thumbnail.jpg` | preview image |
| `methods.txt` | methods paragraph (section 14) |
| `provenance/manifest.json` | the engine's own manifest, verbatim |
| `README.txt` | this description |

`rcv extract` turns it back into PDB files; `rcv info` summarises it; damaged files are detected by the checksum.

## 12. Energies and metrics

**Engine scores** (rnafold3d predictions; dimensionless, kT-like): *Model score* = 3D score + 2D offset,
decomposed into clash, chain closure, restraints, loop feasibility, compaction, helix stacking, hairpin geometry,
electrostatics, torsion prior, loop torsions and the 2D offset; *ΔG of input 2D* (ViennaRNA). Scores rank models;
they are not free energies and ranks are not populations.

**Evaluator energy** (every source, kcal/mol-scaled): ΔG 2D (Turner, ViennaRNA) of the annotated nested
canonical pairs + Debye–Hückel electrostatics + loop/tertiary stacking (−1 per non-helical stack) + steric
clashes (+1 per severe clash). A transparent heuristic for comparing conformations of one sequence.

**Descriptors**: base pairs, pseudoknotted pairs, stacks, radius of gyration, overlaps per 1000 atoms, C4′ RMSD
to the first conformation and to the mean. **Measurements** and **plugins** add metrics. **RMSF** drives the
flexibility colours and putty. **Morphs** are interpolations between superposed conformations — a visual aid,
not a simulated pathway (the mechanism morph of section 8.1 follows the analysed order of events, still without
simulating it).

**Confidence (predicted lDDT)** — mean predicted local accuracy from the optional confidence model (section 8.5).
**SHAPE/DMS agreement (AUC)** and **data weight** — after loading probing data (section 8.4).

## 13. Representations, colours and styles

* Representations: Cartoon, Cartoon + atoms, Sticks, Ball & stick, Spheres — globally (toolbar `1`–`5`) or per
  residue from the console (`show sticks, …`, `show spheres, …`, `hide cartoon, …`).
* *(0.7.7)* A new installation colours the RNA by **Base pairing** (paired, pseudoknot, unpaired), which shows
  the fold at a glance; before, it was Nucleotide. If you never chose a scheme, the change applies to you too,
  once; a scheme you chose is kept. Color ▸ Nucleotide brings the former view back.
* Colour schemes: Nucleotide, Helices, **Structure elements** (stem, hairpin loop, internal loop, bulge,
  multibranch loop, pseudoknot, exterior), Base pairing, **Pairing frequency** (fraction of conformations in
  which a residue is paired), **Switching residues** (partner changes across the ensemble),
  **Reliability (predicted lDDT)** in the four colours of the AlphaFold convention *(0.7.8)*, Flexibility (RMSF),
  Displacement from previous, Position, Nucleotide classic, Uniform, and **Mutation sensitivity** after a
  switch scan. Custom colours from the console go on top of any scheme. Every scheme has a legend.
* Styles: Studio, Illustrative, Glossy, Depth cue, Plain. Backgrounds: white, paper, ice blue, navy, dark,
  black, custom (0.7.7: ice blue and navy replace light gray and slate; a gray you had chosen stays as a
  custom colour). Light and dark interface: since 0.7.7 white panels with pale blue headers under a navy title
  band, and a dark blue instead of a neutral black for the dark interface.
* **Palettes** (Color ▸ Palettes and custom colours…): RCV, **Okabe–Ito** and **Tol bright / muted**
  (colour-blind safe), Pastel and **Grayscale** for print, plus your own. The active palette drives helix,
  structure-element and nucleotide colours, the paint tool, annotations, measurements and the plot studio, so a
  whole figure changes with one click. *Duplicate to edit* makes an editable copy (4–12 categorical colours and
  the A/C/G/U colours); palettes can be copied and pasted as JSON to share them. A **colour-vision check**
  simulates deuteranopia, protanopia and tritanopia and names the closest pair of colours (ΔE in OKLab), so
  you see which colours colour-blind readers may confuse.
* **Molecular surface** (`U`, toolbar, View menu, console `show surface[, selection]`): a smooth Gaussian surface
  computed on your computer (a 76-nt tRNA in about 0.15 s), coloured like the residues under it — any scheme,
  palette and paint colour — and recomputed during morphs and in videos. It can cover the whole RNA or only the
  selection.
* **Transparency per object** (View ▸ Surface and transparency…, console `set transparency, 0.5, surface`):
  separate opacity for cartoon, bases, atoms, surface and the ensemble overlay — for example a 40 % surface over
  an opaque cartoon.

## 14. Publication output

* **Image** (`Ctrl+E`): PNG/TIFF/PDF at journal sizes and 300–1200 dpi, transparent background, legend, labels,
  annotations, measurements and the energy panel (vector in PDF).
* **Secondary structure** *(0.7.6; Export ▸ Secondary structure, the download button of the 2D window, or
  `rcv ss`)*: the sequence with the 2D structure of the conformations as text that other programs read —
  **dot-bracket** (`.dbn`: `>name`, sequence, structure; ViennaRNA, forna, VARNA, RNAstructure `dot2ct`),
  **CT** (`.ct`, mfold and RNAstructure; the last column keeps the residue numbers of the file) or **BPSEQ**.
  Choose the shown conformation, every different 2D structure once (the header lists the conformations that
  share it) or all conformations; a preview shows the text, *Copy* puts it on the clipboard. The structure is
  the one RCV shows — the base pairs found in the 3D coordinates, pseudoknots as `[ ]` —, the ΔG in the header
  is the 2D energy of that structure. Modified nucleotides are written as their parent base.
* **Figure font**: all figure text (images, panels, plots, videos) uses **Liberation Sans**, bundled with RCV
  under the SIL Open Font License 1.1 (free to use and embed; same letter widths as the common Helvetica/Arial
  style that journals ask for). PDF files embed the font (subset), so they look the same on every computer.
* **Plot studio** (Export ▸ Plot studio, Tools menu, or the export button of a chart): publication plots of the
  ensemble at journal sizes in millimetres (single column 89 mm, 1.5 column 120 mm, double column 183 mm, or
  custom), font size in points, optional title and axis labels, PDF/SVG (vector), PNG/TIFF at 300–1200 dpi, or
  copy:
  * **Pairwise RMSD matrix** — C4′ RMSD heat map with a colour bar in Å, optional average-linkage clustering
    with a dendrogram, values in the cells (up to 12 conformations), single-hue ramps (Blues, Grays for print, …);
  * **RMSD to a reference** — first, best by energy, shown, previous or the ensemble mean structure;
  * **Per-residue flexibility (RMSF)** — with a pairing track under the axis and, optionally, the displacement
    since the previous conformation;
  * **Energy vs RMSD (funnel)** — points coloured by 2D state; **energy profile** (line or bars); **2D structure**
    as a vector drawing;
  * **Ensemble map (topology-aware)** — disks per topology with their 2D drawings, points coloured by any metric
    with a colour bar, optionally the A → B routes of the Pathway tab;
  * **Refolding path A → B** — free energy along the best route (and the direct path), route nodes and the saddle;
  * **φ-value scan** — ΔΔG‡ of every point mutation as a heat map with the φ value per position.

  ![Plot studio: clustered RMSD matrix](images/rcv_plots.png)

* **Figure panels** (Export ▸ Figure panels): several conformations in the **same orientation**, lettered
  A, B, C…, each with its name, energy, base-pair count and its **2D structure beside it**, with one shared
  legend; single/1.5/double column width, square, 4:3 or portrait panels, 300/600 dpi, PNG/TIFF/PDF. Presets:
  one panel per 2D state, first four, previous + current.

  ![Figure panels](images/rcv_panels.png)

* **Video**: conformation tour, rotation, rock, tour + rotation, and **Transition A → B**: hold on A, morph to B
  directly or **through intermediates** (the ensemble conformations on the lowest-RMSD route, leg durations
  proportional to RMSD) or as the **mechanism** of the Pathway tab (rigid modules turning in the order of their
  base-pair events), hold on B, optionally back to A, with an optional slow turn. The overlay names A and B
  with their energies, shows a chip for the current leg and plots the metric **along the route** with a moving
  marker; the **2D inset morphs with the structure**. MP4, WebM or lossless PNG frames; 720p to 4K. Right-click
  a conformation for *Transition video current → this*.

  ![Transition video frame](images/rcv_transition.png)

* **Interactive HTML** (Export ▸ Interactive HTML page, or `rcv html`): one self-contained file (~1.3 MB) that
  opens in any current browser without installation or internet — for supplementary material, reviewers and
  collaborators. It shows the 3D structure (rotate, zoom), the conformation list with energies, play and
  morph, representation and colour choices, the energy profile, the 2D structure (morphing too), the
  **ensemble map** (click to morph), the **pathway** of the Pathway tab when it was computed (verdict, refolding
  path, bottleneck, φ-value scan and *Play the mechanism*), the sequence and the methods text.
* **Methods text & citation** (Export or Help menu): a methods paragraph built from what the ensemble records
  (engine and ViennaRNA versions, sampling, seeds, validation, clustering, superposition, RMSD range, what the
  energies mean) — extended by paragraphs on the pathway analysis, the φ-value scan, the ensemble map, probing
  data and the confidence model when they were used, with exact settings and a list of **references** to cite —,
  a software citation, and the command log as a reproducible recipe. Check it against your protocol before use.
* Also: quick PNG (`S`), PDB of one or all conformations, energy table CSV, `.rcv`.

## 15. Keyboard and mouse

Tools: `V` select · `G` pull (`Alt`+drag) · `B` paint · `T` label · `M` measure · `Delete` remove the selected label.
View: `U` surface · `D` 2D window · `` ` `` console · `1–5` representations · `6` backbone tube · `C` colour scheme · `E` overlay ·
`P` putty · `L` labels · `F` centre on selection · `R` reset · `A` auto-rotate · `S` snapshot · `Ctrl++ / Ctrl+− /
Ctrl+0` zoom. Conformations: `←/→` previous/next · `Home/End` · `Space` play. Edit: `Ctrl+Z` undo · `Ctrl+Y` redo
· `Ctrl+A` select all · `Ctrl+F` select (console) · `Esc` cancel / clear. Files: `Ctrl+N` new prediction ·
`Ctrl+H` start page · `Ctrl+O` open · `Ctrl+Shift+F` fetch from the PDB · `Ctrl+S` save .rcv · `Ctrl+Shift+S`
workspace · `Ctrl+E` / `Ctrl+P` export image · `F1` user guide · `?` keyboard and mouse. Window: `H` only the 3D
view · `F11` full screen · `Esc` restore a maximised panel. Mouse: drag rotate, right-drag pan, wheel zoom, Ctrl-drag
roll, left button = current tool, double-click centre, right-click residue menu.

## 16. Plugins

Interface plugins (`*.js` ES modules with `activate(api)`) and analysis plugins (`*.py` with `PLUGIN` and
`compute(sequence, residues)`) are loaded from the `plugins` folder of the user data folder (section 1).
**Plugins ▸ New plugin from template…** writes a working, commented template; **Plugins ▸ Plugin developer
guide** shows the full guide inside RCV (also in [`docs/PLUGINS.md`](PLUGINS.md)). Plugin API version 2 adds
console commands, annotations, the active palette, surface/transparency/colour control and chart export to
version 1 (state, events, navigation, panels, menu items, overlays, colour schemes, metrics); version 3 (0.6.1)
adds per-ensemble metrics, removing metrics and plugin state saved in `.rcv` files with undo/redo. Earlier
versions keep working. Plugins can also listen to the events `pathway` (a finished Pathway analysis),
`conditions` and `probing`. Built-in examples: Distance tracker (its distances are saved in `.rcv` files and can be
undone) and Similarity matrix; Python example
`examples/viewer_plugins/tertiary_contacts.py`. Plugins run with your user rights — install only plugins you trust.

## 17. How it works on your computer

```
RCV window (pywebview / Edge-Chrome app window; WebGL 2 on the GPU)
   │  ES modules + three.js r160 (MIT): viewer, surface, panels, 2D window, console, switch tab, plots, exports
   │  JSON over http://127.0.0.1 (loopback only, per-session token, Host check, strict CSP)
rcv (Python standard-library server)                       src/rcv/
   ├─ data.py        structures → ensemble documents (rcv.document/1), 2D layouts
   ├─ rcvfile.py     the .rcv format (pack / unpack / PDB)
   ├─ jobs.py        prediction, batch and pull-exploration jobs (engine child processes on the CPU cores)
   ├─ switch.py      2D-state populations, mutation scan and ligand response (ViennaRNA)
   ├─ conditions.py  temperature, Na⁺, ligand (aptamer motif) and probing pseudo-energies for ViennaRNA
   ├─ transition.py  refolding paths, network flux (transition path theory), bottleneck, φ scan, rigid modules
   ├─ landscape.py   topology-aware ensemble map and its quality measures
   ├─ probing.py     SHAPE/DMS profiles: reading, normalisation, agreement, maximum-entropy reweighting
   ├─ methods.py     methods text · htmlexport.py  interactive page · ss2dexport.py  dot-bracket, CT, BPSEQ
   ├─ fonts.py       PDF subsets of the bundled Liberation Sans (fontTools; standard PDF fonts without it)
   └─ desktop.py / paths.py  window shells, native dialogs, user folders
rnafold3d engine (numpy, scipy, ViennaRNA)                 src/rnafold3d/
   ├─ templates.py   structure library (data/pdb_rna_v2.npz), alignment, template hypotheses
   ├─ motifs.py      junction geometry from library structures (template-free)
   ├─ cartesian.py   restrained Cartesian refinement and regularisation
   ├─ qa.py          optional confidence model (small neural network, numpy; weights data/qa_v1.npz)
   └─ screening/     pockets, compounds, the RNA as a receptor, the scoring function, its grid, the search
rcv/alphafold.py     AlphaFold Server results and local AlphaFold 3 runs (optional, AlphaFold 3 not included)
```

The engine uses the CPU cores you allow; the GPU renders the view and exports. GPU acceleration of the engine
itself is not implemented.

*(0.7.6)* When something is missing or breaks, RCV says so:

* **No 3D graphics** (remote desktop, a virtual machine without 3D acceleration, graphics acceleration switched
  off, a blocked driver): instead of an empty window, a page names the usual reasons and what to do.
  Predictions from the command line (`rcv batch`, `rcv engine predict`) do not need graphics.
* **Graphics interrupted** (driver reset, waking from sleep): a note covers the 3D view and the view is redrawn
  when the graphics are back.
* **The window was closed without RCV noticing** (browser-window mode): RCV quits by itself after ten minutes
  without a window, unless a prediction is still running. A computer that slept does not count as a closed window.
* **An unexpected error** in the window is reported in a note and written to the log instead of leaving a
  control silently without effect.
* Requests to the local server are refused without the session token before their content is read, and wrong
  values (a word where a number belongs, a list where an object belongs) are answered with a sentence that names
  the value.

### 17.1 Compound screening on the command line *(0.7.5, experimental)*

Everything the screening window (§8.7) does is also a command, because a hundred-thousand-compound screen
belongs on a workstation or a cluster as often as on a laptop, and because a command can be put in a script
and repeated. The numbers these commands produce are rankings, and `docs/SCREENING_STATUS.md` says what
they were measured at:

```
rnafold3d pockets structure.pdb [--burial-min 5] [--json p.json] [--out-map points.pdb]
rnafold3d dock --receptor rna.pdb --ligand compounds.sdf [--pocket 1 | --centre x,y,z | --site-of RES]
               [--exhaustiveness quick|standard|thorough] [--seed 1] [--poses 5] [--out poses.sdf]
rnafold3d screen --state-a A.pdb --state-b B.pdb --library compounds.sdf
               [--pocket 1 | --centre x,y,z | --site-of RES] [--own-pocket] [--jobs 0]
               [--exhaustiveness quick] [--keep-poses 200] [--top 20] [--out ranked.json]
```

`screen` is the two-state screen: it docks every compound into the site in both conformations and ranks
them by score(B) − score(A). By default state B is measured **at the nucleotides that line the site in
state A**, wherever they have moved to, which is the question a switch asks; `--own-pocket` uses the pocket
ranking of state B in its own right instead. Conformations of an ensemble come out as PDB files with
*Tools ▸ Extract conformations as PDB…* or `rnafold3d export-view`.

`--out-map` writes the pocket points as pseudo-atoms, which RCV opens next to the structure; `--site-of
RES` docks into the site of a compound that is already in the file, which is how the redocking benchmark
runs. The poses come out as an SDF with the score of each pose, and `--ligand` reads SDF, MOL, MOL2 and
the compounds of a PDB entry.

The scoring function has the shape and contact terms of AutoDock Vina (Apache-2.0, used as a reference)
plus the three an RNA score needs: stacking against the plane of each base, screened electrostatics with
one −1 per phosphate, and the cost of burying a charge. **The number it gives is a ranking, not an
affinity, and never a kcal/mol.** A compound is docked as the file draws it (no tautomers, no ring
conformers) and the RNA is rigid.

### 17.2 RNA–protein docking on the command line *(0.7.8, experimental)*

```
rnafold3d rnpdock --rna ensemble.rcv --protein domain.pdb [--rna-chain P] [--protein-chains A,B]
               [--conformation 0] [--exhaustiveness quick|standard|thorough] [--poses 10]
               [--site 5-12,20] [--motif AUUGCAC] [--rigid-loops] [--hard-loops]
               [--cores 0] [--seed 20260101] [--out run.json] [--out-pdb complex.pdb]
```

`--rna` takes an `.rcv` ensemble (every conformation is docked, or one with `--conformation`), or a PDB /
mmCIF file, whose models are treated as the conformations. `--site` restrains the answer to poses that touch
those nucleotides, in the numbering RCV shows; `--motif` gives the mapping score of the footprint against that
motif. `--rigid-loops` and `--hard-loops` switch off the two halves of the stem/loop treatment, which is how
`benchmark/rnp/dock_benchmark.py` measures what they are worth. The run prints the poses with their interface
numbers, the mapping score, the conformation table and the stability reading; `--out` writes all of it as JSON
and `--out-pdb` the best complex (RNA as chain R, protein as chain P). Limits and benchmark:
`docs/RNP_DOCKING.md`.

## 18. Testing

* `PYTHONPATH=src python -m unittest discover -s tests` — engine, application back end, `.rcv` format, batch
  input, switch analysis, HTML export, CLI tools, `.rcv` inspect/extract, PDF font subsets, plugin templates,
  icons and (with Node.js) the browser modules: encoders, superposition, colour schemes, selection language, 2D
  layouts, transition paths, pull matching, molecular surface, clustering, palette check, rotated PDF text, and
  (RCV 0.7) conditions and ligand binding, basins, refolding networks, transition path theory and the time spent
  in each node against hand-solved and simulated networks, traps, the φ-value scan, rigid modules against a known rotation, the ensemble map's guarantees, probing
  data, the confidence features and the mechanism morph (exact end points, chain kept).
* `python tools/viewer_smoketest.py` — drives the real application in a headless Edge/Chrome (temporary
  profile; a browser that does not load the test page is started once more, and the report says so) through
  87 scenarios, among them the 2D window, console commands and an example script, the residue
  menu, the switch tab, figure panels (preview and export identical), transition videos, `.rcv` save and reopen,
  HTML export, empty-input demo, a FASTA batch, the Tools menu dialogs, embedded PDF fonts, every plot-studio
  plot, the molecular surface and transparency, the plugin template and guide, desktop behaviour (own right-click
  menus, no text selection, no reload), hiding, showing and maximising every part of the window, all ten
  interface languages (every menu translated, English restored exactly), the in-app user guide, a real
  prediction and a real pull exploration, and (RCV 0.7) the Pathway tab with the φ-value scan and the
  mechanism morph, two models of one basin, probing data saved and restored, conditions, the confidence model, the 0.7 plots and the
  interactive page with the pathway, and (0.7.5) the compound screening window, where `screenwindow` runs a
  real screen of four compounds against two conformations and checks the ranked table and the pose it puts
  back into the 3D view, and (0.7.6) `bound` (a complex with a ligand, an ion and a protein chain: drawn, named on
  hover, following morphs and superposition, switched in the View menu), `audit76` (2D export, the question
  before cancelling, the progress notes, the page without 3D graphics, a lost and restored graphics context) and
  `langstart` (the start page while typing and while a prediction runs with its notes, and the variants table,
  in German and Japanese: no English text left; `langnotes` is the screenshot of the progress page in Japanese),
  and (0.7.8) `rnpwindow` (a real docking run of a small protein against a conformation, the ranked poses with
  their stem and loop halves, and the protein drawn back into the main window), `reliability` (the section in
  the Details tab, its two halves and the colour scheme it switches to) and `tabwrap` (no tab name is cut off
  at any panel width — the bug this version fixes).
* `tests/test_v078.py` *(0.7.8)* — the RNA–protein docking: the protein reader and its typing, the stem/loop
  split, the knowledge-based table's signs, the interface descriptors and their stem/loop halves, the FFT
  (rotations are rotations, and what the transform reports is what the grids say point by point), the loop
  mover (a torsion keeps every bond length and the stems do not move) and its closure, the mapping score and
  the footprint, a whole small run twice for the same answer, the reliability report, and the tab bar.
* `tests/test_v076_audit.py` *(0.7.6)* — the fixes of the 0.7.6 audit: cancelling stops every worker process,
  structures that did not open, readable messages for damaged files and wrong values, the local server, numbered
  sequences, the dot-bracket check, the 2D export in three formats and what is bound to the RNA.

## 19. Desktop builds

See `packaging/README.md` (PyInstaller recipe; Windows build script with Inno Setup, the `.rcv` and structure
file associations;
the MSIX package for the Microsoft Store, `packaging/windows/build_msix.ps1`; macOS `.app`/`.dmg` with the
`.rcv` document type; Linux `.deb`/`.rpm`). Windows and macOS builds must be made on those systems; the
GitHub workflow `.github/workflows/installers.yml` builds all of them (Windows x64 and MSIX, macOS Apple
Silicon, macOS Intel, Linux) on GitHub's machines.

## 20. Limitations

* The switch analysis is 2D-level (ViennaRNA); 3D energies are model scores, not free energies.
* Pathways are computed for nested canonical base pairs (no pseudoknots or tertiary contacts). findpath and the
  sampled intermediates give upper bounds of the lowest barrier; rates are order-of-magnitude estimates that scale
  with k₀. Rigid modules and the mechanism morph are only as reliable as the two 3D models; the morph is an
  illustration, not a simulated trajectory.
* The probing forward model treats unpaired nucleotides as reactive and paired ones as protected; it does not
  model flexibility within loops or protection by tertiary contacts or proteins.
* The advanced sections (8.6) are 2D-level estimates (rescue designs, variants, transcription, target sites) or
  geometric annotations of the given models (motifs, comparison). They suggest experiments; they do not replace them.
* Bound molecules *(0.7.6)* are shown, not modelled: a ligand, ion or protein next to the RNA does not enter the
  energies, the 2D analyses, the pathway or the pull exploration, and conformations made by pulling have none.
* Modified nucleotides *(0.7.6)*: only some have measured nearest-neighbour parameters; the others use an
  estimated correction or are kept unpaired, so treat their 2D effect as a hypothesis. In 3D, pucker and syn/anti
  preferences, steric contacts, and the hydrogen bonds, water bridges and stacking of the modification are
  modelled with estimated strengths; hydrogen bonds are judged by distance only (no angles), the search has no
  stacking term for unmodified loop bases to compare with, and side chains keep the rotamer chosen on the ideal
  nucleotide during the search (they are re-chosen against the finished model).
* Pull switching chooses among computed conformations; explorations take minutes; helices are rigid.
* RNA–protein docking *(0.7.8, experimental)*: the protein is rigid and is docked in the shape its file draws
  it (no side-chain movement, no induced fit on that side); the RNA's helices are rigid by construction and only
  its loops and free ends are re-sampled; the score ranks poses and is not an affinity; and the conformation a
  run picks is the one that fits best among those RCV predicted, which is not the same as the one the cell uses.
  A bare single strand of a few nucleotides has almost no shape for the search to hold on to and is the case it
  fails on most often (`docs/RNP_DOCKING.md`).
* Z-RNA *(0.7.6)*: the A→Z free energies are estimates scaled to a few measured duplexes, not fitted parameters,
  and the Z stem is rigid (one geometry for all alternating sequences); the identification rules need canonical
  pairs and a syn purine in most pairs, so Z-like helices of other sequences or distorted Z helices are not marked.
* Non-canonical base-pair annotation and multi-chain complexes are not supported yet (two strands of a duplex can
  be shown together as one chain, e.g. `A+B`). The molecular surface is a
  smooth Gaussian surface for figures, not a solvent-excluded surface for area calculations.
* Prediction accuracy for large multi-branched RNAs without a related experimental structure is limited (see
  `docs/V2_STATUS.md` and the CASP16 benchmark in the README). Templates come only from the built-in library
  (PDB entries up to November 2026); a template-based model is as good as the template and its alignment.
