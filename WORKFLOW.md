# Slide-tags Flex workflow

This document explains the whole experiment, from the tissue to the final tables, in plain words.
It covers what happens at the bench, how the two sequencing libraries are linked, and what each
computational step does. It also covers how to run it on Terra and how to read the results.

For a short checklist see `RECIPE.txt`. For technical details of each step see `README.md`.

---

## 1. The idea in one paragraph

10x **Flex** measures RNA in single nuclei, using probes instead of reverse transcription.
**Slide-tags** adds space. A tissue section lies on a **puck**: a glass surface covered with beads,
each with a known DNA barcode and a known (x, y) position. Light cuts the bead oligos loose; they
diffuse into the nuclei sitting above them, and the nuclei carry them along through the whole Flex
protocol. Afterwards, each nucleus has both its RNA and a collection of bead barcodes. The bead
barcodes say where on the puck the nucleus was. Sequencing gives two libraries per GEM well:
- a **GEX library** (RNA), read by Cell Ranger;
- a **spatial library** (bead barcodes), read by this pipeline.

The two are linked through the 10x GEM barcode.

---

## 2. Wet lab

> From now on: **fresh frozen tissue, fixed with PFA**. The pilot (`Pilot_FFPE_092026`) used
> **FFPE** sections and only one adapter (see section 2.3). Everything else below is the same.

### 2.1 Steps at the bench

1. **Section and fix.** A fresh frozen section is fixed with PFA.
2. **RNA probes.** The Flex dual probes hybridise to the mRNA in the section.
3. **Adapter 1 on the RNA probes.** A Flex adapter is hybridised to the probes. It carries a
   10-base **Flex barcode** (the "probe barcode", e.g. well `A-D04` = `ACCTGGTTGT`). The excess is
   washed away.
4. **Adapter 2 on the puck (pre-loading).** Separately, the puck's oligos are hybridised with a
   **different** Flex adapter: same structure, taken from another well, e.g. `A-F04`. Excess is
   washed away.
5. **Section on the puck.** The section is put on the pre-loaded puck.
6. **Photocleavage.** Light cuts the puck oligos (bead barcode + adapter 2) loose. They diffuse a
   short distance into the nuclei just above their bead.
7. **Nuclei by douncing.** The section is dounced (mechanical breakage, **no enzymes**) to release
   the nuclei. Each nucleus now carries RNA probes with adapter 1 and puck oligos with adapter 2.
8. **Pool and load.** Nuclei of several sections, each with its own adapters, can be pooled and
   loaded into one or more **GEM wells** (10x chip channels).
9. **In the droplet.** Each droplet has one gel bead with one **GEM barcode** (16 bases), plus a UMI
   per molecule. The gel bead captures both the probes (through adapter 1) and the puck oligos
   (through adapter 2), and gives them all the **same GEM barcode**.
10. **Two libraries per GEM well:**
    - **GEX library**: index `SI-TS-..`, from the probes, carrying adapter 1;
    - **spatial library**: index `SI-TT-..`, from the puck oligos, carrying adapter 2.

    A GEM well can have no spatial library (RNA only), or more than one made from the same cDNA.

### 2.2 Why two adapters, and why they don't mix

Each section has **two Flex barcodes**: `section | adapter 1 | adapter 2`.

| | Adapter 1 | Adapter 2 |
|---|---|---|
| Where it is added | on the RNA probes, in the tissue | on the puck oligos, before the puck meets the tissue |
| Ends up in | the **GEX** library | the **spatial** library |
| Read by | Cell Ranger (`probe_barcode_ids`) | this pipeline (`spatial_probe_barcode_ids`) |
| Tells | which section a nucleus' RNA comes from | which section a spatial read comes from |

The two adapters go on **in separate steps, onto separate molecules, with washes in between**. So
when the puck oligos reach the nuclei, their binding site is already taken by adapter 2. The
probes' binding site is already taken by adapter 1. By design:
- the GEX library carries only adapter 1;
- the spatial library carries only adapter 2.

The pipeline checks this. For every spatial library it counts which Flex barcode each read carries
(section 7.2).

### 2.3 One adapter (the pilot)

In the pilot there was no adapter 2: the puck oligos were captured through adapter 1 as well. So
the spatial reads carried the section's probe barcode. The pipeline still supports this: leave
`spatial_probe_barcode_ids` empty (or leave the column out), and each section's spatial reads are
recognised by its adapter 1.

---

## 3. How the GEX and spatial libraries are linked

Everything hinges on one fact: **inside one droplet, the probes and the puck oligos get the same
GEM barcode.**

```
                       one droplet (GEM barcode AAACCAATCATGGAAC)
             ┌───────────────────────────────────────────────────────────┐
 GEX read    │  GEM barcode + UMI  |  probe ... adapter 1 (ACCTGGTTGT)    │ -> Cell Ranger
 spatial read│  GEM barcode + UMI  |  bead barcode ... adapter 2 (......) │ -> this pipeline
             └───────────────────────────────────────────────────────────┘
```

**Cell Ranger** names each nucleus by its GEM barcode plus its adapter 1. For example,
`AAACCAATCATGGAAC` + `ACCTGGTTGT` + `-1` is "the nucleus of section 1 in this droplet".

**This pipeline**, for each spatial read:
1. reads the GEM barcode (read 1) and adapter 2 (read 2);
2. turns adapter 2 into the section (from the Flex sample file);
3. turns the section into its adapter 1;
4. finds the Cell Ranger nucleus GEM barcode + adapter 1.

The bead barcode in the same read says which bead, so which (x, y) position.

What this means:
- **Two nuclei from different sections in one droplet** have the same GEM barcode but different
  adapters. Both are placed, each on its own puck.
- **Two nuclei from the same section in one droplet** can't be told apart. Both are left out.
- **A bead barcode present on two pucks** is not a problem: the adapter says which puck.
- **Several sections on one puck** works too: each section is placed using only its own reads.

---

## 4. The sequencing reads

**GEX library**: handled entirely by Cell Ranger.

**Spatial library**: read 1 is 28 bases, read 2 is 90 bases.

```
Read 1:  GEM barcode (1-16) | UMI (17-28)

Read 2 (V16 beads, bases 1-based):
GNCCGCCCGACCTGGAT CTGTTTCCTG CCAATTTCC CCCATATAAGAAAACCTGAATACGCGGTT ACCTGGTTGT CGGTCCTAGCAA...
bead barcode 1-17 UP 18-27   random    constant adapter part 37-65   Flex      constant
(9 + 8 bases)     (constant)  28-36                                  barcode
                                                                     66-75
```

The 10-base Flex barcode at bases 66–75 is the **section tag**:
- adapter 2 in the two-adapter design;
- adapter 1 in the pilot.

The pipeline finds its position and orientation by itself from the first 100,000 reads, as well
as the bead type and which read holds the bead.

---

## 5. Input files

Three small files, kept together in
`gs://<bucket>/flex/cumulus_cellranger_inputs/<experiment>/`, plus the FASTQs and the pucks.

### 5.1 The Flex sample file (Cell Ranger's "AuxFile"): one row per section

```
sample_id,probe_barcode_ids,spatial_probe_barcode_ids,emptydrops_minimum_umis,description
brain_section1,A-D04,A-F04,100,coronal section 1 - fresh frozen + PFA
brain_section2,A-E04,A-G04,100,coronal section 2 - fresh frozen + PFA
```

| Column | Meaning | Used by |
|---|---|---|
| `sample_id` | section name (= sample = puck); used in `pucks` and in the output folders | both |
| `probe_barcode_ids` | **adapter 1** (RNA probes) | Cell Ranger + this pipeline |
| `spatial_probe_barcode_ids` | **adapter 2** (puck): a well, or the 10-base sequence. Empty = one-adapter design | this pipeline only |
| `emptydrops_minimum_umis`, `description` | Cell Ranger settings / free text | Cell Ranger |

**Wells and sequences.** A well like `A-F04` is looked up in `flex_barcodes.csv`, in the GitHub
repository and copied into the Docker image. A well that is not in the table stops the run with a
clear message. Then either add it to the table (and rebuild the image) or write the sequence
directly in the column.

The table may list sequences in the opposite orientation from the reads. The pipeline checks this
on the adapter-1 wells, whose real sequence it knows from Cell Ranger, and turns the table around
if needed.

**Rules.**
- Adapter 2 must be different for every section.
- It should not be another section's adapter 1.
- All tags must have the same length (10 bases).

**If Cell Ranger refuses the extra column.** 10x does not document whether extra columns are
allowed. If Cell Ranger refuses it, remove the column and write it in the description:
`coronal section 1 spatial_probe_barcode_ids=A-F04`. The pipeline reads it from there too.

### 5.2 The sample sheet: one line per spatial library

This is the Cumulus sample sheet plus 4 columns, the **same file** for both workflows.

| Column | Example | Meaning |
|---|---|---|
| `Link` | `brain_GEMwell1` | GEM well |
| `Sample` | `SI-TS-G1` | start of the GEX FASTQ names (usually the index; e.g. `FFPEv3_GEX`) |
| `Reference` | `GRCm39-2024-A` | genome |
| `Flowcell` | `gs://…/fastqs/<run>` | folder with **all** FASTQs (GEX and spatial) |
| `AuxFile` | `gs://…/<experiment>-flex_samples.csv` | the Flex sample file above |
| `DataType`, `Chemistry` | `flex-v2`, `auto` | for Cell Ranger |
| `sb_index` | `SI-TT-A6` | start of the spatial FASTQ names (usually the index; e.g. `FFPEv3_spatial`); empty = RNA only |
| `pucks` | `brain_section1=gs://…/Puck.csv;brain_section2=gs://…/Puck.csv` | puck of every section |
| `cellranger_output_dir` | `gs://…/flex/outputs/<experiment>` | the Cumulus `output_directory` |
| `slidetags_output_dir` | `gs://…/flex/outputs/<experiment>/flex_slidetag_out` | where Slide-tags writes |

How to describe each wet-lab situation:

| Situation | Lines |
|---|---|
| one GEM well, one spatial library | 1 line |
| several GEM wells | 1 line per GEM well |
| several sections pooled | nothing extra: sections come from the Flex sample file; list a puck for each |
| two spatial libraries from the same GEM well | 2 lines, same `Link`, different `sb_index`. Slide-tags pools them. Give Cumulus a copy without the extra line |
| GEM well without spatial library | `sb_index` and `pucks` empty |

### 5.3 The inputs JSON

One JSON for both Terra workflows. The shared settings come first, then each workflow's own.
Start from `examples/Pilot_FFPE_092026/Pilot_FFPE_092026-terra_inputs.json`.

---

## 6. Computation

### 6.1 Cell Ranger (Cumulus `cellranger_workflow`, run first)

Cumulus runs `cellranger multi` once per GEM well (`Link`), with the Flex sample file as the
samples table. Cell Ranger uses **adapter 1** (`probe_barcode_ids`) to split the nuclei by section.
It calls the nuclei and counts their RNA. Nothing about Cell Ranger changes with the two-adapter
design.

Output: `<cellranger_output_dir>/<Link>/per_sample_outs/<section>/` (matrices, metrics, web summary).

### 6.2 Slide-tags (`slidetags_flex`, run after Cell Ranger)

One Terra launch runs three kinds of jobs:

```
list_lines                         which lines have a spatial library; which sections exist
run_line   x every spatial library STEPS 1-7, all in parallel
summarize  x every section         STEPS 8-9, all in parallel, after all run_line jobs
```

**Per spatial library (`run_line`).**

1. **Download** the Flex sample file, the pucks, Cell Ranger's list of nuclei (`barcodes.tsv.gz`)
   for each section, and the spatial FASTQs.
2. **Load the pucks.** Beads with an N or a low-complexity barcode are removed.
3. **Load the nuclei and the adapters.**
   - Adapter 1 of each section is read from the Cell Ranger barcodes.
   - Adapter 2 comes from `spatial_probe_barcode_ids`.
   - The **section tag** is adapter 2, or adapter 1 if there is no adapter 2.
   - Nuclei of the same section sharing a droplet are left out.
4. **Read the spatial reads.** Each lane is read in parallel. A read pair is kept if:
   - (1) it is long enough;
   - (2) its UMI is fine;
   - (3) it has the constant "UP" sequence;
   - (4) its bead barcode matches one bead;
   - (5) its tag matches one section.

   Barcodes and tags may have 1 mismatch. Reads are counted per (section, GEM barcode, UMI, bead).
   At filter 5 it also counts **which Flex barcode** each read carries: the design check of 7.2.
5. **Spatial UMIs per nucleus** (per section, only that section's reads):
   - match the GEM barcode to a nucleus (1 mismatch allowed);
   - drop reads not from a nucleus (empty droplets);
   - drop chimeras (a UMI seen on several beads keeps only its main bead);
   - count UMIs per (nucleus, bead).
6. **Place each nucleus (DBSCAN).**
   - A nucleus' beads should form one spot on the puck, so DBSCAN looks for clusters of its beads.
   - `eps` is the median distance from a bead to its 36th nearest bead.
   - `min_pts` (how many UMIs make a cluster) is chosen once per library: the value that gives
     exactly one cluster for the most nuclei.
   - A nucleus with exactly one cluster is **placed** at its UMI-weighted centre.
   - Clusters closer than `eps × cmes` count as one.
   - "Dynamic DBSCAN" also gives each nucleus its own best `min_pts` and a **score**: 1 = one
     clear spot, 0 = two equal spots.
7. **Save** to `<slidetags_output_dir>/<Link>_<sb_index>/`.

**Per section (`summarize`).**

8. **Merge** everything of one section:
   - all GEM wells;
   - all spatial libraries; libraries of the **same GEM well** are pooled and every nucleus is
     placed once (a single library is used as it is);
   - RNA analysis: normalise, 2,000 variable genes, PCA, UMAP, Leiden clusters, %mito. There is
     no batch correction.

   It writes `coords.csv`, `files.csv` and `qc_per_library.csv`.
9. **PDF report** of the section.

---

## 7. Results and how to read them

### 7.1 Files

```
<slidetags_output_dir>/
├── summary/<section>/
│   ├── <section>_summary.pdf   the report: start here
│   ├── coords.csv              every nucleus: GEM well, barcode, x, y, placed, score, status, RNA cluster, UMAP
│   ├── files.csv               where every file of the section is (Cell Ranger + spatial + puck + FASTQs)
│   └── qc_per_library.csv      QC per GEM well x spatial library
└── <Link>_<sb_index>/          per-library results (inputs of the summary)
    ├── library.json            read filters, matching, Flex barcodes seen, adapters
    ├── summary.csv
    └── <section>/coords.csv, umis.csv.gz, log.json, ...
```

`spatial_status` in `coords.csv`:

| Value | Meaning |
|---|---|
| placed | one clear spot |
| not placed (no cluster) | too few spatial UMIs |
| not placed (2+ clusters) | two separate spots |
| left out | shared its droplet with a nucleus of the same section |
| RNA only | its GEM well had no spatial library |

### 7.2 Checking the two-adapter design

**PDF page 6** (one per spatial library), table *"Flex barcodes in the spatial reads"*, and
`qc_per_library.csv` (row *"% reads with its adapter 1"*):

| Label | Expected | If not |
|---|---|---|
| `<section>: adapter 2 (tags the spatial reads)` | almost all reads | — |
| `<section>: adapter 1, RNA probes` | ~0% | RNA adapter reached the puck oligos: separation/washes didn't fully work. These reads are **not** used |
| `<well> (Flex barcode not used in this experiment)` | ~0% | contamination, or a wrong well in the Flex sample file |
| `no known Flex barcode` | a few % (sequencing errors) | much more: a different read structure |

If the tags are almost absent from the reads, the run stops at step 4 and prints which known Flex
barcodes *are* in the reads. Usually a well was typed wrong in the Flex sample file.

On the GEX side, adapter 2 on RNA probes would show up as GEX reads whose probe barcode belongs to
no sample. Cell Ranger does not assign those reads to any section.

### 7.3 The rest of the PDF

1. Overview: adapters, GEM wells, % placed, map.
2. QC per library.
3. GEX metrics.
4. Cell calling.
5. RNA UMAP and clusters.
6. Spatial metrics per library.
7. Spatial counts.
8. Puck.
9. Choice of `min_pts`.
10–11. Nuclei with 1 and with 2 clusters.
12. Dynamic DBSCAN.
13–14. Placement coloured by cluster and by UMIs.
15. RNA vs spatial.
16. Pipeline checks.

---

## 8. Running on Terra

1. Put the FASTQs (all directly in one folder) and the pucks in the bucket.
2. Write the Flex sample file, the sample sheet and the JSON (section 5); upload them.
3. **Terra → Workflows → `cellranger_workflow`**: upload the JSON → Save → Launch. Wait until done.
4. **Terra → Workflows → `slidetags_flex`**: upload the same JSON → Save → Launch.
5. Open `summary/<section>/<section>_summary.pdf`.
6. To redo only the summaries, set `slidetags_flex.only_summarize = true` and launch again.

**Updating the code**:
- change the files on GitHub;
- GitHub → Actions → *Build Docker image* with a **new** tag;
- set `slidetags_flex.docker` to that tag;
- Dockstore/Terra pick up the WDL from `main` by themselves.

---

## 9. Glossary

| Term | Meaning |
|---|---|
| Section / sample | one tissue section on one puck; one row of the Flex sample file |
| Puck | bead array with known barcode positions (`Puck.csv`: barcode, x, y) |
| GEM well | one 10x chip channel; one `Link` |
| GEM barcode | 16 bases, one per droplet, shared by the GEX and spatial reads of the droplet |
| Flex barcode / probe barcode | 10 bases on a Flex adapter, named by its well (e.g. `A-D04`) |
| Adapter 1 | Flex adapter on the RNA probes; Cell Ranger's `probe_barcode_ids` |
| Adapter 2 | Flex adapter pre-loaded on the puck; `spatial_probe_barcode_ids` |
| Section tag | the Flex barcode in a spatial read that says its section (adapter 2, or adapter 1 if there is none) |
| UMI | 12 bases; one per captured molecule |
| SB / bead barcode | the bead's barcode in spatial read 2 |
