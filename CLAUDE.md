# CLAUDE.md

This file provides guidance to Claude Code when working in this repository.

**First-time reader: start with [`ONBOARDING.md`](ONBOARDING.md).** It covers the project mission, public-by-default warning, cell-type scope, linked-repo separation, methodological conventions (DMSO-only baseline, SQANTI PTC bias, mashr conventions, speculation-vs-observation discipline, 5-step verification), figure conventions, and the manuscript-edits-as-find/replace-pairs rule. CLAUDE.md (this file) covers repo-internal navigation only.

## Project at a glance

NMD long-read paper repo. Manuscript phase (May 2026). Lead authors: Leshem, Kasai, ..., Randell, Castaldi. The paper characterizes nonsense-mediated decay across primary human lung cell types using paired short-read + PacBio Iso-Seq under SMG1 inhibition, and trains a CNN + ORF-features hybrid to predict NMD from sequence. Headline finding: NMD prediction is bottlenecked by ORF identification, not feature engineering.

**Manuscript scope:** 4 cell types — AT (alveolar type 2), DD (large airway epithelial, submerged), FB (fibroblast), MV (microvascular endothelial). DD_ALI and DO_ALI are in the data and per-cell-type mashr outputs but excluded from primary manuscript analyses due to low SR-vs-LR effect-size correlation.

## This repo is not the paper's cited code

The manuscript of record (`paper/NMD manuscript 2026.7.17.md`, exported 2026-08-19) does not cite
this repo. This repo is the working history, public on GitHub as `peter4244/nmd_isopair_analysis`.
The paper's code and data live in these sibling folders under `~/claude_projects/`:

| Folder | Role |
|---|---|
| `nmd_lung_longread_reproduction` | **The cited analysis code.** Public, Zenodo 10.5281/zenodo.21897099. It is *generated* from `nmd_lung_longread_2026`; its `PUBLISHED_FROM` file names the source commit. Don't edit it directly. |
| `nmd_lung_longread_2026` | Private source of the reproduction package (sections 1–5). Make code changes for the paper here. **Also the verification record for the submitted manuscript** (the revision's is in `nmd_revision_2026`; see Reminders) — `docs/issues.tsv`, `docs/claim_status.tsv`, `NUMBERS_TO_CHANGE.md`, `docs/decisions.tsv` — and the integration point for Yul's work, which arrives on its `origin/yul_revision` branch. |
| `nmd_deposit_2026` | Build scripts and checksums for the Zenodo source-data record 10.5281/zenodo.21544336, which also holds the `nmd_1.3.sif` container. |
| `ncbi_submissions` | GEO GSE329233 submission tooling. |
| `nmd_lung_atlas_site` | The browser at nmd-lungcells.castaldilab.org. |
| `nmd_scanning_model_2026` | A **separate, later paper** (the scanning-selection model). Not part of this manuscript. |

The other cited repos (Isopair, Isocall_v1, NMD_orf_model_v5_4ct, sqanti3_by_chromosome) are in
the linked-repos table below. When a figure or number here disagrees with `nmd_lung_longread_2026`,
the latter is what the paper reports. Figure 5's composite, for example, is copied from there and
can't be rebuilt from the panel files in this repo.

## Repository structure (current)

```
nmd/
├── ONBOARDING.md                       # Start here for context
├── README.md                           # Public-facing repo description
├── CLAUDE.md                           # This file — navigation
├── paper/
│   └── NMD manuscript 2026.7.17.md    # Manuscript of record, markdown export (Google Doc is source of truth)
├── code/                               # Analysis scripts (124 tracked R/Rmd/py files)
├── figures/
│   ├── README.md
│   └── lib/                            # Shared figure primitives, geometry, validators (see figures/README.md)
├── pheno/                              # Donor / sample metadata
├── shortread_dge/mashr/                # Gene-level mashr DGE per cell type (6 CTs available)
├── isocall_dge/mashr/                  # Isoform-level mashr DIE (4 CTs: at, dd, fb, mv)
├── isocall_dge/old/mashr/              # Archived 6-CT isoform mashr (DO_ALI, DD_ALI still here)
├── results/                            # gitignored
│   └── isoform_transitions/Version_6.0/   # FORCE-TRACKED exception; the Isopair analysis pipeline lives here
├── tmp/                                # gitignored; regenerable analysis outputs
└── data/, resources/, sqanti/, reference_files/   # gitignored; large reference / raw data
```

## Cell-type abbreviations

| Code | Cell type | In manuscript scope? |
|---|---|---|
| AT (or AT2) | Alveolar type 2 | ✓ |
| DD | LAE, submerged | ✓ |
| DD_ALI | LAE, air-liquid interface | ✗ |
| DO | SAEC, submerged (rare) | ✗ |
| DO_ALI | SAEC ALI (= grant Aim 1 prep) | ✗ |
| FB | Lung fibroblasts | ✓ |
| MV (or MVE) | Microvascular endothelial | ✓ |

**Label rename (April 2026):** `AT → AT2`, `DO → DO_ALI` in canonical labeling. Files pre-dating commit `1cd5328` use the older labels.

## Data file conventions

**Filename date-stamp:** `yyyy.m.d` (e.g., `2026.3.10`). When writing a new analysis output, use today's date.

**Per-cell-type mashr CSVs** (`shortread_dge/mashr/`, `isocall_dge/mashr/`, `isocall_dge/old/mashr/`):
- `ensembl_gene_id_version` (or `txid`), `logFC`, `adj.P.Val`, `nmd_responsive`, `hgnc_symbol` (and `gene_id`)
- `logFC` is the **mashr posterior mean**.
- ⚠️ **`adj.P.Val` is the mashr `lfsr`, despite the limma-style column name.** Verified
  2026-07-24 across all 8 per-CT `2026.3.10` files (4 gene-level + 4 isoform-level):
  `adj.P.Val` is identical to the matching `Smg1i_in_<CT>` column of
  `mashr_{,isoform_}lfsr_2026.3.10.csv`, and `logFC` identical to the posterior-means
  column — max |difference| = 0 in every case.
  *(An earlier version of this note said `adj.P.Val` was the limma-voom FDR "NOT the mashr
  lfsr". That was wrong. Do **not** join to the shared lfsr file to apply the mashr rule —
  the per-CT file already carries it.)*
  Not verified for the archived 6-CT files under `isocall_dge/old/mashr/`, nor for
  `*_doali` / `*_ddali`, which have no column in the 4-CT shared objects.
- `nmd_responsive == TRUE` means `mashr lfsr < 0.05 AND posterior mean > 0` — which in these
  files is therefore **exactly** `adj.P.Val < 0.05 & logFC > 0` (0 discordant rows of 25,955
  genes / 162,800 isoforms per cell type).

**Shared mashr objects** (`mashr_{lfsr, posterior_means, ...}_2026.3.10.csv`):
- Wide format with one column per cell type (`Smg1i_in_DD`, `Smg1i_in_AT`, etc.)
- 4-CT scope (`DD, AT, FB, MV`). DO_ALI and DD_ALI are NOT in the shared 4-CT objects.

**Phenotype** (`pheno/`):
- `nmd_pheno_longreadbamids_YYYY.M.D.csv`
- Columns: `lib.size`, `norm.factors`, `id` (donor), `sample`, `treatment` (Smg1i / DMSO), `ct` (cell type), `sample_num`, `bam`

## Loading data (quick reference)

```r
library(data.table)
# Gene-level mashr (DO_ALI included)
gene <- fread("shortread_dge/mashr/nmd_mashr_dge_doali_2026.3.10.csv")
sig  <- gene[adj.P.Val < 0.05]
nmd  <- gene[nmd_responsive == TRUE]

# Isoform-level mashr (4-CT only)
iso <- fread("isocall_dge/mashr/nmd_mashr_die_dd_2026.3.10.csv")

# Shared mashr (wide; 4-CT)
lfsr <- fread("shortread_dge/mashr/mashr_lfsr_2026.3.10.csv")
```

```python
import pandas as pd
gene = pd.read_csv("shortread_dge/mashr/nmd_mashr_dge_doali_2026.3.10.csv")
sig  = gene[gene["adj.P.Val"] < 0.05]
nmd  = gene[gene["nmd_responsive"] == True]
```

## Reminders that bite

- **There are two verification records, one per manuscript version. Check which one you need before reading either.**
  The *submitted* manuscript (2026-08-19 snapshot) is checked in `nmd_lung_longread_2026` (`docs/issues.tsv` and the
  files named in the table above). The *revised* manuscript (the Genome Biology revision, live in Google Docs since
  2026-11-18) is checked in a separate private revision repo, `nmd_revision_2026`: its claims registry and its
  step-5 rebuild results. Sentences, numbers and claim ids differ between the two, so an open issue in the
  August ledger may be about a sentence that no longer exists. On 2026-12-23 a list of "open items" was drafted
  from the August ledger and was mostly obsolete against the revision.
- **`paper/VERIFICATION_ISSUES.md` is SUPERSEDED (2026-12-23).** For the submitted manuscript its successor is
  `nmd_lung_longread_2026` (see the table above). The July F-items were never migrated — they were
  re-derived there under claim ids — so reading that file as current misleads in **both** directions:
  it rates F-11 as blocking (retracted upstream) and F-1 as minor (upstream, that sentence does not
  reproduce and its population does not exist in the producer). The file carries a full mapping table.
- **The `yul` remote on this repo is stale — do not reconcile against it.** Yul's work reaches the paper
  through `nmd_lung_longread_2026`'s `origin/yul_revision`. This remote's tip `964d21a` is not in that
  repo at all. That mistake was made on 2026-12-23.
- **Baseline expression = DMSO samples only.** Never use limma's `AveExpr` or any pooled CPM as a baseline.
- **SQANTI/TD2 CDS calls are biased against PTC-containing ORFs.** For main-ORF PTC substrates, use reference-projected ORFs from the `NMD_orf_model_v5_4ct` repo. Exception: uORF-mediated NMD (e.g., ATF4) is fine with SQANTI CDS.
- **Every `git push` goes to BOTH Channing GitLab and PUBLIC GitHub.** No staging gate. Review before committing anything sensitive. (See ONBOARDING.md §4.)
- **`results/` is gitignored except for `results/isoform_transitions/Version_6.0/`.** Anything you save elsewhere under `results/` is invisible to git.
- **Manuscript prose changes return as Google Docs find/replace pairs, not commits to the markdown.** The Google Doc is the source of truth.

## Linked repos (the model and the package live elsewhere)

| Repo | What lives there |
|---|---|
| `peter4244/Isopair` | The Isopair R/Bioconductor package (gene-matched isoform pair analysis, splicing event detection, PTC attribution) |
| `peter4244/NMD_orf_model_v5_4ct` | Canonical source for the manuscript's deep-learning model **code** — `03_train.py`, `config.yaml`, `model.py`, DeepSHAP scripts. **Not its methods:** that repo's `METHODS.md` was retired to a pointer on 2026-08-11 because it had drifted from the paper, and the Supplemental Methods is now the single description. Its `README.md` describes the deposited checkpoint (1000 nt windows, seed 42; test AUC 0.926 / AUPRC 0.818) |
| `peter4244/NMD_orf_model_v5` | **DEPRECATED — do not cite, do not include in the citable deposit.** Predecessor of v5_4ct; logic-identical training code but pre-4-CT-scope, and its AUPRC (0.781) does not match the manuscript (0.833). Never cited as a result source in `results_to_code_map.md`. |
| `peter4244/Isocall_v1` | **The long-read processing pipeline (M3)** — Pete's Nextflow wrapper around PacBio Isocall: `main.nf`, `Dockerfile`, `environment.yml`, `conf/`, `modules/`. Turns raw Kinnex reads into isoforms. A working copy sits at `isocall_pipeline/` but is **gitignored and not a submodule**, so it is invisible to this repo — cite the GitHub repo, don't rely on the local dir. Channing mirror: `changit:repjc/Isocall_v1`. |
| `peter4244/Isoscope`, `peter4244/Isovar` | Per-gene isoform annotation/visualization; variant→isoform sQTL tooling |

**For the deep-learning model, the methods ARE the paper's Supplemental Methods** (section "Deep
Learning Model") — do not go looking for a fuller version in the model repo, and do not write one
there. A second methods document is how the two drift: the retired one marked the superseded 500 nt
window configuration as published, kept the six-cell-type lineage, and reported a 39,938-isoform
dataset where the deposited model uses 41,776. For the other linked repos, pull from their vignettes
and READMEs — and never from anything in this repo's `results/`.

## Working in this repo

- **Branch from `main`** for feature work; `main` is the dual-push target.
- **Figure work: open `~/.claude/memory/figures_workflow_INDEX.md` FIRST** for any figure task (new panel, edit, legend, mockup). It sequences the universal workflow. Publications runbook: `figures_workflow_publications.md`.
- **Use the figure tooling in `figures/lib/`** (not `~/.claude/`) so figures stay reproducible for both Pete and Yul. `ggplot_style.py` is the SSOT for fonts/colors; `validate_figure_layout.py` has the six-validator gate.
- **Save analysis outputs to `tmp/`** (regenerable, gitignored) or to `code/` (tracked) — never to `results/` outside the force-tracked Version_6.0 subtree.
- **For deep-learning model work, clone `NMD_orf_model_v5_4ct` separately.** This repo doesn't contain training code; a stale local rsync mirror exists at `results/isoform_transitions/NMD_orf_model_v5/` but is not version-controlled and should not be edited.

## Where to go next

- Project context, conventions, and collaboration rules → [`ONBOARDING.md`](ONBOARDING.md)
- Figure tooling and style guide → [`figures/README.md`](figures/README.md)
- Manuscript markdown → [`paper/NMD manuscript 2026.7.17.md`](paper/NMD%20manuscript%202026.7.17.md)
- The paper's cited code → `~/claude_projects/nmd_lung_longread_reproduction` (built from `nmd_lung_longread_2026`)
- Isopair analysis pipeline → [`results/isoform_transitions/Version_6.0/isopair_wrapper/`](results/isoform_transitions/Version_6.0/isopair_wrapper/)
