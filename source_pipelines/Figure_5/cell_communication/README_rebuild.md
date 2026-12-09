# Figure 7: rebuild notes (clean folder)

## Flow
| Step | Script (`extract_scripts/`) | Output |
|---|---|---|
| Figure 4 UMAP table | staged: `intermediate/figure4_umap_activity_expression.parquet` (checked against Figure 4 `fig4_cd_final.h5`) | `intermediate_rerun/data/` |
| b–d overlap tables | copy of `02_scknife_analysis/data/cellsignaling/major/overlap/{pathway_overlap,lr_harmonized_overlap,correlation_results}_significant.csv` (no saved script; byte-identical) | `pathway_overlap.csv`, `lr_harmonized_overlap.csv`, `strength_correlation_filtered.csv` |
| paired specimens / screen | `prepare_figure7_paired.py` (needs `FIG7_PATIENT_MAP`) | `paired/` |
| e–g, l–o tables | `prepare_figure7_known_new.py` | `known_new/` |
| h–k UMAP table | `prepare_figure7_pdgf_umap.py` (reads the 15 GB activity parquet) | `known_new/PDGF_umap_activity_expression.parquet` |
| orchestration + public export | `rebuild_fig7_data.py` (new; uses `common/deidentify.py`) | `intermediate_rerun/data/` (original IDs) → `data_rerun/` (P1–P7) |
| page | `02_plot.ipynb` → `render_current.py` | `outputs_rerun/Figure_7_main_panel.{pdf,svg,png}` |

Kernel `bgnmf`. The rebuild takes about 4 minutes with a peak of about 6 GB of memory.

## Rerun result (2026-11-24)
- 42 of 45 rebuilt files are byte-identical to the submitted `data/`, parquets included.
- The 3 preparation manifests differ only in recorded source paths. Their input hashes (28 files), checks and output hashes are identical. So the clean base inputs are byte-identical to the originals.
- The A–O page rendered from `data_rerun/` is pixel-identical to the submitted `Figure_7_main_panel.png`, and so is the page rendered from `data/`.
- Figure 6's patient bridge reads `known_new/PDGF_major_paired.csv`; the rebuilt copy is identical.

## Changes
- `render_current.py`: `FIG_DATA_DIR` / `FIG_OUTPUT_DIR` added; the copies into the May submission folder and the manuscript `Fig_07.pdf` were removed. Before this, running the public `Figure_7.ipynb` from the clean folder would have written to `clean_scKNIFE_submitted/May_2026_clean_version_redo/...`. Note that `Figure_7.ipynb` (via `plotting.py`) still renders into `outputs/`; use `02_plot.ipynb` to render into `outputs_rerun/`.
- `prepare_figure7_paired.py`: no `--workspace` needed; the crosswalk comes from `FIG7_PATIENT_MAP`; output goes to `intermediate_rerun/`. The copy into the second (manuscript) package was removed.
- `prepare_figure7_known_new.py`, `prepare_figure7_pdgf_umap.py`: read the clean base through `common/legacy_paths.py` and write to `intermediate_rerun/`.
- Moved to `extract_scripts/_not_final/`: `extract_figure7_minor_data.py` (earlier collagen package builder; see the README there).
- `common/deidentify.py` now also relabels string columns in `.parquet` files, as the GH export did.

## Not rebuilt / leftovers
- Most files in `data/` are not read by `render_current.py` and are not rebuilt: the collagen, SPP1, THBS, FN1 and VEGF matrices, `concordance/`, `plot_ready/Figure_7_AO_base.svg`, `h_graph_umap_scores.parquet`, `specimen_expression_support*`, `matrix_story_*` and others. They are leftovers of the superseded A–I and collagen layouts, including the legacy `vegf_*` tables.
- `outputs/panels/` A–J are standalone panels of the superseded A–I layout, drawn by `context_plotting.py` (nothing imports it). They are not panels of the submitted A–O page.
