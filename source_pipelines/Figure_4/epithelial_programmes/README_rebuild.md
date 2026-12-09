# Figure 5: rebuild notes (clean folder)

## Flow
| Step | Script (`extract_scripts/`) | Output |
|---|---|---|
| stage inputs + RNA depth | `stage_fig5_inputs.py` (new) | `intermediate_rerun/data/` (4 W/H inputs, hash-checked; `epithelial_rna_depth.csv`; `manifest.json`) |
| analysis + panels | `run_figure5.py` → `Figure_5_full_workflow.ipynb` (uses `figure5_paired_node_activity.py`, `figure5_ng7_trajectory.py`, `render_figure5_w_program_review.py`) | `intermediate_rerun/data/derived/`, `intermediate_rerun/outputs/panels/` |
| finalize + panel i + page | `finalize_figure5.py` → `render_p4_schematic.py` → `compose_figure5_with_panel_i.py` (needs pypdf) | `intermediate_rerun/outputs/Figure_5.{pdf,png,svg}` |
| S5 copy | `publish_s5.py` | `intermediate_rerun/Figure_S5_publish/` |
| public export | `deidentify_fig5.py` (new) | `data_rerun/`, `outputs_rerun/` (P1–P7) |

The workspace `intermediate_rerun/` holds the original patient IDs: the notebook and `finalize_figure5.py` check against them. Only `data_rerun/` and `outputs_rerun/` are de-identified.

Environment variables: `FIG5_PATIENT_MAP` (private crosswalk `display_id,patient_id`, kept outside this folder), `FIG5_PYPDF_PYTHON` (a Python with pypdf; the submission used env `rg_base`). Kernel: `bgnmf`. The submitted run took about 1 minute.

## Checks done when the clean folder was set up
- The 4 base inputs match the hashes in the fit's `bridge_manifest.json`, and the private manuscript copies.
- `epithelial_rna_depth.csv` rebuilt from the pipeline h5ad is byte-identical to the submitted file.
- `deidentify_fig5.py` on the inputs reproduces the GH `bridge_manifest.json` byte for byte and the GH `epithelial_H_cell_metadata.parquet` value for value.
- The GH derived tables differ from the private manuscript tables only by the P1–P7 relabel. Every GH output image is identical to the manuscript image.

## Notes
- `epithelial_rna_depth_provenance.json` describes its `sha256` as the source h5ad's hash. It is the hash of the CSV itself; the h5ad's hash is 8772378b….
- Real patient IDs remain inside code: `R5F_P2_ID = "CF/16980"` in the workflow notebook and the asserts in `finalize_figure5.py`. These were kept verbatim, like the patient order list in Figure 4's `extract_figure4_cd_final.py`.
- The submitted GH `data/` also holds files that no final script writes. They are not rebuilt:
  - `P3_rna_depth.csv` and `patient_heterogeneity/derived/*`, from earlier analysis versions;
  - `derived/Figure_5_CC_provenance_classification.csv`, `Figure_5_CF30117_main_node_violin_summary.csv` and `Figure_5_I_factor12_*.csv`, which `finalize_figure5.py` deletes.
- The clean `Figure_5_full_workflow.ipynb` has its outputs cleared, because they printed real patient IDs. The executed original stays in the private manuscript folder.

## Rerun result (2026-11-24, `01_extract.ipynb` with `RUN_EXTRACT = True`)
- Every analysis check in the notebook and in `finalize_figure5.py` passed (K=9, 180 nodes, 434/1,681 matched cells, 36,963 cells).
- Every PNG (whole page, compiled panels, all panel assets) is pixel-identical to the submitted output.
- PDFs differ only in their creation dates. SVGs differ only in their dates and in the element IDs that matplotlib generates at random on each save.
- Every rebuilt derived table is identical to the submitted one. The only exception is `Figure_5_run_manifest.json`, which records the crosswalk by file name. `manifest.json` and the provenance file differ in timestamps and paths.
- Not rebuilt: the leftover files listed above, plus `Figure_5_P3_MYC_*` (4 files). The final notebook no longer writes those four; they come from the earlier P3 version of the panels.
- Fix made during the rerun: the clean copy of `render_figure5_w_program_review.py` had been taken from an older version that writes to `figs/individual/...` and `data/Figure_5/derived`. It was replaced with the manuscript version, the one actually executed for the submission, which writes to `outputs/panels` and `data/derived`.
