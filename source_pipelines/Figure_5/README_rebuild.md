# Figure 6: rebuild notes (clean folder)

## Flow
| Step | Script (`extract_scripts/`) | Output |
|---|---|---|
| A/B/C package | `extract_figure_6_blank_corrected_data.py` (`FIG6_MUMMICHOG_RERUN_TAG=adduct_corrected_v1`; uses `figure_6_sulfur_review.py`, `derive_figure6c_pooled.py`) | `intermediate_rerun/adduct_corrected_v1_package/` → selected tables copied to `intermediate_rerun/data/` |
| two-angle + patient bridge | `build_two_angle.py`, `build_patient_bridge.py` (copied from the manuscript `analysis/`; missing from the GH package) | `two_angle_*`, `cohort_*`, `endothelial_pdgf_*`, `p3_caf_*`, manifests |
| D–K | `build_lcms_node_bridge.py` | `fig6_main_patient_*`, `lcms_node_pathway_*`, `fig6_gh_p3_recurrence.csv` |
| L–N, Q–S | `build_recurrence_task_pathway.py` | `recurrence_*`, `lipid_trajectory_*`, `p3_lipid_cell_scores.csv.gz`, `wu_eight_group_sensitivity_screen.csv` |
| T | `build_lipid_pathway_summary.py` | `lipid_pathway_*`, `lipid_change_12_*` |
| O–P | `build_carnitine_panels.py`; UMAP table copied from Figure S6 data | `carnitine_*` |
| orchestration | `rebuild_fig6_data.py` (new; replaces the staging part of `_not_final/publish_restored_flow.py`) | `intermediate_rerun/data/` (original patient IDs) |
| public export | `export_fig6_public.py` (new; uses `common/deidentify.py`) | `data_rerun/` (P1–P7, manifests re-hashed) |
| render | `02_plot.ipynb` → `main_A_G_plotting.py` | `outputs_rerun/` |

Environment variable `FIG6_PATIENT_MAP`: the private crosswalk, kept outside this folder. Kernel `bgnmf`. The rebuild takes about 4 minutes.
Dependencies on other figures: Figure 7 `data/known_new/PDGF_major_paired.csv` (the public copy, mapped back to the original IDs with the crosswalk), and Figure S6 `data/` (status tables, `carnitine_activity_umap.csv.gz`).

## Rerun result (2026-11-24)
- Against the private manuscript data (original IDs on both sides), 64 of 71 files are identical. The other 7 differ only in path strings (clean folder instead of `TNBC_Patient`), in hashes of re-gzipped files, or in tables taken from public S6 data that already carry P1–P7.
- Against the submitted GH `data/`, 65 files are identical after export. `.gz` files were compared by content.
- All 21 PNGs (page + panels A–T) rendered from `data_rerun/` are pixel-identical to the submitted outputs. The same holds when rendering from the submitted `data/`.

## Not rebuilt / known differences
- `robust_metabolite_pathway_context_counts.csv` and `tier3_two_node_*` (3 files) are in the GH package but not in the manuscript package. They were written by the earlier `migrate_blank_corrected_package.py`, not by the final flow, and the renderer does not read them.
- `sulfur_cohort_treatment_statistics.csv` and `sulfur_p3_task_statistics.csv` in GH `data/` are older 90- and 135-row versions; the current extractor writes 108 and 162 rows. The Figure 6 renderer does not read them; the S6 renderer reads its own copies (to check in the S6 step).
- `README.md` in `data/` is hand-written and not rebuilt.
- `sulfur_lcms_feature_values.csv` (real patient IDs) is produced in the private workspace but left out of `data_rerun/`, as in the GH package.
- The sulfur review tables use an earlier Figure 5 node dictionary (`intermediate/Figure_5_W_program_dictionary_nodes.csv`, from the May figure folder). It is not the submitted Figure 5 one. Those tables are not plotted in Figure 6.

## Path changes
- All builders read the clean base through `common/legacy_paths.py`. New entries: graph v2, the May `submission/data/Figure_6` staging seed, the robust activity UMAP, and the May Figure 5 dictionary; the last three map to `Figure_6/intermediate/`.
- Builders write only to `FIG6_WORK` (default `intermediate_rerun/`). Before, each builder wrote into both the GH and the May submission folders.
- Moved to `extract_scripts/_not_final/`: `publish_restored_flow.py` and `render_current.py`, which wrote outside their folder (May submission, manuscript PDF). Only their file lists are reused.
- Real patient IDs remain inside code as verbatim constants (the `PATIENTS` tuples in several builders), like Figures 4 and 5.
- `publish_companion.py` (Figure S6's builder, which writes S6 `data/`) was moved to `Supplementary/Figure_S5/extract_scripts/`.

## LC–MS pathway source (panels A, B; Figure S6 A, B)
- Panels A and B and the status tables use the MS1 Mummichog result of the `adduct_corrected_v1` run in `04_inhouse_TNBC/02_metabolomics/02_blank_corrected_final/data/reruns/adduct_corrected_v1/contrasts/<contrast>/`: `candidate_pathway_enrichment.csv`, `mummichog_ms1_work/scattermum.json`, and `ms1_candidate_pathway_direction_summary.csv` (written by `scripts/10c_ms1_pathway_direction.R`).
- Treatment: 27 candidates, 24 mapped to 20 Human-GEM targets, four pass Holm-adjusted Gamma P < 0.05; `two_angle_treatment_pathways.csv` holds these four and the next-ranked candidate (glycolysis/gluconeogenesis). Status: 33 candidates, none pass.
- `extract_figure_6_blank_corrected_data.py` and `build_two_angle.py` reproduce the tables in `data/` exactly; renders from `data/` and `data_rerun/` are pixel-identical to `outputs/`.
- The panel B layout gives the numbered pathway list and the size legend their own space (y headroom 1.75×, x headroom 1.32×).
