# Supplementary Figure S6: rebuild notes (clean folder)

## Flow
1. The `status_four_set_membership`, `status_pathway_scatter` and `status_pathway_enrichment` tables come from the Figure 6 A/B/C package (`Figure_5/intermediate_rerun/adduct_corrected_v1_package/`, written by `extract_figure_6_blank_corrected_data.py`). Run `Figure_5/01_extract.ipynb` first.
2. `extract_scripts/publish_companion.py` `stage()` (moved here from `Figure_5/extract_scripts/`) adds `status_lcms_scknife_coverage.csv` and `carnitine_activity_umap.csv.gz` (Figure 4 UMAP + Wu major calls + carnitine-node scores).
3. `extract_scripts/rebuild_s6_data.py` (new) runs 1–2 in `intermediate_rerun/` and exports `data_rerun/` (P1–P7, manifest re-hashed).
4. Page: `02_plot.ipynb` → `three_panel.py`.

Figure 6 reads the status tables and the carnitine UMAP from S6 `data/`, so S6 sits between the Figure 6 extractor and the Figure 6 rebuild.

## Rerun result (2026-11-24; ~10 s)
- 4 of the 5 inputs read by the renderer are identical; `status_pathway_scatter.csv` differs only in its `coordinate_source` path column. `manifest.json` differs only in the hash of the re-compressed `.gz`.
- The page and panels A–E are pixel-identical to the submitted outputs, both from `data/` and from `data_rerun/`.

## Notes
- `publish_companion.py` `main()` also rewrote and executed the public `Figure_S6.ipynb`. In the clean copy it only runs `stage()`.
- The other files in `data/` (sulfur_*, tier3_*, review_*, gpr_gpa_*, robust_metabolite_filtering_funnel) are not read by `three_panel.py`. They are leftovers: `stage()` itself deletes CSVs other than the five it keeps, but the GH copy still had them. They include the older 90- and 135-row sulfur tables flagged in Figure 6.
- `figs/` holds older Figure 6 blank-corrected exports, also leftovers.
