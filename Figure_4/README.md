# Figure 4

`outputs/Figure_4_final.pdf` (`.png`) is Figure 4 (a–i): the in-house TNBC atlas and its epithelial scKNIFE programmes.
It is compiled by `extract_scripts/build_figure4_merged.py` (env `fig4_pymupdf`) from the approved artwork in
`data/approved_artwork/` and the panels in `outputs/panels_merged/`; `outputs/Figure_4_final_build.json` records the
crops, source checksums and letters.

| Panel | Content | Drawn by |
|---|---|---|
| a–d | sampling schematic, clinical annotations, SingleR major labels on the H-derived UMAP, Wu marker dot plot | this folder (atlas panels a–d) |
| e | TNBCtype subtype correlations | this folder (atlas panel k) |
| f | nine epithelial programmes | `epithelial_programmes/` (panel a) |
| g, h | P4 and P1, biopsy → surgery, matched epithelial cells: PG1, IFI27, CD74, APOL6 | `extract_scripts/draw_fig4_new_panels.py` |
| i | P4 node-level changes in matched cells (PG1: TAP1, CD74, IFI27, APOL6; PG8: COL6A1, COL6A2, NFKB2) with all-cell values | `extract_scripts/draw_fig4_p4_schematic.py` |

The remaining atlas and programme panels, the CNV score UMAP and the programme network appear in Supplementary Figure 4A and 4B,
and the external bulk validation of PG1 in Supplementary Figure 4C (`../Supplementary/Figure_S4/README.md`).

## Rebuild
1. `python extract_scripts/draw_fig4_new_panels.py` and `python extract_scripts/draw_fig4_p4_schematic.py` (env `scknife_may`):
   write `outputs/panels_merged/` (panels g, h, i and the Supplementary Figure 4 panels for cell types and PG1 vs IM). P4/P1 node activity is the global z of
   log1p(max(H·W, 0)) across 36,963 epithelial cells; stored values in `epithelial_programmes/data/derived/` are reproduced
   and every Δ matches `Figure_5_P1_P4_all_cell_sensitivity.csv`.
2. `python extract_scripts/build_figure4_merged.py` (env `fig4_pymupdf`): writes `outputs/Figure_4_final.pdf/.png`.

The atlas panels themselves: run `Figure_4_complete.ipynb`, which draws every panel live from the tables and shows the
compiled page in its last section. The single-figure page of these panels (`plot_figure4_one_page.py`) and its notebooks
are in `../source_pipelines/Figure_4/`. `data/singler/overlays.h5` supplies the saved CNV scores and status, the UMAP check and the
recorded subtype calls. The scripts do not rerun SingleR, CNV inference or subtype assignment.
