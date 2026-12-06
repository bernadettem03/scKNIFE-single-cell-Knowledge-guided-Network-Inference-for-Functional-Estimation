# Figure 5

`outputs/Figure_5_final.pdf` (`.png`) is Figure 5 (a–p): tissue metabolic changes resolved to cellular sources, and
scKNIFE cell–cell communication. It is compiled by `extract_scripts/build_figure5_merged.py` (env `fig4_pymupdf`) from
the approved artwork in `data/approved_artwork/` and the panels in `outputs/panels_merged/`;
`outputs/Figure_5_final_build.json` records the crops, source checksums and letters.

| Panel | Content | Drawn by |
|---|---|---|
| a | surgery-vs-biopsy LC–MS pathway enrichment | this folder (metabolism panel B) |
| b | surgery-vs-biopsy LC–MS pathway coverage UpSet | this folder (panel A) |
| c | Se-adenosyl-L-selenohomocysteine (tissue LC–MS + Myeloid scKNIFE) | this folder (panel D) |
| d–f | paired Endothelial dATP synthesis, Epithelial cytosolic fatty-acid activation, Myeloid peroxisomal carnitine shuttle | this folder (panels L–N) |
| g | paired Myeloid L-octanoylcarnitine | this folder (panel P) |
| h | 12 Human-GEM lipid pathways × 6 cell compartments | `extract_scripts/draw_fig5_slim_heatmap.py` (from `data/lipid_change_12_summary.csv`) |
| i | cell–cell communication workflow schematic | `cell_communication/` (panel a) |
| j, k | CellChat vs scKNIFE pathway and ligand–receptor overlaps | `cell_communication/` (panels b, c) |
| l | CellChat vs scKNIFE score concordance | `cell_communication/` (panel d) |
| m | pooled 8-compartment PDGF network | `cell_communication/` (panel e) |
| n, o | pooled 29 × 29 PDGF matrix and Endothelial → PVL zoom | `cell_communication/` (panels f, g) |
| p | top 10 pooled minor-cell PDGF connections | `extract_scripts/draw_fig5_p_pdgf_top10.py` (from `cell_communication/data/known_new/`) |

The remaining metabolism and communication panels appear in Supplementary Figure 5A and 5B
(`../Supplementary/Figure_S5/README.md`).

## Rebuild
1. `python extract_scripts/draw_fig5_slim_heatmap.py` and `python extract_scripts/draw_fig5_p_pdgf_top10.py`
   (env `scknife_may`): write `outputs/panels_merged/`.
2. `python extract_scripts/build_figure5_merged.py` (env `fig4_pymupdf`): writes `outputs/Figure_5_final.pdf/.png`.

`Figure_5_complete.ipynb` draws every metabolism panel live from `data/` and shows the compiled page in its last
section. Model fitting and inferential derivations are outside this public figure package.
