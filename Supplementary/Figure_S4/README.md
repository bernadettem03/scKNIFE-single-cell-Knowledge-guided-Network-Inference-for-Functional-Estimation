# Supplementary Figure 4

`outputs/Figure_S4A.pdf`, `outputs/Figure_S4B.pdf` and `outputs/Figure_S4C.pdf` (`.png`) are the three pages of
Supplementary Figure 4. Pages 4A and 4B are compiled by `extract_scripts/build_s4_pages.py` (env `fig4_pymupdf`) from the
approved artwork in `../../Figure_4/data/approved_artwork/` and the panels in `../../Figure_4/outputs/panels_merged/`;
`outputs/Figure_S4_pages_build.json` records the crops, source checksums and letters. Page 4C is built by
`extract_scripts/build_s4c.py` (env `scknife_may`) from the derived GSE123845 tables in `data/gse123845/`.

| Page | Panels | Drawn by |
|---|---|---|
| 4A · atlas annotation, minor identities and copy-number support (Figure 4 a–d) | a, b specimen and overall composition | this folder (panels a, b) |
| | c standard vs scKNIFE cell types | `../../Figure_4/extract_scripts/draw_fig4_new_panels.py` |
| | d SingleR minor-label UMAP | `../../Figure_4/` (atlas panel e) |
| | e 29-identity minor-label dot plot | this folder (panel g) |
| | f–h EPCAM, DCN, C1QA | `../../Figure_4/` (atlas panels h–j) |
| | i CNV score on the UMAP | `../../Figure_4/` (atlas panel f) |
| | j, k CNV clusters, CNV status | this folder (panels e, f) |
| | l CNV score distribution | `../../Figure_4/` (atlas panel g) |
| 4B · subtype, programme structure and within-patient changes (Figure 4 e–i) | a PG1 vs TNBCtype IM | `../../Figure_4/extract_scripts/draw_fig4_new_panels.py` |
| | b patient coverage; c, d programme × state (cell-weighted, equal-patient); e patient H factors; f, g PG7 polyamine tasks | `programme_support/` (panels A, B, C, F, D, E) |
| | h programme activity across 36,963 epithelial cells | `../../Figure_4/epithelial_programmes/` (panel j) |
| | i–k P4 TAP1, NFKB2, COL6A1 | `../../Figure_4/epithelial_programmes/` (panels c–e) |
| | l, m all-cell vs matched estimators (P4, P1) | `programme_support/` (panels J, K) |
| | n programme → component → cell type → patient network | `../../Figure_4/epithelial_programmes/` (panel b) |
| 4C · external paired NAC validation of PG1 (GSE123845; Figure 4) | a TNBC grouped T1 vs T2 PG1 & markers (PG1, CD74, IFI27, APOL6, TAP1; n=23); b matched 3-timepoint TNBC PG1 trajectory (n=8) | `extract_scripts/build_s4c.py` (`data/gse123845/`) |

`Figure_S4_complete.ipynb` draws the atlas-support panels live and shows the compiled pages 4A and 4B in its last section;
`programme_support/Figure_S4_programmes_complete.ipynb` draws the programme-support panels. Upstream analysis
derivations are outside this public figure package.
