# Supplementary Figure 5

`outputs/Figure_S5A.pdf` and `outputs/Figure_S5B.pdf` (`.png`) are the two pages of Supplementary Figure 5. They are
compiled by `extract_scripts/build_s5_pages.py` (env `fig4_pymupdf`) from the approved artwork in
`../../Figure_5/data/approved_artwork/`; `outputs/Figure_S5_pages_build.json` records the crops, source checksums and
letters.

| Page | Panels | Drawn by |
|---|---|---|
| 5A · metabolism support (Figure 5 a–h) | a MEIA vs direct scKNIFE task concordance | `../../Figure_5/` (metabolism panel C) |
| | b, c metastatic-status LC–MS pathway coverage and enrichment | this folder (panels A, B) |
| | d–j paired Myeloid metabolites (adenine, guanine, deoxyinosine, L-cystathionine, 3-sulfinoalanine, (S)-2-aminobutanoate, methylglyoxal) | `../../Figure_5/` (panels E–K) |
| | k–m P3 biopsy → surgery → recurrence | `../../Figure_5/` (panels Q–S) |
| | n–p Myeloid L-carnitine, L-octanoylcarnitine and octanoyl-CoA UMAPs | this folder (panels C–E) |
| 5B · PDGF spatial maps and paired trajectories (Figure 5 i–p) | a–d PDGFB activity and expression, PDGFRB activity and expression on the atlas UMAP | `../../Figure_5/cell_communication/` (panels h–k) |
| | e–g paired Endothelial PDGFB, PVL PDGFRB, Endothelial → PVL PDGF score | `../../Figure_5/cell_communication/` (panels l–n) |

`Figure_S5_complete.ipynb` draws this folder's panels live and shows the two compiled pages in its last section.
Upstream analysis derivations are outside this public figure package.
