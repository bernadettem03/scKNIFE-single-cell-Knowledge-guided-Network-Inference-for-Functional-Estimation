# Supplementary Figure 5

`outputs/Figure_S5A.pdf`, `outputs/Figure_S5B.pdf` and `outputs/Figure_S5C.pdf` (`.png`) are the three pages of
Supplementary Figure 5. Pages 5A and 5B are compiled by `extract_scripts/build_s5_pages.py` (env `fig4_pymupdf`) from
the approved artwork in `../../Figure_5/data/approved_artwork/`; `outputs/Figure_S5_pages_build.json` records the crops,
source checksums and letters. Page 5C is built by `extract_scripts/build_s5c.py` (env `scknife_may`) from the derived
GSE123845 tables in `data/gse123845/`.

| Page | Panels | Drawn by |
|---|---|---|
| 5A · metabolism support (Figure 5 a–h) | a MEIA vs direct scKNIFE task concordance | `../../Figure_5/` (metabolism panel C) |
| | b, c metastatic-status LC–MS pathway coverage and enrichment | this folder (panels A, B) |
| | d–j paired Myeloid metabolites (adenine, guanine, deoxyinosine, L-cystathionine, 3-sulfinoalanine, (S)-2-aminobutanoate, methylglyoxal) | `../../Figure_5/` (panels E–K) |
| | k–m P3 biopsy → surgery → recurrence | `../../Figure_5/` (panels Q–S) |
| | n–p Myeloid L-carnitine, L-octanoylcarnitine and octanoyl-CoA UMAPs | this folder (panels C–E) |
| 5B · PDGF spatial maps and paired trajectories (Figure 5 i–p) | a–d PDGFB activity and expression, PDGFRB activity and expression on the atlas UMAP | `../../Figure_5/cell_communication/` (panels h–k) |
| | e–g paired Endothelial PDGFB, PVL PDGFRB, Endothelial → PVL PDGF score | `../../Figure_5/cell_communication/` (panels l–n) |
| 5C · external paired NAC validation (GSE123845; Figures 4–5) | a All-NAC grouped T1 vs T2 metabolic signatures (FA activation, ether lipid, dATP; n=68); b TNBC grouped T1 vs T2 PG1 & markers (PG1, CD74, IFI27, APOL6, TAP1; n=23); c TNBC ΔdATP by pCR vs residual (n=23); d matched 3-timepoint TNBC PG1 trajectory (n=8) | `extract_scripts/build_s5c.py` (`data/gse123845/`) |

`Figure_S5_complete.ipynb` draws this folder's panels live and shows the compiled pages in its last section.
Upstream analysis derivations are outside this public figure package.
