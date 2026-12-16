# scKNIFE figures and supplemental tables

The paper has five main figures and five supplementary figures. Each figure folder holds a `<Figure>_complete.ipynb`
that reads the extracted tables in `data/`, runs the small analyses and checks, and draws every panel. Figures 4 and 5
and Supplementary Figures 4 and 5 combine panels from two source pipelines; their paper pages are compiled by the
builders in `extract_scripts/` and shown in the last section of the complete notebook.

| Paper page | Folder | Complete notebook(s) | Compiled page |
| --- | --- | --- | --- |
| Figure 1 | `Figure_1/` | `Figure_1_complete.ipynb` | `outputs/Figure_1_final.pdf` |
| Figure 2 | `Figure_2/` | `Figure_2_complete.ipynb` | `outputs/Figure_2.pdf` |
| Figure 3 | `Figure_3/` | `Figure_3_complete.ipynb` | `outputs/Figure_3.pdf` |
| Figure 4 | `Figure_4/` (+ `epithelial_programmes/`) | `Figure_4_complete.ipynb`, `epithelial_programmes/Figure_4_programmes_complete.ipynb` | `outputs/Figure_4_final.pdf` |
| Figure 5 | `Figure_5/` (+ `cell_communication/`) | `Figure_5_complete.ipynb`, `cell_communication/Figure_5_communication_complete.ipynb` | `outputs/Figure_5_final.pdf` |
| Supplementary Figure 1 | `Supplementary/Figure_S1/` | `Figure_S1_complete.ipynb` | `outputs/Figure_S1.pdf` |
| Supplementary Figure 2 | `Supplementary/Figure_S2/` | `Figure_S2_complete.ipynb` | `outputs/Figure_S2.pdf` |
| Supplementary Figure 3 (A–C) | `Supplementary/Figure_S3/` | `Figure_S3_complete.ipynb` | `outputs/Figure_3_S3_{A,B,C}_final.pdf` |
| Supplementary Figure 4 (A–C) | `Supplementary/Figure_S4/` (+ `programme_support/`) | `Figure_S4_complete.ipynb`, `programme_support/Figure_S4_programmes_complete.ipynb` | `outputs/Figure_S4A.pdf`, `Figure_S4B.pdf`, `Figure_S4C.pdf` |
| Supplementary Figure 5 (A–C) | `Supplementary/Figure_S5/` | `Figure_S5_complete.ipynb` | `outputs/Figure_S5A.pdf`, `Figure_S5B.pdf`, `Figure_S5C.pdf` |
| Supplemental Tables | `Tables/` | `Tables_complete.ipynb` | — |

Data shared between folders: S2 reads `Figure_2/data`; S3 reads `Figure_3/data`; S4 reads `Figure_4/data`;
`Supplementary/Figure_S4/programme_support` reads `Figure_4/epithelial_programmes/data`.

**How to run:** use the `bgnmf` kernel and open each notebook from its own folder. The page builders run in the
`fig4_pymupdf` environment; the new-panel scripts in `scknife_may`.

**Tables:** Supplemental Tables in `Tables/`. See `Tables/README.md`.

**Pre-merge source pipelines:** `source_pipelines/` archives the pre-merge single-figure notebooks (`02_plot.ipynb`,
legacy `Figure_4/5/S4/S5*.ipynb`), rebuild notes (`README_rebuild.md`), and legacy pre-merge outputs (`outputs/`,
`outputs_rerun/`) for Figures 4, 5, S4, and S5 so the active figure folders keep only the final merged paper pages.

**Patients:** only the pseudonyms P1–P7 appear.
