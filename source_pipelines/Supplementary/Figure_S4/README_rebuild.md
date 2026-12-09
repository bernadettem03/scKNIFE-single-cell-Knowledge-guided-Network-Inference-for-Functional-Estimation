# Supplementary Figure S4: rebuild notes (clean folder)

## Flow
| Step | Script | Output |
|---|---|---|
| bundle | `extract_scripts/extract_fig4_supplementary_data.py` (3 inferCNV h5ads from `01_conventional_analysis/data/`) | `intermediate_rerun/fig4_supplementary_data/fig4_supplementary_plot_data.h5` (original IDs) |
| public bundle | `extract_scripts/export_s4_public.py` (new; P1–P7 relabel of `atlas/patient_site`; this step had no saved script) | `data_rerun/fig4_supplementary_plot_data.h5` |
| panels a–f + compiled | `plotting.py` | `outputs_rerun/panels/`, `Figure_S4.*` |
| page-1 source | `render_page1.py` | `outputs_rerun/Figure_S4_af_source.pdf` (submitted copy: `data/Figure_S4_af_source.pdf`) |
| panel g | `plot_minor_dot_s4g.py` (`Figure_4/data/figure4_kl_data.npz`) | `outputs_rerun/panels/S4_g_*` |
| pages | `assemble_s4.py` (pdfunite, pdftoppm) | `outputs_rerun/Figure_S4{,_page_1,_page_2,_preview}.*` |

## Rerun result (2026-11-24; bundle ~2 min)
- The rebuilt private bundle is identical to the submitted private bundle (16 of 16 datasets). After the relabel it is identical to the submitted public `data/` bundle (16 of 16).
- All 11 PNGs (both pages, the preview, the compiled page and panels a–g) are pixel-identical to the submitted outputs, and the page-1 source PDF renders identically.

## Changes and notes
- The extractor reads the clean conventional analysis through `common/legacy_paths.py` and writes to `intermediate_rerun/`. The four render scripts accept `FIG_DATA_DIR` / `FIG_OUTPUT_DIR`; on reruns `render_page1.py` writes the page-1 source to the output folder, not into `data/`.
- **Moved out of the shareable area:** `extract_scripts/fig4_supplementary_plot_data.h5` was the private bundle, with real patient IDs in `atlas/patient_site`. It now sits at `intermediate_rerun/fig4_supplementary_plot_data.submitted_private.h5`.
- `data/patient_id_mapping.csv` in the public package is an identity table (P1→P1 …).
- The extractor keeps the real patient order as a verbatim constant (`PATIENT_ORDER`).
