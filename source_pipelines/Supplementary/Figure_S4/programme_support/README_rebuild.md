# Supplementary Figure S5: rebuild notes (clean folder)

S5 has no extraction or rendering of its own. Its page and panels A–F are drawn by the Figure 5 analysis notebook and copied by `Figure_4/epithelial_programmes/extract_scripts/publish_s5.py`. In the clean folder that copy goes to `Figure_4/epithelial_programmes/intermediate_rerun/Figure_S5_publish/` (it used to write to `../Supplementary/Figure_S4/programme_support`).

## Rerun result (2026-11-24, from the Figure 5 rerun)
- `Figure_S5.png`, `Figure_S5_preview.png` and panels A–F are pixel-identical to the submitted S5 outputs, and all 22 files pass the S5 manifest checksums.
- `outputs/panels/Figure_5_supplementary_G.*` is a leftover: it is not in `approved_render_manifest.json`, and `finalize_figure5.py` deletes supplementary G–I.
- The GH `data/` folder (an older K=8 fit) was left out of the clean folder on purpose. `plotting.py` still describes "analysis/" from the old package layout.
