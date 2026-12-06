# Figure 3

This directory contains the portal-aligned Figure 3 plotting notebook and module, plot-ready inputs, and approved outputs. See `outputs/` for the compiled figure. The root notebook uses packaged inputs; model fitting and inferential derivations are outside this public figure package.

## Paper page
`outputs/Figure_3_final.pdf` (`.png`) is the Figure 3 page of the paper: the approved artwork for panels A–I
(`data/approved_artwork/Fig_03.pdf`) with the CRC CMS3 vs CMS2 band J–L (`outputs/panels/Figure_3_J_L.pdf`, drawn by
`plotting.render_main_crc_cms()`) placed below it. Rebuild with `python extract_scripts/build_figure3_page.py`
(env `fig4_pymupdf`) after `Figure_3.ipynb`; `outputs/Figure_3_final_build.json` records the inputs.
