#!/usr/bin/env python3
"""Compile the Figure 3 page of the paper: the approved artwork for panels A-I (data/approved_artwork/Fig_03.pdf, with
the MEIA axis labels) and, below it, the CRC CMS3 vs CMS2 band J-L drawn by plotting.render_main_crc_cms()
(outputs/panels/Figure_3_J_L.pdf). Both are placed as vector PDFs at the same width.
Run in the fig4_pymupdf environment after Figure_3.ipynb. Writes outputs/Figure_3_final.pdf/.png and
outputs/Figure_3_final_build.json.
"""
import hashlib
import json
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
ART = HERE / "data" / "approved_artwork" / "Fig_03.pdf"
BAND = HERE / "outputs" / "panels" / "Figure_3_J_L.pdf"
OUT = HERE / "outputs"
GAP = 6.0


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    top, band = fitz.open(ART), fitz.open(BAND)
    tw = top[0].rect.width
    th = top[0].rect.height
    bw, bh = band[0].rect.width, band[0].rect.height
    scale = tw / bw
    page_h = th + GAP + bh * scale
    out = fitz.open()
    page = out.new_page(width=tw, height=page_h)
    page.show_pdf_page(fitz.Rect(0, 0, tw, th), top, 0)
    page.show_pdf_page(fitz.Rect(0, th + GAP, tw, page_h), band, 0)
    pdf = OUT / "Figure_3_final.pdf"
    out.save(pdf, garbage=3, deflate=True)
    fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / "Figure_3_final.png")
    (OUT / "Figure_3_final_build.json").write_text(json.dumps({
        "approved_artwork": {"path": str(ART.relative_to(HERE)), "sha256": sha(ART)},
        "band_j_l": {"path": str(BAND.relative_to(HERE)), "sha256": sha(BAND), "scale": round(scale, 4)},
        "page_pt": [round(tw, 2), round(page_h, 2)], "output_sha256": sha(pdf)}, indent=2) + "\n")
    print(pdf)


if __name__ == "__main__":
    main()
