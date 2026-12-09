#!/usr/bin/env python3
"""Compile the Figure 1 page of the paper (A4 portrait).

Panel a: vector crop (y 0-321 pt) of the approved artwork data/approved_artwork/Fig_01.pdf; content outside the crop is
redacted from that copy, so the page carries only panel a from it. Panels b-d: the version 1 (benchmark) knowledge-graph
band outputs/panels/Figure_1_b_d.pdf (draw_fig1_bcd_v1.py), placed at y 334-509 pt with the letters b, c, d.
Run in the fig4_pymupdf environment. Writes outputs/Figure_1_final.pdf/.png and outputs/Figure_1_final_build.json.
"""
import hashlib
import json
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
ART = HERE / "data" / "approved_artwork" / "Fig_01.pdf"
BAND = HERE / "outputs" / "panels" / "Figure_1_b_d.pdf"
OUT = HERE / "outputs"
A_CLIP_Y1 = 321.0
BAND_Y0 = 334.0
LETTERS = {"b": (18.4, 352.0), "c": (222.5, 352.0), "d": (336.8, 352.0)}   # baseline positions of the approved letters
FONT_BOLD = "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"
INK = (0x1a / 255, 0x21 / 255, 0x2c / 255)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def only(src_bytes, clip):
    """Copy of the artwork with everything outside clip redacted (text, line art and image pixels)."""
    doc = fitz.open(stream=src_bytes, filetype="pdf")
    pg, big = doc[0], 1e4
    for r in (fitz.Rect(-big, -big, big, clip.y0), fitz.Rect(-big, clip.y1, big, big),
              fitz.Rect(-big, clip.y0, clip.x0, clip.y1), fitz.Rect(clip.x1, clip.y0, big, clip.y1)):
        pg.add_redact_annot(r, fill=False)
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_PIXELS, graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED)
    return doc


def main():
    src = ART.read_bytes()
    art = fitz.open(stream=src, filetype="pdf")
    w, h = art[0].rect.width, art[0].rect.height
    band = fitz.open(BAND)
    bw, bh = band[0].rect.width, band[0].rect.height
    out = fitz.open()
    page = out.new_page(width=w, height=h)
    clip = fitz.Rect(0, 0, w, A_CLIP_Y1)
    page.show_pdf_page(clip, only(src, clip), 0, clip=clip)
    target = fitz.Rect(0, BAND_Y0, bw * w / bw, BAND_Y0 + bh * w / bw)
    page.show_pdf_page(target, band, 0)
    page.insert_font(fontname="LSB", fontfile=FONT_BOLD)
    for letter, (x, y) in LETTERS.items():
        page.insert_text((x, y), letter, fontname="LSB", fontsize=9.93, color=INK)
    pdf = OUT / "Figure_1_final.pdf"
    out.save(pdf, garbage=3, deflate=True)
    fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / "Figure_1_final.png")
    (OUT / "Figure_1_final_build.json").write_text(json.dumps({
        "approved_artwork": {"path": str(ART.relative_to(HERE)), "sha256": sha(ART), "panel_a_crop_pt": [0, 0, round(w, 2), A_CLIP_Y1]},
        "band_b_d": {"path": str(BAND.relative_to(HERE)), "sha256": sha(BAND), "placed_pt": [round(v, 2) for v in target]},
        "page_pt": [round(w, 2), round(h, 2)], "output_sha256": sha(pdf)}, indent=2) + "\n")
    print(pdf)


if __name__ == "__main__":
    main()
