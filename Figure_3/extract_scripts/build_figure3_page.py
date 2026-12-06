#!/usr/bin/env python3
"""Compile the Figure 3 page of the paper: panels A-H from the approved artwork (data/approved_artwork/Fig_03.pdf, with
the MEIA axis labels) and, below them, the CRC CMS3 vs CMS2 band I-K drawn by plotting.render_main_crc_cms()
(outputs/panels/Figure_3_I_K.pdf). The artwork is placed as three vector crops: rows A-G (top), panel H (centred on
the page) and the footnote line; content outside each crop is redacted from that copy, so each crop carries only its own
text and artwork. The band is placed at the same width.
Run in the fig4_pymupdf environment after Figure_3.ipynb. Writes outputs/Figure_3_final.pdf/.png and
outputs/Figure_3_final_build.json.
"""
import hashlib
import json
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
ART = HERE / "data" / "approved_artwork" / "Fig_03.pdf"
BAND = HERE / "outputs" / "panels" / "Figure_3_I_K.pdf"
OUT = HERE / "outputs"
GAP = 6.0
TOP_Y1 = 358.0                    # rows A-G end above this line
H_CLIP = (60.0, 358.0, 280.0, 520.0)  # panel H (x 75-225 in the artwork)
H_CENTRE_X = 151.0                # horizontal centre of panel H content
FOOT_Y0 = 534.0                   # footnote line (y 542-547)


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
    art, band = fitz.open(stream=src, filetype="pdf"), fitz.open(BAND)
    tw, th = art[0].rect.width, art[0].rect.height
    bw, bh = band[0].rect.width, band[0].rect.height
    scale = tw / bw
    foot_h = th - FOOT_Y0
    h_x0, h_y0, h_x1, h_y1 = H_CLIP
    shift = tw / 2 - H_CENTRE_X
    art_h = h_y1 + foot_h
    page_h = art_h + GAP + bh * scale
    out = fitz.open()
    page = out.new_page(width=tw, height=page_h)
    for target, clip in ((fitz.Rect(0, 0, tw, TOP_Y1), fitz.Rect(0, 0, tw, TOP_Y1)),
                         (fitz.Rect(h_x0 + shift, h_y0, h_x1 + shift, h_y1), fitz.Rect(*H_CLIP)),
                         (fitz.Rect(0, h_y1, tw, art_h), fitz.Rect(0, FOOT_Y0, tw, th))):
        page.show_pdf_page(target, only(src, clip), 0, clip=clip)
    page.show_pdf_page(fitz.Rect(0, art_h + GAP, tw, page_h), band, 0)
    pdf = OUT / "Figure_3_final.pdf"
    out.save(pdf, garbage=3, deflate=True)
    fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / "Figure_3_final.png")
    (OUT / "Figure_3_final_build.json").write_text(json.dumps({
        "approved_artwork": {"path": str(ART.relative_to(HERE)), "sha256": sha(ART),
                             "crops_pt": {"rows_a_g": [0, 0, round(tw, 2), TOP_Y1], "panel_h": list(H_CLIP),
                                          "panel_h_shift_x": round(shift, 2), "footnote": [0, FOOT_Y0, round(tw, 2), round(th, 2)]}},
        "band_i_k": {"path": str(BAND.relative_to(HERE)), "sha256": sha(BAND), "scale": round(scale, 4)},
        "page_pt": [round(tw, 2), round(page_h, 2)], "output_sha256": sha(pdf)}, indent=2) + "\n")
    print(pdf)


if __name__ == "__main__":
    main()
