#!/usr/bin/env python3
"""Review build of the merged Figure 4 (Figures 4 + 5), A4.

Vector crops of the approved artwork (submitted_manuscript/scKNIFE_NAR_for_prism.zip) with content outside each crop
and the old panel letters redacted, plus the new panels from draw_fig4_new_panels.py:
  a-d  sampling schematic, clinical annotations, SingleR major UMAP, Wu marker dot plot   Fig_04 a-d (one block)
  e    CNV score on the UMAP                    Fig_04 f
  f    TNBCtype subtype correlations             Fig_04 k
  g    nine epithelial programmes                Fig_05 a
  h    programme -> component -> cell type -> patient network   Fig_05 b
  i    P4 biopsy -> surgery, matched cells: PG1, IFI27, CD74, APOL6   new (panels/fig4_i_p4.pdf)
  j    P1, same readouts                         new (panels/fig4_j_p1.pdf)
  k    P4 matched-cell programme-shift schematic Fig_05 i
Run in the fig4_pymupdf environment. Writes outputs/Figure_4_merged.pdf/.png and outputs/Figure_4_merged_build.json.
"""
import hashlib
import json
import re
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[1]
ART = HERE / "data" / "approved_artwork"   # approved artwork the crops are taken from
SRC = {"fig4": "Fig_04.pdf", "fig5": "Fig_05.pdf",
       "s5": "Figure_S5.pdf"}
PANELS, OUT = HERE / "outputs" / "panels_merged", HERE / "outputs"
FONT_BOLD = "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"
W, H = 595.276, 841.89
LETTER_PT = 10

# (key, source, clip on source page, target top-left x, y, scale, text lines to redact inside the clip (regex))
CROPS = [
    ("a-d", "fig4", (0, 8, 595, 372), (58, 6), 0.80, []),
    ("e", "fig4", (322, 372, 485, 546), (4, 304), 0.82, [r"^f$", r"^k$"]),
    ("f", "fig4", (322, 532, 595, 815), (140, 300), 0.52, [r"^k$"]),
    ("h", "fig5", (343, 8, 595, 136), (292, 306), 1.18, [r"^b$"]),
    ("g", "fig5", (0, 8, 352, 575), (4, 458), 0.66, [r"^a$", r"^b$", r"^c$", r"^f$"]),
    ("k", "fig5", (352, 346, 595, 575), (304, 690), 0.64, [r"^i$"]),
]
NEW = [  # (letter, file, target x, y, scale)
    ("i", "fig4_i_p4.pdf", (244, 458), 1.03),
    ("j", "fig4_j_p1.pdf", (244, 576), 1.03),
]
LETTERS = {"e": (4, 304), "f": (140, 304), "h": (292, 304), "g": (4, 460), "i": (240, 458), "j": (240, 576), "k": (296, 690)}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def cropped(src_bytes, clip, patterns):
    doc = fitz.open(stream=src_bytes, filetype="pdf")
    pg = doc[0]
    hits = []
    for b in pg.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            text = "".join(s["text"] for s in line["spans"]).strip()
            if fitz.Rect(line["bbox"]).intersects(clip) and any(re.search(p, text) for p in patterns):
                pg.add_redact_annot(fitz.Rect(line["bbox"]), fill=False)
                hits.append(text)
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE)
    big = 1e4
    for r in (fitz.Rect(-big, -big, big, clip.y0), fitz.Rect(-big, clip.y1, big, big),
              fitz.Rect(-big, clip.y0, clip.x0, clip.y1), fitz.Rect(clip.x1, clip.y0, big, clip.y1)):
        pg.add_redact_annot(r, fill=False)
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_PIXELS, graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED)
    return doc, hits


def main():
    OUT.mkdir(exist_ok=True)
    sources = {k: (ART / v).read_bytes() for k, v in SRC.items()}
    out = fitz.open()
    page = out.new_page(width=W, height=H)
    record = {"sources": {k: {"path": str((ART / v).relative_to(CLEAN)), "sha256": sha(sources[k])} for k, v in SRC.items()},
              "crops": {}, "new_panels": {}, "letters": LETTERS}
    for letter, key, clip, (x, y), scale, patterns in CROPS:
        clip = fitz.Rect(clip)
        doc, hits = cropped(sources[key], clip, patterns)
        target = fitz.Rect(x, y, x + clip.width * scale, y + clip.height * scale)
        page.show_pdf_page(target, doc, 0, clip=clip)
        record["crops"][letter] = {"source": key, "clip": list(clip), "target": [round(v, 2) for v in target], "redacted_text": hits}
    for letter, name, (x, y), scale in NEW:
        doc = fitz.open(PANELS / name)
        r = doc[0].rect
        target = fitz.Rect(x, y, x + r.width * scale, y + r.height * scale)
        page.show_pdf_page(target, doc, 0)
        record["new_panels"][letter] = {"file": name, "sha256": sha((PANELS / name).read_bytes()), "target": [round(v, 2) for v in target]}
    page.insert_font(fontname="carlitob", fontfile=FONT_BOLD)
    for letter, (x, y) in LETTERS.items():
        page.insert_text((x, y + 8), letter, fontname="carlitob", fontsize=LETTER_PT, color=(0, 0, 0))
    pdf = OUT / "Figure_4_final.pdf"
    out.save(pdf, garbage=3, deflate=True)
    fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / "Figure_4_final.png")
    record["output_sha256"] = sha(pdf.read_bytes())
    (OUT / "Figure_4_final_build.json").write_text(json.dumps(record, indent=2) + "\n")
    print(pdf)


if __name__ == "__main__":
    main()
