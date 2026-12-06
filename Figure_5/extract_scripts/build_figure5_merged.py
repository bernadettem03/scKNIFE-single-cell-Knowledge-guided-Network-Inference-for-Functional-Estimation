#!/usr/bin/env python3
"""Review build of the merged Figure 5 (Figures 6 + 7), A4 portrait.

Vector crops of the approved artwork in submitted_manuscript/scKNIFE_NAR_for_prism.zip (Fig_06.pdf, Fig_07.pdf)
plus the slim 12x6 lipid heatmap from draw_fig5_slim_heatmap.py:
  Row 1: a  Surgery-vs-biopsy LC-MS pathway enrichment         Fig_06 b
         b  Surgery-vs-biopsy LC-MS pathway coverage UpSet     Fig_06 a
         c  Se-adenosyl-L-selenohomocysteine (LC-MS + Myeloid) Fig_06 d
  Row 2: d  Paired Endothelial dATP synthesis                  Fig_06 l
         e  Paired Epithelial cytosolic FA activation          Fig_06 m
         f  Paired Myeloid peroxisomal carnitine shuttle       Fig_06 n
         g  Paired Myeloid L-octanoylcarnitine                 Fig_06 p
         h  12 Human-GEM lipid pathways x 6 compartments       panels/fig5_h_lipid_heatmap.pdf (slim)
  Row 3: i  Cell-cell communication workflow schematic         Fig_07 a
         j  Filtered pathway overlap (CellChat vs scKNIFE)     Fig_07 b
         k  Ligand-receptor key overlap                        Fig_07 c
         l  CellChat vs scKNIFE score concordance              Fig_07 d
  Row 4: m  Pooled 8-compartment PDGF network                  Fig_07 e
         n, o  Pooled 29x29 PDGF matrix + Endothelial->PVL     Fig_07 f, g
         p  Top 10 pooled minor-cell PDGF connections          panels/fig5_p_pdgf_top10.pdf (horizontal)
Run in the fig4_pymupdf environment. Writes outputs/Figure_5_merged.pdf/.png and outputs/Figure_5_merged_build.json.
"""
import hashlib
import json
import re
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[1]
ART = HERE / "data" / "approved_artwork"   # approved artwork the crops are taken from
SRC = {
    "fig6": "Fig_06.pdf",
    "fig7": "Fig_07.pdf",
}
PANELS = HERE / "outputs" / "panels_merged"
OUT = HERE / "outputs"
FONT_BOLD = "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"
W, H = 595.276, 841.89
LETTER_PT = 10

# (source, clip, (x, y) target top-left, scale, relabel, letter_y_override, extra_redact_rects)
CROPS = [
    # Row 1: a (6b), b (6a), c (6d) — letters aligned at y=18
    ("fig6", (202, 10, 405, 148), (10, 8), 0.93, [(r"^b$", "a", 8.5)], 18.0, []),
    ("fig6", (8, 10, 200, 152), (206, 6), 0.97, [(r"^a$", "b", 8.5)], 18.0, []),
    ("fig6", (10, 152, 156, 250), (398, 10), 1.28, [(r"^d$", "c", 8.5)], 18.0, []),
    # Row 2: d (6l), e (6m), f (6n), g (6p), + P1-P7 legend, + h (slim heatmap) — letters aligned at y=166
    ("fig6", (235, 270, 342, 378), (4, 166), 0.74, [(r"^l$", "d", 8.5)], 166.0, []),
    ("fig6", (352, 270, 456, 378), (82, 166), 0.74, [(r"^m$", "e", 8.5)], 166.0, []),
    ("fig6", (460, 270, 566, 378), (158, 166), 0.74, [(r"^n$", "f", 8.5)], 166.0, []),
    ("fig6", (134, 396, 232, 534), (236, 166), 0.66, [(r"^p$", "g", 8.5)], 166.0, []),
    ("fig6", (160, 380, 425, 394), (44, 266), 0.80, [], None, []),
    ("new:fig5_h_lipid_heatmap.pdf", None, (306, 158), 1.00, "h", 166.0, []),
    # Row 3: i (7a), j (7b) above k (7c), l (7d) beside j/k — i, j, l aligned at y=332
    ("fig7", (15, 14, 248, 165), (14, 326), 1.00, [(r"^a$", "i", 8.5)], 332.0, []),
    ("fig7", (262, 14, 368, 92), (262, 326), 1.00, [(r"^b$", "j", 8.5)], 332.0, []),
    ("fig7", (262, 92, 368, 170), (262, 404), 1.00, [(r"^c$", "k", 8.5)], None, []),
    ("fig7", (376, 14, 575, 158), (382, 326), 1.00, [(r"^d$", "l", 8.5)], 332.0, []),
    # Row 4: m (7e), n-o (7f, 7g), p (horizontal top-10 minor PDGF) — letters aligned at y=516
    ("fig7", (10, 180, 152, 340), (6, 524), 0.84, [(r"^e$", "m", 8.5)], 516.0, []),
    ("fig7", (154, 180, 468, 400), (126, 512), 0.88, [(r"^f$", "n", 8.5), (r"^g$", "o", 8.5)], 516.0, []),
    ("new:fig5_p_pdgf_top10.pdf", None, (406, 508), 1.00, "p", 516.0, []),
]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def cropped(src_bytes, clip, relabel, extra_rects):
    doc = fitz.open(stream=src_bytes, filetype="pdf")
    pg = doc[0]
    found = []
    for b in pg.get_text("rawdict")["blocks"]:
        for line in b.get("lines", []):
            chars = [c for s in line["spans"] for c in s["chars"]]
            text = "".join(c["c"] for c in chars).strip()
            if not text or not fitz.Rect(line["bbox"]).intersects(clip):
                continue
            size = line["spans"][0]["size"]
            for pattern, new, min_sz in relabel:
                if size >= min_sz and re.search(pattern, text):
                    glyph = next(c for c in chars if c["c"].strip())
                    box = fitz.Rect(glyph["bbox"])
                    inset = box.height * 0.3
                    pg.add_redact_annot(fitz.Rect(box.x0, box.y0 + inset, box.x1, box.y1 - inset), fill=False)
                    found.append({"old": text[:40], "new": new, "bbox": list(box), "origin": list(glyph["origin"]), "size": size})
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE)
    big = 1e4
    for r in (fitz.Rect(-big, -big, big, clip.y0), fitz.Rect(-big, clip.y1, big, big),
              fitz.Rect(-big, clip.y0, clip.x0, clip.y1), fitz.Rect(clip.x1, clip.y0, big, clip.y1)):
        pg.add_redact_annot(r, fill=False)
    for er in extra_rects:
        pg.add_redact_annot(fitz.Rect(er), fill=(1, 1, 1))
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_PIXELS, graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_TOUCHED)
    return doc, found


def main():
    OUT.mkdir(exist_ok=True)
    sources = {k: (ART / v).read_bytes() for k, v in SRC.items()}
    out = fitz.open()
    page = out.new_page(width=W, height=H)
    page.insert_font(fontname="carlitob", fontfile=FONT_BOLD)
    rec = []
    for key, clip, (x, y), scale, relabel, y_letter, extra_rects in CROPS:
        if key.startswith("new:"):
            path = PANELS / key[4:]
            doc = fitz.open(path)
            r = doc[0].rect
            target = fitz.Rect(x, y, x + r.width * scale, y + r.height * scale)
            page.show_pdf_page(target, doc, 0)
            py = y_letter if y_letter is not None else y + 8
            page.insert_text((x + 2, py), relabel, fontname="carlitob", fontsize=LETTER_PT)
            rec.append({"source": key, "sha256": sha(path.read_bytes()), "target": [round(v, 2) for v in target], "letter": relabel})
            continue
        clip = fitz.Rect(clip)
        doc, found = cropped(sources[key], clip, relabel, extra_rects)
        target = fitz.Rect(x, y, x + clip.width * scale, y + clip.height * scale)
        page.show_pdf_page(target, doc, 0, clip=clip)
        expected = sorted(new for _, new, _ in relabel)
        if sorted(f["new"] for f in found) != expected:
            raise RuntimeError(f"{key} {list(clip)}: expected {expected}, found {[f['old'] for f in found]}")
        for f in found:
            if not f["new"]:
                continue
            ox, oy = f["origin"]
            px = x + (ox - clip.x0) * scale
            py = y_letter if y_letter is not None else y + (oy - clip.y0) * scale
            page.insert_text((px, py), f["new"], fontname="carlitob", fontsize=LETTER_PT)
        rec.append({"source": key, "clip": list(clip), "target": [round(v, 2) for v in target], "letters": found})
    pdf = OUT / "Figure_5_final.pdf"
    out.save(pdf, garbage=3, deflate=True)
    fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / "Figure_5_final.png")
    record = {
        "sources": {k: {"path": str((ART / v).relative_to(CLEAN)), "sha256": sha(sources[k])} for k, v in SRC.items()},
        "crops": rec,
        "output_sha256": sha(pdf.read_bytes()),
    }
    (OUT / "Figure_5_final_build.json").write_text(json.dumps(record, indent=2) + "\n")
    print(pdf)


if __name__ == "__main__":
    main()
