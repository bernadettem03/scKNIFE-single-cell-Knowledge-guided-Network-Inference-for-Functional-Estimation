#!/usr/bin/env python3
"""Review build of Supplementary Figure 4 (old S4 + S5), 2 pages S4A-S4B, A4 portrait.

Vector crops of the approved artwork in submitted_manuscript/scKNIFE_NAR_for_prism.zip (Figure_S4_A.pdf,
Figure_S4_B.pdf, Figure_S5.pdf, Fig_04.pdf, Fig_05.pdf). Inside each crop the old panel letters are redacted
(only the letter glyph; titles such as "D  Spermidine synthesis" keep their words) and new letters are set at the
same place in Carlito Bold; everything outside the crop is removed before placing.
  S4A atlas annotation, minor identities and copy-number support (main a-d):
      specimen and overall composition; standard vs scKNIFE cell types (new panel);
      SingleR minor UMAP; 29-identity minor marker dot plot; EPCAM, DCN, C1QA;
      CNV score UMAP, CNV clusters, CNV status, CNV score distribution
  S4B subtype, programme structure and within-patient changes (main e-i):
      PG1 vs IM (new panel); patient coverage; programme-by-state heatmaps; patient H factors; PG7 tasks;
      programme activity across epithelial cells; P4 TAP1, NFKB2, COL6A1; all-cell vs matched estimators (P4, P1);
      programme network (n)
Run in the fig4_pymupdf environment. Writes outputs/Figure_S4A.pdf, Figure_S4B.pdf (+ .png) and
outputs/Figure_S4_pages_build.json.
"""
import hashlib
import json
import re
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[2]
ART = CLEAN / "05_figures" / "Figure_4" / "data" / "approved_artwork"   # approved artwork the crops are taken from
SRC = {"s4a": "Figure_S4_A.pdf",
       "s4b": "Figure_S4_B.pdf",
       "s5": "Figure_S5.pdf",
       "fig4": "Fig_04.pdf", "fig5": "Fig_05.pdf"}
OUT = HERE / "outputs"
FONT_BOLD = "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"
FONT_REG = "/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf"
W, H = 595.276, 841.89
LETTER_PT = 10

# crop: (source, clip, (x, y) target top-left, scale, [(line regex, new letter), ...])
#   the first glyph of each matching line inside the clip is redacted and replaced by the new letter ("" = removed only)
PAGES = {
    "S4A": ("Supplementary Figure 4A · Atlas annotation, minor identities and copy-number support", [
        ("s4a", (0, 0, 792, 296), (58, 16), 0.59, [(r"^a$", "a"), (r"^b$", "b")]),
        ("new:fig4_b_celltype_umaps.pdf", None, (8, 198), 0.80, "c"),
        ("fig4", (0, 372, 322, 546), (312, 190), 0.85, [(r"^e$", "d")]),
        ("s4b", (10, 4, 806, 535), (34, 338), 0.65, [(r"^g$", "e")]),
        ("fig4", (25, 546, 322, 712), (8, 696), 0.66, [(r"^h$", "f"), (r"^i$", "g"), (r"^j$", "h")]),
        ("fig4", (322, 372, 485, 546), (206, 692), 0.60, [(r"^f$", "i"), (r"^k$", "")]),
        ("s4a", (298, 682, 765, 868), (306, 684), 0.44, [(r"^e$", "j"), (r"^f$", "k")]),
        ("s4a", (315, 970, 650, 1102), (312, 768), 0.44, []),
        ("fig4", (485, 372, 595, 546), (514, 694), 0.70, [(r"^g$", "l")]),
    ]),
    "S4B": ("Supplementary Figure 4B · Subtype, programme structure and within-patient changes", [
        ("new:fig4_f2_pg1_im.pdf", None, (8, 20), 0.80, "a"),
        ("s5", (33, 30, 240, 215), (148, 18), 0.72, [(r"^A\s+Patient coverage", "b")]),
        ("s5", (243, 30, 398, 218), (306, 18), 0.72, [(r"^B\s+PG by cell", "c")]),
        ("s5", (434, 30, 595, 218), (432, 18), 0.72, [(r"^C\s+PG by patient", "d")]),
        ("s5", (24, 392, 300, 600), (8, 160), 0.68, [(r"^F\s+Patient mean", "e")]),
        ("s5", (0, 214, 290, 392), (206, 164), 0.65, [(r"^D\s+Spermidine", "f")]),
        ("s5", (335, 232, 595, 392), (404, 172), 0.67, [(r"^E\s+S-adenosyl", "g")]),
        ("fig5", (0, 575, 595, 818), (28, 340), 0.89, [(r"^j$", "h")]),
        ("fig5", (345, 136, 595, 236), (16, 562), 1.08, [(r"^c$", "i"), (r"^d$", "j"), (r"^e$", "k")]),
        ("s5", (293, 662, 445, 835), (12, 676), 0.91, [(r"^J\s+P4 all", "l")]),
        ("s5", (445, 682, 595, 835), (158, 694), 0.91, [(r"^K\s+P1 all", "m")]),
        ("fig5", (343, 8, 595, 136), (326, 694), 1.0, [(r"^b$", "n")]),
    ]),
}
PANELS = CLEAN / "05_figures" / "Figure_4" / "outputs" / "panels_merged"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def cropped(src_bytes, clip, relabel):
    """Copy of the source page: old letters (first glyph of matching lines inside clip) and everything outside clip
    removed. Returns the document and the old letter glyph boxes with their new letters."""
    doc = fitz.open(stream=src_bytes, filetype="pdf")
    pg = doc[0]
    found = []
    for b in pg.get_text("rawdict")["blocks"]:
        for line in b.get("lines", []):
            chars = [c for s in line["spans"] for c in s["chars"]]
            text = "".join(c["c"] for c in chars).strip()
            if not text or not fitz.Rect(line["bbox"]).intersects(clip):
                continue
            for pattern, new in relabel:
                if re.search(pattern, text):
                    glyph = next(c for c in chars if c["c"].strip())
                    box = fitz.Rect(glyph["bbox"])
                    inset = box.height * 0.3   # keep the glyph box off the neighbouring lines
                    pg.add_redact_annot(fitz.Rect(box.x0, box.y0 + inset, box.x1, box.y1 - inset), fill=False)
                    found.append({"old": text[:40], "new": new, "bbox": list(box), "origin": list(glyph["origin"]),
                                  "size": line["spans"][0]["size"]})
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE)
    big = 1e4
    for r in (fitz.Rect(-big, -big, big, clip.y0), fitz.Rect(-big, clip.y1, big, big),
              fitz.Rect(-big, clip.y0, clip.x0, clip.y1), fitz.Rect(clip.x1, clip.y0, big, clip.y1)):
        pg.add_redact_annot(r, fill=False)
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_PIXELS, graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED)
    return doc, found


def main():
    OUT.mkdir(exist_ok=True)
    sources = {k: (ART / v).read_bytes() for k, v in SRC.items()}
    record = {"sources": {k: {"path": str((ART / v).relative_to(CLEAN)), "sha256": sha(sources[k])} for k, v in SRC.items()},
              "pages": {}}
    for name, (title, crops) in PAGES.items():
        out = fitz.open()
        page = out.new_page(width=W, height=H)
        page.insert_font(fontname="carlitob", fontfile=FONT_BOLD)
        page.insert_font(fontname="carlito", fontfile=FONT_REG)
        page.insert_text((8, 12), title, fontname="carlitob", fontsize=8)
        rec = []
        for key, clip, (x, y), scale, relabel in crops:
            if key.startswith("new:"):
                path = PANELS / key[4:]
                doc = fitz.open(path)
                r = doc[0].rect
                target = fitz.Rect(x, y, x + r.width * scale, y + r.height * scale)
                page.show_pdf_page(target, doc, 0)
                page.insert_text((x, y + 8), relabel, fontname="carlitob", fontsize=LETTER_PT)
                rec.append({"source": key, "sha256": sha(path.read_bytes()), "target": [round(v, 2) for v in target], "letter": relabel})
                continue
            clip = fitz.Rect(clip)
            doc, found = cropped(sources[key], clip, relabel)
            target = fitz.Rect(x, y, x + clip.width * scale, y + clip.height * scale)
            page.show_pdf_page(target, doc, 0, clip=clip)
            letters = sorted(new for _, new in relabel)
            if sorted(f["new"] for f in found) != letters:
                raise RuntimeError(f"{name} {key} {list(clip)}: expected letters {letters}, found {[f['old'] for f in found]}")
            for f in found:
                if not f["new"]:
                    continue
                ox, oy = f["origin"]
                px, py = x + (ox - clip.x0) * scale, y + (oy - clip.y0) * scale
                size = LETTER_PT if f["size"] >= 9 else max(7.0, f["size"] * scale + 1)
                if f["size"] < 9:
                    px = max(2.0, px - 2.5)
                page.insert_text((px, py), f["new"], fontname="carlitob", fontsize=size)
            rec.append({"source": key, "clip": list(clip), "target": [round(v, 2) for v in target], "letters": found})
        pdf = OUT / f"Figure_{name}.pdf"
        out.save(pdf, garbage=3, deflate=True)
        fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / f"Figure_{name}.png")
        record["pages"][name] = {"title": title, "crops": rec, "sha256": sha(pdf.read_bytes())}
        print(pdf)
    (OUT / "Figure_S4_pages_build.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
