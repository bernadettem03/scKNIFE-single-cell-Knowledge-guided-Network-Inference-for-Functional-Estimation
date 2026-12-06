#!/usr/bin/env python3
"""Review build of Supplementary Figure 5 (from Figures 6, 7 and S6), 2 pages S5A-S5B, A4 portrait.

Vector crops of the approved artwork in submitted_manuscript/scKNIFE_NAR_for_prism.zip (Fig_06.pdf, Fig_07.pdf,
Figure_S6.pdf) with old panel letters redacted and replaced in Carlito Bold:
  S5A metabolism support: Fig 6c (MEIA concordance), S6A-B (metastatic-status LC-MS coverage & enrichment),
      Fig 6e-k (7 paired Myeloid metabolites), Fig 6q-s (P3 longitudinal trajectories),
      S6C-E (Myeloid carnitine activity UMAPs)
  S5B cell-cell communication support: Fig 7h-k (PDGFB/PDGFRB activity and expression UMAPs),
      Fig 7l-n (paired biopsy vs surgery Endothelial PDGFB, PVL PDGFRB, and Endothelial->PVL PDGF score)
Run in the fig4_pymupdf environment. Writes outputs/Figure_S5A.pdf, Figure_S5B.pdf (+ .png) and
outputs/Figure_S5_pages_build.json.
"""
import hashlib
import json
import re
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[2]
ART = CLEAN / "05_figures" / "Figure_5" / "data" / "approved_artwork"   # approved artwork the crops are taken from
SRC = {
    "fig6": "Fig_06.pdf",
    "fig7": "Fig_07.pdf",
    "s6": "Figure_S6.pdf",
}
OUT = HERE / "outputs"
FONT_BOLD = "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"
W, H = 595.276, 841.89
LETTER_PT = 10

# (source, clip, (x, y) target top-left, scale, [(line regex, new letter, min_size), ...])
PAGES = {
    "S5A": ("Supplementary Figure 5A · MEIA concordance, metastatic LC-MS context, Myeloid metabolites and P3 trajectories", [
        ("fig6", (412, 10, 588, 152), (10, 26), 0.84, [(r"^c$", "a", 8.5)]),
        ("s6", (0, 0, 415, 290), (166, 18), 0.51, [(r"^A\s+Metastatic", "b", 6.0)]),
        ("s6", (425, 0, 825, 290), (382, 18), 0.51, [(r"^B\s+Metastatic", "c", 6.0)]),
        ("fig6", (154, 152, 588, 252), (24, 184), 1.20, [
            (r"^e$", "d", 8.5), (r"^f$", "e", 8.5), (r"^g$", "f", 8.5), (r"^h$", "g", 8.5), (r"^i$", "h", 8.5),
        ]),
        ("fig6", (160, 253, 430, 267), (176, 308), 0.88, []),
        ("fig6", (10, 268, 232, 376), (14, 336), 1.00, [(r"^j$", "i", 8.5), (r"^k$", "j", 8.5)]),
        ("fig6", (236, 396, 588, 544), (246, 332), 0.96, [(r"^q$", "k", 8.5), (r"^r$", "l", 8.5), (r"^s$", "m", 8.5)]),
        ("s6", (8, 332, 810, 575), (14, 512), 0.71, [
            (r"^C\s+Myeloid", "n", 6.0), (r"^D\s+Myeloid", "o", 6.0), (r"^E\s+Myeloid", "p", 6.0),
        ]),
    ]),
    "S5B": ("Supplementary Figure 5B · PDGF spatial localization and paired biopsy-to-surgery trajectories", [
        ("fig7", (462, 162, 588, 263), (36, 22), 2.00, [(r"^h$", "a", 8.5)]),
        ("fig7", (462, 262, 588, 352), (310, 42), 2.00, [(r"^i$", "b", 8.5)]),
        ("fig7", (462, 356, 588, 438), (36, 268), 2.00, [(r"^j$", "c", 8.5), (r"^k$", "", 8.5)]),
        ("fig7", (462, 436.2, 588, 544), (310, 264), 2.00, [(r"^k$", "d", 8.5)]),
        ("fig7", (10, 408, 324, 568), (58, 536), 1.48, [(r"^l$", "e", 8.5), (r"^m$", "f", 8.5), (r"^n$", "g", 8.5)]),
    ]),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def cropped(src_bytes, clip, relabel):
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
            if "Immature" in text or "myCAF-like" in text:
                for ch in chars:
                    if ch["c"].strip():
                        pg.add_redact_annot(fitz.Rect(ch["bbox"]), fill=False)
                continue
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
        page.insert_text((8, 12), title, fontname="carlitob", fontsize=8)
        rec = []
        for key, clip, (x, y), scale, relabel in crops:
            clip = fitz.Rect(clip)
            doc, found = cropped(sources[key], clip, relabel)
            target = fitz.Rect(x, y, x + clip.width * scale, y + clip.height * scale)
            page.show_pdf_page(target, doc, 0, clip=clip)
            expected = sorted(new for _, new, _ in relabel)
            if sorted(f["new"] for f in found) != expected:
                raise RuntimeError(f"{name} {key} {list(clip)}: expected {expected}, found {[f['old'] for f in found]}")
            for f in found:
                if not f["new"]:
                    continue
                ox, oy = f["origin"]
                px, py = x + (ox - clip.x0) * scale, y + (oy - clip.y0) * scale
                size = LETTER_PT if key != "s6" else max(8.0, f["size"] * scale + 1.5)
                if key == "s6":
                    px = max(2.0, px - 2.0)
                page.insert_text((px, py), f["new"], fontname="carlitob", fontsize=size)
            rec.append({"source": key, "clip": list(clip), "target": [round(v, 2) for v in target], "letters": found})
        pdf = OUT / f"Figure_{name}.pdf"
        out.save(pdf, garbage=3, deflate=True)
        fitz.open(pdf)[0].get_pixmap(dpi=200).save(OUT / f"Figure_{name}.png")
        record["pages"][name] = {"title": title, "crops": rec, "sha256": sha(pdf.read_bytes())}
        print(pdf)
    (OUT / "Figure_S5_pages_build.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
