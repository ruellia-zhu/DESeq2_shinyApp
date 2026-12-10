"""Verify actual downloaded PNG/TIFF/PDF dimensions and rendered content.

Run after browser_v140.cjs; requires Pillow and PyMuPDF.
"""
from pathlib import Path
import json
import fitz
from PIL import Image

root = Path(__file__).resolve().parents[1]
out = root / "validation" / "v1.4.0"
checks = []
for name, size in [
    ("pca.png", (800, 800)),
    ("volcano.png", (1200, 800)),
    ("volcano.tiff", (1200, 800)),
    ("browser_pca_download.png", (900, 600)),
    ("browser_volcano.png", (1000, 700)),
    ("browser_volcano.tiff", (1000, 700)),
]:
    with Image.open(out / name) as im:
        assert im.size == size, (name, im.size, size)
        extrema = im.convert("RGB").getextrema()
        assert any(low < high for low, high in extrema), f"blank image: {name}"
        raw_dpi = im.info.get("dpi")
        dpi = tuple(float(value) for value in raw_dpi) if raw_dpi else None
        if dpi:
            assert all(abs(value - 300) < 0.1 for value in dpi), (name, dpi)
        checks.append({"file": name, "pixels": im.size, "dpi": dpi, "nonblank": True})

for name, pixels in [("volcano.pdf", (1200, 800)), ("browser_volcano.pdf", (1000, 700))]:
    with fitz.open(out / name) as doc:
        assert len(doc) == 1
        page = doc[0]
        expected = tuple(value / 300 * 72 for value in pixels)
        assert abs(page.rect.width - expected[0]) < 0.02
        assert abs(page.rect.height - expected[1]) < 0.02
        assert "log2(Fold Change)" in page.get_text()
        if name.startswith("browser"):
            assert "Volcano export v1.4.0" in page.get_text()
            assert "调控方向" in page.get_text(), "Chinese PDF legend was lost"
            chinese_glyphs = {
                chr(char[0]): char[1]
                for span in page.get_texttrace()
                for char in span["chars"]
                if chr(char[0]) in "调控方向"
            }
            assert set(chinese_glyphs) == set("调控方向")
            assert all(glyph > 0 for glyph in chinese_glyphs.values()), "PDF contains missing Chinese glyphs"
            assert len(set(chinese_glyphs.values())) == 4, "Chinese legend renders repeated placeholder glyphs"
            for text in ("FC = 10", "FC = 0.1", "pvalue = 0.001"):
                boxes = page.search_for(text)
                assert boxes, f"missing threshold label: {text}"
                assert all(page.rect.contains(box) for box in boxes), f"clipped threshold label: {text}"
        page.get_pixmap(dpi=150).save(out / name.replace(".pdf", "_pdf_preview.png"))
        checks.append({"file": name, "page_points": [page.rect.width, page.rect.height], "text_verified": True})

report = json.loads((out / "browser_report.json").read_text())
assert report["passed"] and not report["errors"]
assert len(report["entryPoints"]) == 2
(out / "export_verification.json").write_text(json.dumps({"passed": True, "checks": checks}, indent=2))
print(f"EXPORT_VERIFICATION_PASS: {len(checks)} files; 2 launch paths; zero browser errors")
