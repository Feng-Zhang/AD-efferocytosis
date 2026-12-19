"""Inspect actual PDF BaseFont names using only the Python standard library."""
import json
from pathlib import Path
import re
import zlib


def pdf_fonts(path):
    data = Path(path).read_bytes()
    if not data.startswith(b"%PDF-"):
        raise ValueError(f"Invalid PDF: {path}")
    parts = [data]
    for stream in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
        try:
            parts.append(zlib.decompress(stream.group(1)))
        except zlib.error:
            pass
    names = set()
    for part in parts:
        for raw in re.findall(rb"/(?:BaseFont|FontName)\s*/([^\s/<>()\[\]]+)", part):
            name = raw.decode("ascii", "replace")
            name = re.sub(r"#[0-9a-fA-F]{2}", lambda m: chr(int(m[0][1:], 16)), name)
            names.add(re.sub(r"^[A-Z]{6}\+", "", name))
    return sorted(names)


def is_arial(name):
    return bool(re.fullmatch(r"Arial(?:MT|PSMT|[-,](?:Bold|Italic|BoldItalic)(?:MT|PSMT)?)?", name, re.I))


def audit_stage_fonts(folder):
    folder = Path(folder)
    rows = []
    for path in sorted(folder.rglob("*.pdf")):
        fonts = pdf_fonts(path)
        bad = [font for font in fonts if not is_arial(font)]
        rows.append({"file": path.relative_to(folder).as_posix(), "fonts": fonts,
                     "status": "PASS" if fonts and not bad else "FAIL", "non_arial": bad})
    svg_rows = []
    for path in sorted(folder.rglob("*.svg")):
        text = path.read_text(encoding="utf-8")
        fonts = sorted(set(f.strip(" \"'") for f in re.findall(r"font-family\s*[:=]\s*([^;<>]+?)(?:;|/?>)",text)))
        # svglite typically places family declarations inside style attributes.
        fonts = sorted(set(f.split('"')[0].split("'")[0].strip() for f in fonts if f))
        bad = [font for font in fonts if font != "Arial"]
        svg_rows.append({"file":path.relative_to(folder).as_posix(),"fonts":fonts,
                         "status":"PASS" if fonts and not bad else "FAIL","non_arial":bad})
    report = {"policy": "Arial-All", "pdfs": rows, "svgs":svg_rows,
              "status": "PASS" if rows and all(r["status"] == "PASS" for r in rows+svg_rows) else "FAIL",
              "raster_note": "PNG/TIFF use ragg and the same forced-Arial grobs; font files are logged separately."}
    (folder / "FONT_AUDIT.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    if report["status"] != "PASS":
        bad = [r["file"] + ": " + ", ".join(r["fonts"]) for r in rows+svg_rows if r["status"] != "PASS"]
        raise RuntimeError("Actual PDF Arial audit failed; results not published. " + "; ".join(bad or ["No text-bearing PDF found"]))
    return report


if __name__ == "__main__":
    import sys
    print(json.dumps(audit_stage_fonts(sys.argv[1]), ensure_ascii=False, indent=2))
