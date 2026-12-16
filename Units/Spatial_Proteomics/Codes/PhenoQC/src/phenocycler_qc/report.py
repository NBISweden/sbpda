"""Combined report for full QC runs: image QC followed by cell SNR in one portable HTML file."""

from __future__ import annotations
import html, re
from pathlib import Path
from .compat import replace


def _body(path):
    text = Path(path).read_text(encoding="utf-8")
    m = re.search(r"<body[^>]*>(.*)</body>", text, flags=re.S | re.I)
    return m.group(1) if m else text


def combined_report(out, cell_status, cell_error):
    """Write out/full_report.html. Each part keeps its own content; the image QC part is required."""
    out = Path(out)
    e = html.escape
    parts = [
        "<nav><a href='#image-qc'>1 · Image QC</a> · <a href='#cell-snr'>2 · Cell-based SNR</a></nav>",
        "<section id='image-qc'><p class='part'>PART 1 · IMAGE QC</p>",
        _body(out / "report.html"),
        "</section><hr><section id='cell-snr'><p class='part'>PART 2 · CELL-BASED SNR</p>",
    ]
    cell = out / "cell" / "report.html"
    if cell_status == "COMPLETED" and cell.exists():
        parts.append(_body(cell))
    else:
        parts.append(
            f"<h1>Cell-based SNR · {e(str(cell_status or 'NOT RUN'))}</h1>"
            f"<p class='warning'>{e(cell_error or 'The cell SNR part did not produce results.')} "
            "The image QC above is complete and unaffected.</p>"
        )
    parts.append("</section>")
    css = (
        "body{font:15px/1.6 system-ui;max-width:1200px;margin:36px auto;padding:0 24px;color:#243c45}"
        "h1,h2{color:#165469}img{max-width:100%;height:auto}table{border-collapse:collapse;font-size:12px}"
        "td,th{padding:5px 8px;border-bottom:1px solid #ddd;text-align:left}pre{white-space:pre-wrap;"
        "overflow-wrap:anywhere;background:#f3f6f7;padding:16px;font-size:11px}.warning{background:#fff3d8;"
        "padding:12px}.part{font-size:11px;letter-spacing:2px;color:#196575;font-weight:700;margin:24px 0 0}"
        "nav{position:sticky;top:0;background:white;padding:8px 0;border-bottom:1px solid #ddd}hr{margin:40px 0}"
    )
    content = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Full QC report</title><style>'
        + css
        + "</style></head><body>"
        + "".join(parts)
        + "</body></html>"
    )
    tmp = out / "full_report.tmp.html"
    tmp.write_text(content, encoding="utf-8")
    replace(tmp, out / "full_report.html")
