"""Facility-side layer on top of a completed run: pasted panel tables, cycle summary, reviewer decisions
and the user-facing QC summary report.

Nothing here changes measured results. The technical reports and their checksum manifest stay as
produced; reviewer decisions and a renamed sample label live in the run directory (review.json,
job.json) and are rendered on demand.
"""

from __future__ import annotations
import base64, csv, html, io, re
from pathlib import Path
from .common import atomic_json, read_json, now
from . import __version__

DECISIONS = ["PASS", "NEEDS OPTIMISATION", "NOT PASS", "NOTE"]
DECISION_COLORS = {
    "PASS": "#cdebd5",
    "NEEDS OPTIMISATION": "#fde2b8",
    "NOT PASS": "#f6c4bd",
    "NOTE": "#e8edf0",
}
# PhenoCycler-Fusion report order (facility template Table 2): Atto550, Cy5, AF750.
DYE_COLUMNS = ["ATTO550", "CY5", "AF750"]
DYE_LABELS = {"ATTO550": "Atto550", "CY5": "Cy5", "AF750": "AF750"}
FIELDS = ["index", "marker", "cycle", "dye", "exposure_ms", "concentration", "barcode", "rrid", "catalog"]
HEADER_ALIASES = {
    "index": ["index", "channelindex"],
    "marker": [
        "marker",
        "antibody",
        "biomarker",
        "target",
        "name",
        "markername",
        "antibodybarcodefluorophore",
    ],
    "cycle": ["cycle", "cycleno", "cyclenumber"],
    "dye": ["dye", "fluorophore", "reporter", "channel", "fluor", "filter"],
    "exposure_ms": ["exposure", "exposurems", "exposuretime", "exposuretimems", "exp", "expms", "exptime"],
    "concentration": ["concentration", "dilution", "conc", "antibodyconcentration", "titre", "titer"],
    "barcode": ["barcode", "bx"],
    "rrid": ["rrid"],
    "catalog": ["akoyaid", "catalog", "catalogue", "catalognumber", "cat", "catno", "productid"],
}


def key(text):
    """Comparison key for marker names and headers: lowercase letters and digits only."""
    return re.sub(r"[^a-z0-9]", "", str(text).lower())


def canonical_dye(text):
    t = key(text)
    if not t or t in {"", "na", "none"}:
        return None
    if "dapi" in t:
        return "DAPI"
    if "atto550" in t or t == "550":
        return "ATTO550"
    if "750" in t:
        return "AF750"
    if "cy5" in t or "647" in t:
        return "CY5"
    return str(text).replace(" ", "").upper()


def parse_cell(text):
    """One antibody description, e.g. 'CD57-BX028 (200 ms)', 'CD3e - BX045 - Cy5', 'HLA-DR BX033 1:300'."""
    text = str(text).strip()
    out = {}
    m = re.search(r"([\d.]+)\s*ms\b", text, flags=re.I)
    if m:
        out["exposure_ms"] = float(m.group(1))
    m = re.search(r"\b1\s*:\s*\d+\b|\b[\d.]+\s*(?:µg|ug|mg|ng)\s*/\s*ml\b", text, flags=re.I)
    if m:
        out["concentration"] = re.sub(r"\s+", "", m.group(0))
    m = re.search(r"\bBX\s*\d+\b", text, flags=re.I)
    if m:
        out["barcode"] = m.group(0).replace(" ", "").upper()
    # Only parentheses holding acquisition details are removed: "(200 ms)", "(1:200)", not "(p Ser28)".
    name = re.sub(r"\((?=[^)]*(?:\d\s*ms\b|\b1\s*:\s*\d|/\s*ml\b))[^)]*\)", " ", text, flags=re.I)
    if m:
        name = re.split(r"[\s\-–]*\bBX\s*\d+\b", name, flags=re.I)[0]
    name = re.split(r"\s+-\s+", name)[0]
    out["marker"] = name.strip(" -–\t")
    return out


def _rows(text):
    lines = [x for x in str(text).replace("\r\n", "\n").replace("\r", "\n").split("\n") if x.strip()]
    if not lines:
        return []
    sep = "\t" if "\t" in lines[0] else ";" if lines[0].count(";") > lines[0].count(",") else ","
    return [[c.strip() for c in row] for row in csv.reader(lines, delimiter=sep)]


def parse_panel_text(text):
    """Pasted panel table -> list of channel annotations (see FIELDS).

    Two layouts are accepted, both with a header row:
    - long: one antibody per row; columns recognised by name (marker/antibody, cycle, dye/fluorophore,
      exposure, concentration/dilution, barcode, RRID, Akoya ID); unknown columns are ignored;
    - cycle grid (facility report Table 2): first column 'Cycle', one column per fluorophore, cells such
      as 'CD57-BX028 (200 ms)'; '-' or empty means no antibody.
    """
    rows = _rows(text)
    if len(rows) < 2:
        raise ValueError("Paste a table with a header row and at least one antibody row.")
    header = [key(h) for h in rows[0]]
    dyes = [canonical_dye(h) if i else None for i, h in enumerate(rows[0])]
    if header[0].startswith("cycle") and any(d in DYE_COLUMNS for d in dyes[1:]):
        out = []
        for row in rows[1:]:
            m = re.search(r"\d+", row[0] if row else "")
            if not m:
                continue
            for i, cell in enumerate(row[1:], start=1):
                if i >= len(dyes) or dyes[i] is None or not cell.strip(" -–"):
                    continue
                entry = {**parse_cell(cell), "cycle": int(m.group(0)), "dye": dyes[i]}
                if entry["marker"]:
                    out.append(entry)
        if not out:
            raise ValueError("No antibodies found in the pasted cycle table.")
        return out
    columns = {}
    for field, aliases in HEADER_ALIASES.items():
        for i, h in enumerate(header):
            if i not in columns.values() and (
                h in aliases or (field == "exposure_ms" and h.startswith("exposure"))
            ):
                columns[field] = i
                break
    if "marker" not in columns and "index" not in columns:
        raise ValueError(
            "The header needs a marker (or antibody) column. Recognised columns: marker, cycle, dye, "
            "exposure, concentration, barcode, RRID, Akoya ID."
        )
    out = []
    for row in rows[1:]:

        def get(f):
            v = row[columns[f]].strip() if f in columns and columns[f] < len(row) else ""
            return "" if v.lower() in {"none", "na", "n/a", "-", "–", "nan"} else v

        entry = parse_cell(get("marker")) if get("marker") else {}
        for f in ["barcode", "rrid", "catalog", "concentration"]:
            if get(f):
                entry[f] = get(f)
        if get("index"):
            try:
                entry["index"] = int(get("index"))
            except ValueError:
                raise ValueError(f"Index '{get('index')}' is not a whole number.")
        if get("cycle"):
            m = re.search(r"\d+", get("cycle"))
            if m:
                entry["cycle"] = int(m.group(0))
        if get("dye"):
            entry["dye"] = canonical_dye(get("dye"))
        if get("exposure_ms"):
            m = re.search(r"[\d.]+", get("exposure_ms"))
            if m:
                entry["exposure_ms"] = float(m.group(0))
        if entry.get("marker") or "index" in entry:
            out.append(entry)
    if not out:
        raise ValueError("No antibody rows found in the pasted table.")
    return out


def write_panel_csv(entries, path):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=FIELDS, extrasaction="ignore")
    w.writeheader()
    for e in entries:
        w.writerow({k: e.get(k, "") for k in FIELDS})
    Path(path).write_text(buf.getvalue(), encoding="utf-8")


# ---- cycle summary ---------------------------------------------------------------------------------


def antibody_label(ch):
    name = str(ch["marker"])
    if ch.get("barcode") and str(ch["barcode"]).upper() not in name.upper():
        name += "-" + str(ch["barcode"])
    extra = []
    if ch.get("exposure_ms") is not None:
        extra.append(f"{ch['exposure_ms']:g} ms")
    if ch.get("concentration"):
        extra.append(str(ch["concentration"]))
    return name + (f" ({', '.join(extra)})" if extra else "")


def cycle_table(channels, pairs=()):
    """Cycle x fluorophore grid in the facility report layout.

    Returns {"dyes": [...], "rows": [{"cycle": n, "cells": {dye: [channel summaries]}}], "unknown": [...],
    "nuclear": [...]}. Missing cycle numbers between the first and last are listed as empty rows (blank
    cycles); channels without a cycle are listed separately.
    """
    flagged = {}
    for p in pairs or []:
        for a, b in [(p.get("index_a"), p.get("marker_b")), (p.get("index_b"), p.get("marker_a"))]:
            if a is not None:
                flagged.setdefault(a, []).append(b)
    from .screens import is_background

    def summary(ch):
        return {
            "index": ch["index"],
            "marker": ch["marker"],
            "label": antibody_label(ch),
            "exposure_ms": ch.get("exposure_ms"),
            "concentration": ch.get("concentration"),
            "status": ch.get("status"),
            "pairs": flagged.get(ch["index"], []),
        }

    nuclear = [
        ch
        for ch in channels
        if str(ch.get("dye", "")).upper() == "DAPI" or key(ch["marker"]) in {"dapi", "hoechst"}
    ]
    stains = [ch for ch in channels if ch not in nuclear]
    known = [ch for ch in stains if ch.get("cycle") is not None]
    dyes = DYE_COLUMNS + sorted({str(ch.get("dye")) for ch in known} - set(DYE_COLUMNS))
    dyes = [d for d in dyes if d in DYE_COLUMNS or any(str(ch.get("dye")) == d for ch in known)]
    rows = []
    if known:
        cycles = [int(ch["cycle"]) for ch in known]
        for n in range(min(cycles + [1]), max(cycles) + 1):
            cells = {
                d: [summary(ch) for ch in known if int(ch["cycle"]) == n and str(ch.get("dye")) == d]
                for d in dyes
            }
            rows.append(
                {
                    "cycle": n,
                    "cells": cells,
                    "background": any(is_background(ch) for ch in known if int(ch["cycle"]) == n),
                }
            )
    return {
        "dyes": dyes,
        "labels": {d: DYE_LABELS.get(d, d) for d in dyes},
        "rows": rows,
        "unknown": [summary(ch) for ch in stains if ch.get("cycle") is None],
        "nuclear": [summary(ch) for ch in nuclear],
    }


# ---- reviewer decisions ----------------------------------------------------------------------------


def review_log(p):
    f = Path(p) / "review.json"
    return read_json(f)["entries"] if f.exists() else []


def add_review(p, entry, user=None):
    """Append one decision; earlier entries are kept (latest per channel is the current one)."""
    if entry.get("decision") not in DECISIONS:
        raise ValueError("Decision must be one of " + ", ".join(DECISIONS) + ".")
    reviewer = str(entry.get("reviewer") or "").strip()
    if not reviewer:
        raise ValueError("Enter the reviewer's initials.")
    entries = review_log(p)
    entries.append(
        {
            "index": entry.get("index"),
            "marker": entry.get("marker"),
            "decision": entry["decision"],
            "comment": str(entry.get("comment") or "").strip(),
            "reviewer": reviewer,
            "login": user,
            "time": now(),
        }
    )
    atomic_json(Path(p) / "review.json", {"entries": entries})
    return entries


def current_reviews(entries):
    """Latest decision per channel index; key 'sample' holds the latest sample-level note."""
    out = {}
    for e in entries:
        out["sample" if e.get("index") is None else str(e["index"])] = e
    return out


# ---- user-facing summary report --------------------------------------------------------------------

CSS = (
    "body{font:14px/1.55 system-ui,-apple-system,Segoe UI,sans-serif;max-width:1100px;margin:32px auto;padding:0 24px;color:#22343b}"
    "h1{color:#165469;margin-bottom:4px}h2{color:#165469;margin-top:32px;border-bottom:2px solid #d8e3e6;padding-bottom:4px}"
    "table{border-collapse:collapse;width:100%;font-size:12.5px;margin:8px 0}td,th{border:1px solid #cfd8db;padding:5px 7px;text-align:left;vertical-align:top}"
    "th{background:#eef3f4}img{max-width:100%;height:auto;border:1px solid #e3e8ea;margin:6px 0}.meta td:first-child{width:200px;font-weight:600;background:#f6f8f9}"
    ".muted{color:#5d6f75}.small{font-size:11.5px}.note{background:#f3f7f8;border-left:4px solid #196575;padding:10px 14px;white-space:pre-wrap}"
    ".legend span{display:inline-block;padding:2px 8px;margin-right:6px;border:1px solid #cfd8db;font-size:11.5px}.flag{color:#a3470b;font-weight:600}"
    "@media print{body{margin:0;max-width:none}h2{break-after:avoid}table,img{break-inside:avoid}}"
)


def _img(path):
    path = Path(path)
    if not path.is_file():
        return ""
    kind = "png" if path.suffix == ".png" else "jpeg"
    return f'<img src="data:image/{kind};base64,{base64.b64encode(path.read_bytes()).decode()}">'


def summary_report(p, job):
    """Self-contained HTML in the layout of the facility PhenoCycler report (cycle table, marker table)."""
    p = Path(p)
    out = p / "output"
    r = read_json(out / "result.json")
    m = read_json(out / "metadata.json")
    pairs = read_json(out / "pairs.json") if (out / "pairs.json").exists() else []
    cell = (
        read_json(out / "cell/result.json")
        if (out / "cell/result.json").exists() and job.get("cell_status") == "COMPLETED"
        else None
    )
    reviews = current_reviews(review_log(p))
    e = html.escape
    cell_by = {c["index"]: c for c in cell["channels"]} if cell else {}

    def decision_style(index):
        rv = reviews.get(str(index))
        return f' style="background:{DECISION_COLORS[rv["decision"]]}"' if rv else ""

    stains = [c for c in r["channels"]]
    reviewed = [rv for k, rv in reviews.items() if k != "sample"]
    counts = {d: sum(1 for rv in reviewed if rv["decision"] == d) for d in DECISIONS[:3]}
    meta_rows = [
        (
            "Sample",
            e(job["sample"])
            + (
                f' <span class="muted small">(run label: {e(r["sample"])})</span>'
                if job["sample"] != r["sample"]
                else ""
            ),
        ),
        ("Image file", e(Path(m["source"]["path"]).name)),
        (
            "Image",
            f"{m['width']:,} × {m['height']:,} px"
            + (f" · {m['pixel_um']:.3f} µm/px" if m.get("pixel_um") else "")
            + f" · {len(r['channels'])} channels · {m['dtype']}",
        ),
        (
            "QC run",
            f"{e(job['id'])} · {e((job.get('completed') or job['created'])[:10])} · PhenoQC {e(r['config'].get('code_version', '') or __version__)}",
        ),
        (
            "Automated image QC",
            f"{r['counts']['PASS']} PASS · {r['counts']['REVIEW']} REVIEW · {r['counts']['NOT ASSESSABLE']} NOT ASSESSABLE",
        ),
        (
            "Reviewer decisions",
            f"{len(reviewed)} of {len(stains)} channels reviewed · "
            + " · ".join(f"{v} {k}" for k, v in counts.items()),
        ),
    ]
    parts = [
        f"<h1>PhenoCycler QC summary · {e(job['sample'])}</h1>",
        f"<p class='muted'>Generated {e(now()[:16].replace('T', ' '))} UTC from PhenoQC run {e(job['id'])}.</p>",
        "<table class='meta'>"
        + "".join(f"<tr><td>{k}</td><td>{v}</td></tr>" for k, v in meta_rows)
        + "</table>",
    ]
    if "sample" in reviews:
        rv = reviews["sample"]
        parts.append(
            f"<h2>Overall evaluation</h2><div class='note'>{e(rv['comment'])}</div><p class='muted small'>{e(rv['reviewer'])} · {e(rv['time'][:10])}</p>"
        )

    t = cycle_table(r["channels"], pairs)
    parts.append("<h2>Antibody distribution across cycles</h2>")
    legend = (
        "<p class='legend small'>"
        + "".join(f"<span style='background:{DECISION_COLORS[d]}'>{d.title()}</span>" for d in DECISIONS[:3])
        + "<span>Not reviewed</span> <span class='flag'>⚠</span> possible spillover/carryover partner (pair screen)</p>"
    )
    if t["rows"]:
        parts.append(legend)
        parts.append(
            "<table><tr><th>Cycle</th>"
            + "".join(f"<th>{e(t['labels'][d])} (exposure, concentration)</th>" for d in t["dyes"])
            + "</tr>"
        )
        for row in t["rows"]:
            parts.append(f"<tr><td>{row['cycle']}</td>")
            for d in t["dyes"]:
                cells = row["cells"][d]
                if not cells:
                    parts.append("<td>–</td>")
                    continue
                parts.append(
                    "<td"
                    + decision_style(cells[0]["index"])
                    + ">"
                    + "<br>".join(
                        e(c["label"])
                        + (
                            f" <span class='flag' title='{e(', '.join(c['pairs']))}'>⚠</span>"
                            if c["pairs"]
                            else ""
                        )
                        for c in cells
                    )
                    + "</td>"
                )
            parts.append("</tr>")
        parts.append("</table>")
        if t["nuclear"]:
            parts.append(
                "<p class='small muted'>Nuclear stain: "
                + ", ".join(e(c["label"]) for c in t["nuclear"])
                + ".</p>"
            )
    if t["unknown"]:
        parts.append(
            "<p class='small'><b>Cycle unknown</b> (no cycle in the file and no pasted panel table): "
            + ", ".join(e(c["label"]) for c in t["unknown"])
            + ".</p>"
        )
    if pairs:
        parts.append(
            "<p class='small'><b>Pair screen candidates</b> (unusually correlated fine detail; check the images): "
            + "; ".join(
                f"{e(x['marker_a'])} / {e(x['marker_b'])} ({e(x['relation'])}, r = {x.get('highpass_correlation', 0):.2f})"
                for x in pairs[:20]
            )
            + ".</p>"
        )

    parts.append("<h2>Tissue overview and sampled fields</h2>" + _img(out / "roi_map.png"))
    parts.append(
        "<h2>Marker evaluation</h2><p class='small muted'>Automated columns are screening measurements; the "
        "reviewer decision is the facility's hands-on evaluation. Above glass noise: tissue mean above the "
        "glass in units of glass noise (≥5× clearly visible). Cell SNR: brightest 20% ÷ dimmest 10% of cells "
        "(&lt;3 warning, ≥10 good).</p>"
    )
    parts.append(
        "<table><tr><th>Marker</th><th>Cycle</th><th>Dye</th><th>Exposure</th><th>Conc.</th><th>Image QC</th>"
        "<th>Above glass noise</th>"
        + ("<th>Cell SNR</th>" if cell else "")
        + "<th>Reviewer decision</th><th>Comment</th></tr>"
    )
    for ch in r["channels"]:
        rv = reviews.get(str(ch["index"]))
        c = cell_by.get(ch["index"])
        cell_text = (
            "ref."
            if c and c.get("reference_channel")
            else (
                "∞"
                if c and c.get("median_infinite")
                else f"{c['median_snr']:.1f}"
                if c and c.get("median_snr") is not None
                else "N/A"
            )
        )
        parts.append(
            f"<tr{decision_style(ch['index'])}><td><b>{e(ch['marker'])}</b>{('<br><span class=small>' + e(ch['barcode']) + '</span>') if ch.get('barcode') else ''}</td>"
            f"<td>{ch.get('cycle') if ch.get('cycle') is not None else '–'}</td><td>{e(DYE_LABELS.get(str(ch.get('dye')), ch.get('dye') or '–'))}</td>"
            f"<td>{(format(ch['exposure_ms'], 'g') + ' ms') if ch.get('exposure_ms') is not None else '–'}</td><td>{e(ch.get('concentration') or '–')}</td>"
            f"<td>{e(ch['status'])}{('<br><span class=small>' + e('; '.join(ch['reasons'])) + '</span>') if ch['reasons'] else ''}</td>"
            f"<td>{(format(ch['snr_proxy'], '.1f') + '×') if ch.get('snr_proxy') is not None else 'N/A'}</td>"
            + (f"<td>{cell_text}</td>" if cell else "")
            + f"<td>{(e(rv['decision']) + '<br><span class=small>' + e(rv['reviewer']) + ' · ' + e(rv['time'][:10]) + '</span>') if rv else '<span class=muted>not reviewed</span>'}</td>"
            f"<td>{e(rv['comment']) if rv else ''}</td></tr>"
        )
    parts.append("</table>")
    parts.append("<h2>Screening figures</h2>")
    for name, caption in [
        ("screening.png", "Potential marker loss and spillover/carryover screens."),
        ("candidates.jpg", "Candidate channels at native resolution."),
        ("correlation.png", "Channel correlation (ordered by cycle and dye)."),
        ("slide_maps.png", "Whole-slide signal per channel."),
    ]:
        if (out / name).is_file():
            parts.append(_img(out / name) + f"<p class='small muted'>{caption}</p>")
    if cell:
        parts.append("<h2>Cell-based SNR</h2>" + _img(out / "cell/all_channels.png"))
    parts.append(
        "<h2>About these measurements</h2><p class='small muted'>"
        + e(r["status_scope"])
        + " The complete technical reports with parameters, per-field values and provenance are included in the "
        "results download (report.html, cell/report.html).</p>"
    )
    return (
        f"<!doctype html><html lang='en'><head><meta charset='utf-8'><title>{e(job['sample'])} · QC summary</title>"
        f"<style>{CSS}</style></head><body>" + "".join(parts) + "</body></html>"
    )
