from __future__ import annotations
import time
import csv, json, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np, tifffile, zarr


NUCLEAR = {"DAPI", "HOECHST", "HOECHST33342"}
TIME_TO_MS = {"ms": 1.0, "s": 1000.0, "µs": 0.001, "us": 0.001, "ns": 1e-6}
LENGTH_TO_UM = {"µm": 1.0, "um": 1.0, "nm": 0.001, "mm": 1000.0}


def ome_channels(xml, n):
    """Channel names, exposures, pixel size and significant bits from OME-XML (e.g. Lunaphore COMET).

    Returns None unless the first Image describes exactly n channels, so a mismatched or multi-image
    file never gets names assigned by position.
    """
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return None
    ns = root.tag.split("}")[0] + "}" if root.tag.startswith("{") else ""
    pixels = root.find(f"{ns}Image/{ns}Pixels")
    if pixels is None:
        return None
    chans = pixels.findall(f"{ns}Channel")
    if len(chans) != n:
        return None
    exposure = {}
    for plane in pixels.findall(f"{ns}Plane"):
        try:
            c = int(plane.get("TheC"))
            exposure[c] = float(plane.get("ExposureTime")) * TIME_TO_MS[plane.get("ExposureTimeUnit", "s")]
        except (TypeError, ValueError, KeyError):
            pass
    try:
        pixel_um = float(pixels.get("PhysicalSizeX")) * LENGTH_TO_UM[pixels.get("PhysicalSizeXUnit", "µm")]
    except (TypeError, ValueError, KeyError):
        pixel_um = None
    try:
        bits = int(pixels.get("SignificantBits"))
    except (TypeError, ValueError):
        bits = None
    return {
        "names": [c.get("Name") or f"Channel {i + 1}" for i, c in enumerate(chans)],
        "exposure_ms": [exposure.get(i) for i in range(n)],
        "pixel_um": pixel_um,
        "significant_bits": bits,
    }


DYE_ORDER = {"ATTO550": 1, "AF750": 2, "CY5": 3}  # PhenoCycler-Fusion channel order within a cycle


def infer_cycles(channels):
    """Cycle numbers from channel order when no scan profile or panel gives them.

    PhenoCycler QPTIFFs list channels cycle by cycle, each cycle in the fixed order ATTO550, AF750, CY5,
    so a dye that does not come later than the previous one starts a new cycle. Only used when every
    non-nuclear channel has one of these dyes. Blind spots: two consecutive cycles whose dyes still
    ascend (e.g. ATTO550 only, then AF750 only) merge, and blank cycles shift the numbering.
    Verified against a curated 69-marker PhenoCycler panel (69/69 channels).
    """
    markers = [c for c in channels if c["dye"] != "DAPI" and str(c["marker"]).upper() not in NUCLEAR]
    if len(markers) < 2 or any(c["dye"] not in DYE_ORDER for c in markers):
        return False
    cycle, last = 0, None
    for c in markers:
        rank = DYE_ORDER[c["dye"]]
        if last is None or rank <= last:
            cycle += 1
        last = rank
        c["cycle"] = cycle
        c["mapping_source"] = "cycle inferred from channel order"
    return True


def overview_level(levels, budget):
    """Overview source: the lowest stored level that fits the pixel budget, preferring >=512 px on the
    long axis. Files without a fitting level (e.g. non-pyramidal cut-outs exported from QuPath) get a
    synthetic level computed from the base image by block averaging with the smallest integer factor
    that fits; a mean is preserved by averaging, like a stored pyramid level."""
    choices = [l for l in levels if l["height"] * l["width"] <= budget]
    if choices:
        useful = [l for l in choices if max(l["height"], l["width"]) >= 512]
        return (useful or choices)[-1]
    h, w = levels[0]["height"], levels[0]["width"]
    f = 2
    while -(-h // f) * -(-w // f) > budget:
        f += 1
    return {"index": 0, "height": -(-h // f), "width": -(-w // f), "downsample": f}


def open_tiff(path):
    """Open without tifffile's OME series parser.

    For large multi-channel OME-TIFFs on network storage the OME parser visits every IFD of every
    pyramid level (138 s for a 357 GB, 66-channel COMET file over SMB versus 40 s for the generic
    parser). The generic series has the same channel pages and pyramid levels; OME-XML is read from
    the first page separately (ome_xml).
    """
    return tifffile.TiffFile(path, is_ome=False)


def ome_xml(t):
    text = getattr(t.pages[0], "description", "") or ""
    return text if "<OME" in text[:5000] else None


def comet_channels(xml, n):
    """Cycle, fluorescence channel and signal type per channel from Lunaphore COMET PrivateFields.

    Both layouts seen so far are handled: software 1.5 (ChannelPriv/@ChannelID, CyclePriv/@ID
    "CyclePriv:k") and 1.4 (ChannelPriv/@ID "Channel:i", CyclePriv/@ID "k"). Returns None unless every
    one of the n channels is mapped.
    """
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return None
    ns = root.tag.split("}")[0] + "}" if root.tag.startswith("{") else ""
    key = lambda v: str(v).split(":")[-1]
    cycles = {key(c.get("ID")): (k, c) for k, c in enumerate(root.iter(f"{ns}CyclePriv"))}
    out = [None] * n
    for e in root.iter(f"{ns}ChannelPriv"):
        ch = e.get("ChannelID") or e.get("ID")
        try:
            i = int(key(ch))
        except (TypeError, ValueError):
            continue
        k, cyc = cycles.get(key(e.get("CyclePrivID")), (None, None))
        if 0 <= i < n and cyc is not None:
            out[i] = {
                "cycle": k,
                "dye": str(e.get("FluorescenceChannel") or "UNKNOWN").replace(" ", "").upper(),
                "signal_type": cyc.get("SignalType") or "Unknown",
                "cycle_type": cyc.get("Type"),
                "cycle_name": cyc.get("Name"),
            }
    return out if all(out) else None


def describe(path, panel=None, expected=None):
    warnings = []
    channels = []
    with open_tiff(path) as t:
        series = t.series[0]
        pages = series.pages
        if series.axes not in {"CYX", "IYX", "QYX", "YX"} or any(len(p.shape) != 2 for p in pages):
            raise ValueError(
                f"Unsupported axes {series.axes}; v1 requires grayscale planar channel pages, not RGB/Z/time stacks."
            )
        if len(pages) > 500:
            raise ValueError("More than 500 pages: choose a channel-only image.")
        levels = [
            {"index": i, "shape": list(l.shape), "height": int(l.shape[-2]), "width": int(l.shape[-1])}
            for i, l in enumerate(series.levels)
        ]
        for i, p in enumerate(pages):
            raw = {}
            scan = {}
            try:
                # Pyramid/OME pages after the first may be TiffFrame objects without a description.
                root = ET.fromstring(getattr(p, "description", "") or "")
                raw = {x.tag.split("}")[-1]: x.text for x in root if len(x) == 0}
                scan = json.loads(raw.get("ScanProfile") or "{}")
            except (ET.ParseError, ValueError):
                pass
            # Unnamed channels (e.g. Opal/PhenoImager exports) are labelled by their dye, not by position.
            marker = raw.get("Biomarker") or (raw.get("Name") or "").strip() or f"Channel {i + 1}"
            dye = (raw.get("Name") or "UNKNOWN").replace(" ", "").upper()
            matches = []
            for cyc, w in enumerate(scan.get("wells", [])):
                for item in w.get("items", []):
                    if (
                        item.get("markerName") == marker
                        and item.get("channel", "").replace(" ", "").upper() == dye
                    ):
                        matches.append((cyc, item))
            match = matches[0] if len(matches) == 1 else None
            try:
                exp = float(raw.get("ExposureTime", "")) / 1000
            except (ValueError, TypeError):
                exp = None
            channels.append(
                {
                    "index": i,
                    "marker": marker,
                    "original_marker": marker,
                    "dye": dye,
                    "cycle": match[0] if match else None,
                    "barcode": match[1].get("barcode") if match else None,
                    "exposure_ms": exp,
                    "mapping_source": "embedded panel (unique name+dye)" if match else "image metadata only",
                }
            )
        dtype = np.dtype(pages[0].dtype)
        if dtype.kind not in "uif":
            raise ValueError(f"Unsupported pixel type: {dtype}")
        ceiling = int(np.iinfo(dtype).max) if dtype.kind in "ui" else None
        ceiling_source = "stored dtype maximum" if ceiling is not None else None
        xml = ome_xml(t)
        ome = ome_channels(xml, len(channels)) if xml else None
        if ome:
            # Positional names from OME-XML; repeated names (e.g. one DAPI per COMET cycle) get a suffix.
            seen = {}
            for ch, name, exp in zip(channels, ome["names"], ome["exposure_ms"]):
                seen[name] = seen.get(name, 0) + 1
                ch.update(
                    marker=name if seen[name] == 1 else f"{name} ({seen[name]})",
                    original_marker=name,
                    exposure_ms=exp,
                    mapping_source="OME-XML channel name",
                )
            comet = comet_channels(xml, len(channels))
            for ch, info in zip(channels, comet or []):
                ch.update(info, mapping_source="COMET metadata: cycle, fluorescence channel, signal type")
            bits = ome["significant_bits"]
            if ceiling is not None and bits and bits < dtype.itemsize * 8:
                ceiling, ceiling_source = 2**bits - 1, f"OME SignificantBits={bits}"
        pixel_um = ome["pixel_um"] if ome else None
        if pixel_um is None:
            try:
                rr = pages[0].tags["XResolution"].value
                unit = int(pages[0].tags["ResolutionUnit"].value)
                if unit in (2, 3):
                    pixel_um = (25400 if unit == 2 else 10000) / (rr[0] / rr[1])
            except (KeyError, ZeroDivisionError):
                pass
        desc = {
            "shape": list(series.shape),
            "axes": series.axes,
            "dtype": str(dtype),
            "ceiling": ceiling,
            "ceiling_source": ceiling_source,
            "ome_metadata": bool(ome),
            "channels": channels,
            "levels": levels,
            "pixel_um": pixel_um,
            "height": levels[0]["height"],
            "width": levels[0]["width"],
        }
    if panel:
        with open(panel, newline="", encoding="utf-8-sig") as f:
            overrides = list(csv.DictReader(f))
        from .review import key as name_key

        seen, unmatched = set(), []
        for row in overrides:
            if (row.get("index") or "").strip():
                try:
                    i = int(row["index"])
                except ValueError:
                    raise ValueError("Panel CSV index must be a zero-based whole number.")
            elif (row.get("marker") or row.get("Biomarker") or "").strip():
                # Rows without an index (pasted panel tables) are matched to the file's marker names.
                wanted = name_key(row.get("marker") or row.get("Biomarker"))
                i = next(
                    (
                        c["index"]
                        for c in channels
                        if c["index"] not in seen and name_key(c["marker"]) == wanted
                    ),
                    None,
                )
                if i is None:
                    unmatched.append((row.get("marker") or row.get("Biomarker")).strip())
                    continue
            else:
                raise ValueError("Panel CSV needs a zero-based index column or a marker column.")
            if i in seen or not 0 <= i < len(channels):
                raise ValueError("Panel CSV has duplicate or out-of-range channel index.")
            seen.add(i)
            ch = channels[i]
            for key, aliases in {
                "marker": ["marker", "Biomarker"],
                "dye": ["dye", "channel"],
                "barcode": ["barcode"],
                "cycle": ["cycle"],
                "exposure_ms": ["exposure_ms"],
                "concentration": ["concentration"],
                "rrid": ["rrid"],
                "catalog": ["catalog"],
            }.items():
                v = next((row[k] for k in aliases if row.get(k)), None)
                if v is not None:
                    ch[key] = int(v) if key == "cycle" else float(v) if key == "exposure_ms" else v
            ch["mapping_source"] = "explicit panel CSV"
        if unmatched:
            warnings.append(
                f"{len(unmatched)} panel row(s) did not match a marker name in the image and were ignored: "
                + ", ".join(unmatched[:12])
                + ("…" if len(unmatched) > 12 else "")
                + "."
            )
    if expected is not None and len(channels) != expected:
        raise ValueError(f"Expected {expected} channels; image contains {len(channels)}.")
    stains = [
        c for c in channels if c["dye"] not in NUCLEAR and c["dye"] not in {"SAMPLEAF", "AUTOFLUORESCENCE"}
    ]
    if (
        stains
        and all(c["cycle"] is None for c in channels)
        and all(c["dye"].startswith("OPAL") for c in stains)
    ):
        # Opal / PhenoImager: one multispectral acquisition, so every channel shares a "cycle" and the pair
        # screen looks for unmixing crosstalk and autofluorescence-dominated markers.
        for c in channels:
            if c["dye"] not in NUCLEAR:
                c["cycle"] = 1
                c["mapping_source"] = "single multispectral acquisition (Opal)"
    elif all(c["cycle"] is None for c in channels) and infer_cycles(channels):
        warnings.append(
            "Cycles were inferred from channel order (ATTO550 → AF750 → CY5 within each cycle); no scan "
            "profile or panel cycle column was available. Pair screening uses these inferred cycles. "
            "Supply a panel CSV with cycles if the run had blank cycles or single-dye cycles."
        )
    from .screens import BACKGROUND_NAMES

    stains = [c for c in channels if c["marker"].upper() not in NUCLEAR and c.get("signal_type") is None]
    if stains and all(str(c["marker"]).replace(" ", "").upper() in BACKGROUND_NAMES for c in stains):
        # Every channel is named after a filter (e.g. DAPI / FITC / Cy5 exports): these are the stains,
        # not autofluorescence references as in COMET files that also carry marker names.
        for c in stains:
            c["signal_type"] = "Signal"
    names = [x["marker"] for x in channels]
    duplicates = sorted({n for n in names if names.count(n) > 1})
    if duplicates:
        warnings.append(
            "Duplicate marker labels: "
            + ", ".join(duplicates)
            + ". Review barcode/channel mapping; no automatic correction applied."
        )
    if any(c["dye"] == "UNKNOWN" for c in channels):
        warnings.append("Some dye metadata is unavailable; cycle-aware pair classification is incomplete.")
    desc["warnings"] = warnings
    desc["dapi_index"] = next(
        (c["index"] for c in channels if c["marker"].upper() in NUCLEAR),
        next((c["index"] for c in channels if c["dye"] in NUCLEAR), None),  # unnamed channel with a DAPI dye
    )
    return desc


class ImageReader:
    def __init__(self, path):
        self.path = path
        self.t = open_tiff(path)
        self.store = None

    def reopen(self):
        """Fresh file handle after a transient read error on network storage."""
        try:
            if self.store is not None:
                self.store.close()
            self.t.close()
        except OSError:
            pass
        self.t, self.store = open_tiff(self.path), None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        if self.store is not None:
            self.store.close()
        self.t.close()

    def overview(self, index, level, downsample=None):
        if downsample:
            return self.block_mean(index, int(downsample))
        l = self.t.series[0].levels[level]
        if len(l.pages) == len(self.t.series[0].pages):
            return l.pages[index].asarray(maxworkers=2)
        raise ValueError(
            "Pyramid channel layout differs from base image; refusing ambiguous channel mapping."
        )

    def block_mean(self, index, f):
        """Base image reduced by f x f block means (edge blocks average the pixels they have), read in
        horizontal strips so memory stays bounded for large images."""
        base = self.t.series[0].levels[0]
        h, w = int(base.shape[-2]), int(base.shape[-1])
        dtype = np.dtype(base.dtype)
        cols = np.arange(0, w, f)
        col_n = np.diff(np.r_[cols, w])
        out = np.empty((-(-h // f), len(cols)), dtype=dtype)
        step = f * max(1, 2048 // f)
        for y in range(0, h, step):
            strip = self.roi(index, y, 0, min(step, h - y), w).astype(np.float64)
            rows = np.arange(0, strip.shape[0], f)
            row_n = np.diff(np.r_[rows, strip.shape[0]])
            sums = np.add.reduceat(np.add.reduceat(strip, rows, axis=0), cols, axis=1)
            means = sums / row_n[:, None] / col_n[None, :]
            if dtype.kind in "ui":
                means = np.clip(np.rint(means), np.iinfo(dtype).min, np.iinfo(dtype).max)
            out[y // f : y // f + len(rows)] = means.astype(dtype)
        return out

    def roi(self, index, y, x, h, w, retries=3):
        # SMB shares occasionally return EIO for a read that succeeds moments later (seen on the
        # 64 GB QPTIFF over VPN): reopen and retry before giving up.
        for attempt in range(retries + 1):
            try:
                if self.store is None:
                    self.store = self.t.series[0].aszarr()
                    self.z = zarr.open(self.store, mode="r")
                    if isinstance(self.z, zarr.hierarchy.Group):
                        self.z = self.z["0"]
                return np.asarray(
                    self.z[y : y + h, x : x + w] if self.z.ndim == 2 else self.z[index, y : y + h, x : x + w]
                )
            except OSError:
                if attempt == retries:
                    raise
                time.sleep(2 * (attempt + 1))
                self.reopen()


class ParallelReader:
    """Several channels of one region read concurrently, yielded in channel order.

    Reads from network shares are latency-bound: on the SMB share, 12 channels of a 2048-px field took
    21 s one after another and 4.4–6.9 s with 8–4 threads. Each thread keeps its own file handle; at most
    2 × workers arrays are in memory at once.
    """

    def __init__(self, path, workers=6):
        import threading
        from concurrent.futures import ThreadPoolExecutor

        self.path, self.workers = path, workers
        self.local, self.readers = threading.local(), []
        self.pool = ThreadPoolExecutor(workers)

    def _read(self, i, y, x, h, w):
        if not hasattr(self.local, "reader"):
            self.local.reader = ImageReader(self.path)
            self.readers.append(self.local.reader)
        return self.local.reader.roi(i, y, x, h, w)

    def tiles(self, indices, y, x, h, w):
        from collections import deque

        pending, it = deque(), iter(indices)
        for i in it:
            pending.append(self.pool.submit(self._read, i, y, x, h, w))
            if len(pending) >= 2 * self.workers:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.pool.shutdown(wait=True)
        for r in self.readers:
            r.__exit__()
