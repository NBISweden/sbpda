from __future__ import annotations
import csv, json, os, hashlib, html, base64
from pathlib import Path
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu
from skimage.morphology import remove_small_holes
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .common import read_json, atomic_json, stage_progress, identity, environment, now, fingerprint
from .reader import describe, ImageReader, NUCLEAR, overview_level, ParallelReader
from .compat import replace
from . import screens


def save_csv(path, rows):
    pd.DataFrame(rows).to_csv(str(path) + ".tmp", index=False)
    replace(str(path) + ".tmp", path)


def inspect(config, out):
    c = read_json(config)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    stage_progress(out, "inspect", "Reading image metadata and panel identity")
    m = describe(c["input"], c.get("panel"), c.get("expected_channels"))
    m.update(
        source=identity(c["input"]),
        sample=c["sample"],
        config=c,
        signature=fingerprint(c),
        created=now(),
        environment=environment(),
    )
    atomic_json(out / "metadata.json", m)


def canvas_padding(plane):
    """Zero-valued canvas outside the scanned area, when the scan has an acquisition offset.

    Raw-like exports (e.g. Lunaphore COMET) keep a camera offset, so scanned empty glass sits well
    above zero and exact zeros are unscanned padding; Otsu over all pixels would then separate padding
    from glass instead of glass from tissue. Background-subtracted exports reach zero continuously
    (zeros are real glass); for those None is returned and the original method is unchanged.
    """
    zero = plane == 0
    nz = plane[~zero]
    if not zero.any() or nz.size == 0:
        return None
    if np.percentile(nz, 1) >= 5 and np.mean(nz <= 2) < 0.001:
        return zero
    return None


def masks(a, dapi, raw_scan=False):
    """Tissue and off-tissue masks. raw_scan: OME-TIFF acquisition export, where zeros may be padding.

    Zeros are treated as canvas padding for raw acquisition exports with an offset floor (OME-TIFF), and
    for any integer image whose all-pixel threshold falls below the most common non-zero value, i.e. where
    the threshold would only separate unscanned canvas from scanned glass.
    """
    padding = None
    if dapi is not None:
        signal = np.log1p(np.maximum(a[dapi].astype("float32"), 0))
        method = "DAPI log-Otsu"
        padding = canvas_padding(np.asarray(a[dapi])) if raw_scan else None
        if padding is not None:
            method += " over the scanned area (zero-valued canvas padding excluded)"
    else:
        signal = np.zeros(a.shape[-2:], dtype="float32")
        for plane in a:
            p = np.nanpercentile(plane, 99.5)
            if p > 0:
                signal = np.maximum(signal, np.clip(plane / p, 0, 1))
        method = "cross-channel foreground fallback; not a validated tissue mask"
    signal = ndi.gaussian_filter(signal, 2)
    if not np.isfinite(signal).all():
        raise ValueError("Non-finite pixel data in overview.")
    if np.ptp(signal) == 0:
        return np.zeros(signal.shape, bool), np.zeros(signal.shape, bool), method
    if dapi is not None and padding is None:
        plane = np.asarray(a[dapi])
        nz = plane[plane > 0]
        if nz.size and nz.size < plane.size and plane.dtype.kind in "ui":
            # If the all-pixel threshold falls below the most common non-zero value (the scanned glass),
            # it is only separating unscanned zero canvas from glass: treat zeros as padding. Exports with
            # background-subtracted glass at zero (e.g. a PhenoCycler pilot slide) put the threshold above that mode.
            mode = int(np.argmax(np.bincount(nz.ravel())))
            # The mode must be a glass class: narrow, a large share of scanned pixels, and at the low end.
            glass_share = float(np.mean(np.abs(nz.astype("float64") - mode) <= max(2, 0.25 * mode)))
            glassy = glass_share >= 0.25 and mode <= np.percentile(nz, 50)
            if glassy and threshold_otsu(signal) < np.log1p(mode):
                padding = plane == 0
                method += " over the scanned area (zero-valued canvas padding excluded)"
    scanned = signal if padding is None else signal[~padding]
    if np.ptp(scanned) == 0:
        return np.zeros(signal.shape, bool), np.zeros(signal.shape, bool), method
    mask = signal > threshold_otsu(scanned)
    if padding is not None:
        mask &= ~padding
    mask = ndi.binary_closing(mask, iterations=3)
    if padding is None:
        mask = ndi.binary_fill_holes(mask)
    else:
        # Offset-type scans (separate cores/fragments with real gaps): fill only small holes so cracks
        # and lumens are not treated as tissue. Background-subtracted exports keep the original full fill.
        mask = remove_small_holes(mask, area_threshold=max(20, int(mask.size * 0.001)))
    labels, n = ndi.label(mask)
    sizes = np.bincount(labels.ravel())
    keep = sizes >= max(20, int(mask.size * 0.0001))
    keep[0] = False
    mask = keep[labels]
    bg = ~ndi.binary_dilation(mask, iterations=8)
    if padding is not None:
        bg &= ~ndi.binary_dilation(padding, iterations=2)  # background = scanned glass, not padding
    # Ignore the canvas outer border and require actual sampled support only descriptively.
    bg[:4] = False
    bg[-4:] = False
    bg[:, :4] = False
    bg[:, -4:] = False
    return mask, bg, method


def choose_rois(mask, height, width, count, size):
    sy = height / mask.shape[0]
    sx = width / mask.shape[1]
    h = min(size, height)
    w = min(size, width)
    ry = max(1, int(h / sy))
    rx = max(1, int(w / sx))
    labels, n = ndi.label(mask)
    sizes = np.bincount(labels.ravel())
    cut = max(20, int(mask.sum() * 0.02))
    components = sorted(
        [i for i in range(1, n + 1) if sizes[i] >= cut], key=lambda i: sizes[i], reverse=True
    )[:count]
    density = np.round(ndi.uniform_filter(mask.astype(float), size=(ry, rx)), 5)
    pools = {}
    chosen = []
    counts = {i: 0 for i in components}
    for label in components:
        yy, xx = np.where(labels == label)
        valid = density[yy, xx] >= 0.85
        if not valid.any():
            valid = density[yy, xx] >= 0.4
        yy, xx = yy[valid], xx[valid]
        step = max(1, len(yy) // 4000)
        pools[label] = np.column_stack([yy[::step], xx[::step]])
    while len(chosen) < count:
        available = [i for i in components if len(pools[i])]
        if not available:
            break
        # Allocate broadly by square-root area, so a small connected tissue is not swamped.
        label = min(available, key=lambda i: (counts[i] / np.sqrt(sizes[i]), -sizes[i]))
        pool = pools[label]
        previous = [r for r in chosen if r["component"] == label]
        if not previous:
            center = np.array(ndi.center_of_mass(mask, labels, label))
            scores = -np.sum((pool - center) ** 2, axis=1)
        else:
            centers = np.array([[(r["y"] + h / 2) / sy, (r["x"] + w / 2) / sx] for r in previous])
            scores = np.min(np.sum((pool[:, None, :] - centers[None, :, :]) ** 2, axis=2), axis=1)
        k = int(np.argmax(scores))
        y, x = pool[k]
        pools[label] = np.delete(pool, k, axis=0)
        Y = max(0, min(height - h, int(y * sy - h / 2)))
        X = max(0, min(width - w, int(x * sx - w / 2)))
        if any(abs(Y - r["y"]) < h and abs(X - r["x"]) < w for r in chosen):
            continue
        yy = np.minimum(mask.shape[0] - 1, (np.arange(Y, Y + h) / sy).astype(int))
        xx = np.minimum(mask.shape[1] - 1, (np.arange(X, X + w) / sx).astype(int))
        fraction = float(mask[yy[:, None], xx].mean())
        if fraction < 0.4:
            continue
        chosen.append(
            {
                "id": f"R{len(chosen) + 1:02d}",
                "y": Y,
                "x": X,
                "height": h,
                "width": w,
                "component": int(label),
                "tissue_fraction": fraction,
            }
        )
        counts[label] += 1
    return chosen


MAX_TILED_FIELDS = 600  # image QC; reading time scales with the measured area


def region_rects(c, height, width):
    """Whole-image or drawn regions (full-resolution rectangles clipped to the image), or None (auto)."""
    if c.get("roi_mode") == "whole":
        return [{"id": "WHOLE", "label": "Whole image", "x": 0, "y": 0, "width": width, "height": height}]
    if c.get("roi_mode") == "drawn":
        out = []
        for r in c["drawn_rois"]:
            x0, y0 = min(max(0, r["x"]), width), min(max(0, r["y"]), height)
            x1, y1 = min(width, r["x"] + r["width"]), min(height, r["y"] + r["height"])
            if x1 - x0 < 32 or y1 - y0 < 32:
                raise ValueError(f"{r['id']} lies outside the image ({width} × {height} px).")
            out.append({**r, "x": x0, "y": y0, "width": x1 - x0, "height": y1 - y0})
        return out
    return None


def tile_fields(mask, height, width, regions, size, min_tissue, full_size=False):
    """Fields of `size` tiling each region on a grid anchored at its corner.

    Image QC (full_size False) clips tiles to the region, so the region is covered exactly. Cell SNR
    (full_size True) needs equal square fields: tiles keep their full size, shifted inside the image, and
    are kept when their centre lies in the region. Tiles with less than `min_tissue` tissue are skipped.
    """
    sy, sx = height / mask.shape[0], width / mask.shape[1]

    def spans(start, length):
        """Tile starts and lengths; an edge remainder under 16 px is merged into the previous tile."""
        out = [[s, min(size, start + length - s)] for s in range(start, start + length, size)]
        if len(out) > 1 and out[-1][1] < 16:
            out[-2][1] += out.pop()[1]
        return out

    fields = []
    for g in regions:
        k = 0
        for y, span_h in spans(g["y"], g["height"]):
            for x, span_w in spans(g["x"], g["width"]):
                if full_size:
                    if size > height or size > width:
                        continue
                    Y, X = min(y, height - size), min(x, width - size)
                    h = w = size
                    cy, cx = Y + size / 2, X + size / 2
                    if not (g["y"] <= cy < g["y"] + g["height"] and g["x"] <= cx < g["x"] + g["width"]):
                        continue
                else:
                    Y, X, h, w = y, x, span_h, span_w
                yy = np.minimum(mask.shape[0] - 1, (np.arange(Y, Y + h) / sy).astype(int))
                xx = np.minimum(mask.shape[1] - 1, (np.arange(X, X + w) / sx).astype(int))
                fraction = float(mask[yy[:, None], xx].mean())
                if fraction < min_tissue:
                    continue
                k += 1
                fields.append(
                    {
                        "id": f"{g['id']}-{k:03d}",
                        "group": g["id"],
                        "y": int(Y),
                        "x": int(X),
                        "height": int(h),
                        "width": int(w),
                        "tissue_fraction": fraction,
                    }
                )
    return fields


def draw_regions(ax, regions, sx, sy):
    for g in regions or []:
        ax.add_patch(
            plt.Rectangle(
                (g["x"] / sx, g["y"] / sy),
                g["width"] / sx,
                g["height"] / sy,
                fill=False,
                color="#ff5d8f",
                lw=1.8,
            )
        )
        ax.text(
            g["x"] / sx + 3, g["y"] / sy + 3, g["label"], color="#ff5d8f", fontsize=9, va="top", weight="bold"
        )


def region_map(path, display, height, width, rois, regions, title, source, channel):
    """Field map for whole-image / drawn-ROI runs: slide overview with the regions, plus one zoomed panel
    per drawn region (nuclear stain at up to ~800 px, read at native resolution when affordable) with its
    fields. Drawn ROIs are often small on a large slide, where field outlines and labels would overlap."""
    zoom = [g for g in regions if g["id"] != "WHOLE"][:6]
    n = 1 + len(zoom)
    fig, axs = plt.subplots(1, n, figsize=(6 + 4.2 * len(zoom), 8), squeeze=False)
    sy, sx = height / display.shape[0], width / display.shape[1]
    ax = axs[0, 0]
    ax.imshow(display, cmap="gray", vmin=0, vmax=max(1, float(np.percentile(display, 99.5))))
    if not zoom:  # whole image: thin field grid on the overview
        for r in rois:
            ax.add_patch(
                plt.Rectangle(
                    (r["x"] / sx, r["y"] / sy),
                    r["width"] / sx,
                    r["height"] / sy,
                    fill=False,
                    color="#f3b44e",
                    lw=0.3,
                )
            )
    draw_regions(ax, regions, sx, sy)
    ax.set_title(title, fontsize=11)
    ax.axis("off")
    for k, g in enumerate(zoom, start=1):
        ax = axs[0, k]
        step = max(1, int(np.ceil(max(g["height"], g["width"]) / 800)))
        if g["height"] * g["width"] <= 64_000_000:
            with ImageReader(source) as reader:
                crop = reader.roi(channel, g["y"], g["x"], g["height"], g["width"])[::step, ::step]
            scale = step
        else:  # very large region: crop the overview instead of reading it at full resolution
            y0, x0 = int(g["y"] / sy), int(g["x"] / sx)
            crop = display[
                y0 : int((g["y"] + g["height"]) / sy) + 1, x0 : int((g["x"] + g["width"]) / sx) + 1
            ]
            scale = sx
        ax.imshow(crop, cmap="gray", vmin=0, vmax=max(1, float(np.percentile(crop, 99.5))))
        mine = [r for r in rois if r["group"] == g["id"]]
        for r in mine:
            ax.add_patch(
                plt.Rectangle(
                    ((r["x"] - g["x"]) / scale, (r["y"] - g["y"]) / scale),
                    r["width"] / scale,
                    r["height"] / scale,
                    fill=False,
                    color="#f3b44e",
                    lw=0.8,
                )
            )
        ax.set_xlim(-0.5, g["width"] / scale - 0.5)
        ax.set_ylim(g["height"] / scale - 0.5, -0.5)
        ax.set_title(
            f"{g['label']} · {g['width']:,} × {g['height']:,} px · {len(mine)} field(s)",
            fontsize=10,
            color="#c2185b",
        )
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def overview(config, out):
    c = read_json(config)
    out = Path(out)
    m = read_json(out / "metadata.json")
    stage_progress(out, "overview", "Reading pyramid and selecting tissue fields")
    level = overview_level(m["levels"], c["overview_max_pixels"])
    n = len(m["channels"])
    tmp = out / "overview.tmp.npy"
    a = np.lib.format.open_memmap(
        tmp, mode="w+", dtype=m["dtype"], shape=(n, level["height"], level["width"])
    )
    with ImageReader(c["input"]) as reader:
        for i in range(n):
            a[i] = reader.overview(i, level["index"], level.get("downsample"))
            if i % 10 == 0 or level.get("downsample"):
                stage_progress(
                    out,
                    "overview",
                    f"{'Downsampling full-resolution' if level.get('downsample') else 'Pyramid'} channel {i + 1}/{n}",
                )
    a.flush()
    del a
    replace(tmp, out / "overview.npy")
    a = np.load(out / "overview.npy", mmap_mode="r")
    mask, bg, method = masks(a, m["dapi_index"], m.get("ome_metadata", False))
    np.savez_compressed(out / "masks.npz", tissue=mask, background=bg)
    regions = region_rects(c, m["height"], m["width"])
    if regions is None:
        rois = choose_rois(mask, m["height"], m["width"], c["roi_count"], c["roi_size"])
    else:
        # The field size only sets how the area is cut up (every tissue pixel is measured either way):
        # large slides get larger fields so the field count stays bounded.
        size = c["roi_size"]
        rois = tile_fields(mask, m["height"], m["width"], regions, size, 0.05)
        while len(rois) > MAX_TILED_FIELDS and size < 8192:
            size *= 2
            rois = tile_fields(mask, m["height"], m["width"], regions, size, 0.05)
        for g in regions:
            g["fields"] = sum(r["group"] == g["id"] for r in rois)
        empty = [g["label"] for g in regions if not g["fields"]]
        if empty:
            raise ValueError(f"No tissue found inside {', '.join(empty)}. Redraw the ROI over tissue.")
        if len(rois) > MAX_TILED_FIELDS:
            raise ValueError(
                f"The selected area needs {len(rois)} fields even at {size} px (limit {MAX_TILED_FIELDS}). "
                "Draw smaller ROIs or use automatic fields."
            )
    atomic_json(
        out / "regions.json",
        {
            "level": level,
            "mask_method": method,
            "tissue_fraction": float(mask.mean()),
            "background_fraction": float(bg.mean()),
            "rois": rois,
            "requested_rois": len(rois) if regions else c["roi_count"],
            "mode": c.get("roi_mode", "auto"),
            "groups": regions,
            "field_size": size if regions else c["roi_size"],
        },
    )
    if regions:
        region_map(
            out / "roi_map.png",
            a[m["dapi_index"] or 0],
            m["height"],
            m["width"],
            rois,
            regions,
            f"{c['sample']} | {len(rois)} native fields in the selected regions",
            c["input"],
            m["dapi_index"] or 0,
        )
        return
    fig, ax = plt.subplots(figsize=(6, 9))
    display = a[m["dapi_index"] or 0]
    cap = max(1, float(np.percentile(display, 99.5)))
    ax.imshow(display, cmap="gray", vmin=0, vmax=cap)
    sy = m["height"] / mask.shape[0]
    sx = m["width"] / mask.shape[1]
    for r in rois:
        ax.add_patch(
            plt.Rectangle(
                (r["x"] / sx, r["y"] / sy),
                r["width"] / sx,
                r["height"] / sy,
                fill=False,
                color="#f3b44e",
                lw=1 if not regions else 0.4,
            )
        )
        if not regions:
            ax.text(r["x"] / sx, r["y"] / sy, r["id"], color="#52d6dc", fontsize=8)
    draw_regions(ax, regions, sx, sy)
    ax.set_title(
        f"{c['sample']} | "
        + (
            "sampled native fields"
            if not regions
            else f"{len(rois)} native fields tiling the selected regions"
        ),
        fontsize=11,
    )
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out / "roi_map.png", dpi=130)
    plt.close(fig)


def safe_q(x, q):
    return float(np.percentile(x, q)) if x.size else None


def background_snr(signal_mean, signal_p99, background, ceiling=None, min_pixels=1024):
    """Descriptive native-image CNR, not detector/photon SNR or antibody validation."""
    b = np.asarray(background, dtype=np.float64).ravel()
    b = b[np.isfinite(b)]
    result = {
        "snr_proxy": None,
        "p99_cnr": None,
        "snr_status": "NOT ASSESSABLE",
        "snr_reason": "",
        "native_background_pixels": int(b.size),
        "native_background_mean": None,
        "native_background_std": None,
        "native_background_zero_fraction": None,
    }
    if b.size < min_pixels:
        result["snr_reason"] = "Insufficient native off-tissue pixels"
        return result
    mean = float(b.mean())
    std = float(b.std(ddof=1))
    zero = float(np.mean(b == 0))
    result.update(
        native_background_mean=mean, native_background_std=std, native_background_zero_fraction=zero
    )
    if signal_mean is None or signal_p99 is None:
        result["snr_reason"] = "No native tissue signal"
        return result
    if std <= np.finfo(float).eps * max(1, abs(mean)):
        result["snr_reason"] = "Background variance is zero or numerically negligible"
        return result
    if zero >= 0.95:
        result["snr_reason"] = "Background is at least 95% zero; masking or truncation may suppress noise"
        return result
    if ceiling is not None and np.mean(b == ceiling) >= 0.01:
        result["snr_reason"] = "Native background is clipped (at least 1%)"
        return result
    result.update(
        snr_proxy=float((signal_mean - mean) / std),
        p99_cnr=float((signal_p99 - mean) / std),
        snr_status="ESTIMATED",
        snr_reason="Descriptive background-referenced CNR; no acceptance threshold. Tissue mean depends on positive-cell abundance.",
    )
    return result


def null_threshold(null, threshold, quantile=99, min_pairs=20):
    """Effective correlation cut-off for 'unusually high'.

    null: correlations of pairs that cannot spill over (both cycles known, neither same-cycle/
    different-dye nor adjacent-cycle/same-dye). Their spread reflects co-expression, shared
    background and regional differences, so a candidate must exceed both the user threshold and
    this background level. Returns (cut-off, null percentile or None when too few null pairs).
    """
    null = np.asarray([v for v in null if np.isfinite(v)], float)
    if null.size < min_pairs:
        return threshold, None
    level = float(np.percentile(null, quantile))
    return max(threshold, level), level


def screening_checks(
    weak, ranked, pairs, eligible, signal_name, cutoff=None, null_level=None, regional=None, n_fields=None
):
    """'Potential marker loss' and 'Potential spillover / carryover' checks: review lists, not verdicts.

    weak: flagged markers; ranked: (marker, value) weakest first, for context; pairs: flagged pairs;
    eligible: number of pairs the cycle-aware screen could compare.
    """
    weakest = ", ".join(f"{m} ({v:.3g})" for m, v in ranked[:5])
    loss = {
        "name": "Potential marker loss",
        "status": f"{len(weak)} CANDIDATE{'S' if len(weak) != 1 else ''}" if weak else "NONE FLAGGED",
        "detail": (f"Weak signal: {', '.join(weak)}. " if weak else "No marker met the weak-signal rule. ")
        + (f"Weakest by {signal_name}: {weakest}. " if weakest else "")
        + (
            "Signal in only some fields (regional or sparse expression, usually biology; see Whole slide): "
            + ", ".join(f"{m} ({k}/{n_fields})" for m, k in regional)
            + ". "
            if regional
            else ""
        )
        + "Review the images: weak signal can also mean the target is absent from the sampled tissue.",
        "candidates": weak,
    }
    if eligible:
        names = ", ".join(f"{p['marker_a']} / {p['marker_b']} (r={p['correlation']:.2f})" for p in pairs[:8])
        spill = {
            "name": "Potential spillover / carryover",
            "status": f"{len(pairs)} CANDIDATE{'S' if len(pairs) != 1 else ''}" if pairs else "NONE FLAGGED",
            "detail": (f"Unusually high correlation: {names}. " if pairs else "")
            + f"{eligible} same-cycle (different dye) or adjacent-cycle (same dye) pairs compared"
            + (
                f"; flagged at r ≥ {cutoff:.2f}, above 99% of pairs that cannot spill over "
                f"(r = {null_level:.2f}). "
                if null_level is not None
                else (f"; flagged at r ≥ {cutoff:.2f}. " if cutoff is not None else ". ")
            )
            + "Co-expression can also correlate; check the images.",
            "candidates": [[p["marker_a"], p["marker_b"]] for p in pairs],
        }
    else:
        spill = {
            "name": "Potential spillover / carryover",
            "status": "NOT SCREENED",
            "detail": "No channel pair could be formed because cycle assignments are unavailable.",
            "candidates": [],
        }
    return [loss, spill]


def channel_status(p99, bg, clip, clip_threshold, weak_delta):
    reasons = []
    if clip is not None and clip >= clip_threshold:
        reasons.append("Final-image clipping above review threshold")
    if p99 is not None and bg is not None and p99 - bg <= weak_delta:
        reasons.append("Low contrast to off-tissue background; positive control required")
    return ("REVIEW" if reasons else "PASS"), reasons


def metrics(config, out):
    c = read_json(config)
    out = Path(out)
    m = read_json(out / "metadata.json")
    reg = read_json(out / "regions.json")
    a = np.load(out / "overview.npy", mmap_mode="r")
    masks_ = np.load(out / "masks.npz")
    mask = masks_["tissue"]
    bg = masks_["background"]
    rows = []
    n = len(m["channels"])
    ceiling = m["ceiling"]
    for ch in m["channels"]:
        z = a[ch["index"]]
        v = z[mask]
        b = z[bg]
        rows.append(
            {
                **ch,
                "overview_p99": safe_q(v, 99),
                # Whole-slide tissue mean from the pyramid level: a mean survives downsampling, so it can
                # stand in for the native tissue mean without the field-sampling error (±24–34 % at 6 fields).
                "slide_mean": float(v.mean()) if v.size else None,
                "background_p99": safe_q(b, 99),
                "background_mean": float(b.mean()) if len(b) else None,
            }
        )
    ov_um = m["pixel_um"] * m["height"] / a.shape[1] if m.get("pixel_um") else None
    tile = max(1, round(200 / ov_um)) if ov_um else 8
    screens.plot_slide_maps(
        out / "slide_maps.png", a, mask, m["channels"], tile, tile * ov_um if ov_um else None
    )
    background_rois = choose_rois(bg, m["height"], m["width"], 3, min(c["roi_size"], 256))
    background_values = [[] for _ in rows]
    native = []
    vectors = [[] for _ in rows]
    rng = np.random.default_rng(43)
    thumbnails = [None] * n
    many = len(reg["rois"]) > 24  # tiled whole/drawn regions: bound the per-field caches
    gallery = FieldGallery(c["input"], reg["rois"]) if many else {}
    nuclear_tiles = {}
    # Registration needs a few fields only; evenly spaced when the regions are tiled into many fields.
    nuclear_fields = {
        r["id"] for r in (reg["rois"][:: max(1, len(reg["rois"]) // 12)] if many else reg["rois"])
    }
    per_field = max(200, min(4000, 48000 // max(1, len(reg["rois"]))))  # pair-screen pixel sample
    with ImageReader(c["input"]) as reader, ParallelReader(c["input"]) as channel_reader:
        for j, r in enumerate(background_rois):
            stage_progress(out, "metrics", f"Native background field {j + 1}/{len(background_rois)}")
            yy = np.minimum(
                bg.shape[0] - 1,
                (np.arange(r["y"], r["y"] + r["height"]) * bg.shape[0] / m["height"]).astype(int),
            )
            xx = np.minimum(
                bg.shape[1] - 1,
                (np.arange(r["x"], r["x"] + r["width"]) * bg.shape[1] / m["width"]).astype(int),
            )
            bm = bg[yy[:, None], xx]
            for i in range(n):
                z = reader.roi(i, r["y"], r["x"], r["height"], r["width"])
                if not np.isfinite(z).all():
                    raise ValueError("Non-finite native background pixels; review source.")
                background_values[i].append(z[bm])
        nuclear_idx = [
            ch["index"]
            for ch in m["channels"]
            if str(ch.get("original_marker", ch["marker"])).upper() in NUCLEAR
        ]
        for j, r in enumerate(reg["rois"]):
            stage_progress(out, "metrics", f"Native field {j + 1}/{len(reg['rois'])}: {r['id']}")
            yy = np.minimum(
                mask.shape[0] - 1,
                (np.arange(r["y"], r["y"] + r["height"]) * mask.shape[0] / m["height"]).astype(int),
            )
            xx = np.minimum(
                mask.shape[1] - 1,
                (np.arange(r["x"], r["x"] + r["width"]) * mask.shape[1] / m["width"]).astype(int),
            )
            rm = mask[yy[:, None], xx]
            # Texture metrics (pair-screen high-pass sample, focus Laplacian) use the central ≤1024 px of
            # a field; intensity, p99 and clipping use every pixel. Fields up to 1024 px are unchanged.
            cy, cx = max(0, (r["height"] - 1024) // 2), max(0, (r["width"] - 1024) // 2)
            crop = (slice(cy, cy + 1024), slice(cx, cx + 1024))
            if rm[crop].sum() < min(1000, rm.sum()):  # tissue away from the centre: whole field
                crop = (slice(None), slice(None))
            rmc = rm[crop]
            ids = np.flatnonzero(rmc)
            ids = rng.choice(ids, min(per_field, len(ids)), replace=False)
            tiles = channel_reader.tiles(range(len(rows)), r["y"], r["x"], r["height"], r["width"])
            for (i, row), z in zip(enumerate(rows), tiles):
                v = z[rm]
                if z.dtype.kind == "f" and not np.isfinite(z).all():
                    raise ValueError("Non-finite native pixel values; review source.")
                fl = z[crop].astype("float32")
                hp = fl - ndi.gaussian_filter(fl, 3)
                vectors[i].append(hp.ravel()[ids])
                vc = z[crop][rmc]
                q = safe_q(v, 99)
                native.append(
                    {
                        "index": i,
                        "marker": row["marker"],
                        "roi": r["id"],
                        "p99": q,
                        "mean": float(v.mean()),
                        "n_pixels": int(v.size),
                        "clip_count": int((v == ceiling).sum()) if ceiling is not None else None,
                        "zero_fraction": float((v == 0).mean()),
                        "normalized_laplacian": float(
                            np.mean(ndi.laplace(fl)[rmc] ** 2) / (np.var(vc) + 1e-9)
                        ),
                    }
                )
                if not many:
                    step = max(1, z.shape[0] // 256)
                    gallery[(i, r["id"])] = z[::step, ::step].copy()  # for the candidate gallery
                if i in nuclear_idx and r["id"] in nuclear_fields:
                    cy, cx = max(0, (z.shape[0] - 1024) // 2), max(0, (z.shape[1] - 1024) // 2)
                    nuclear_tiles.setdefault(r["id"], []).append(z[cy : cy + 1024, cx : cx + 1024].copy())
                # First density-selected field, never the marker-brightest field.
                if j == 0:
                    thumbnails[i] = z[:: max(1, z.shape[0] // 160), :: max(1, z.shape[1] // 160)].copy()
    save_csv(out / "native_fields.csv", native if native else [{"index": None, "marker": None, "roi": None}])
    pairs = []
    for i, row in enumerate(rows):
        sub = [x for x in native if x["index"] == i]
        pixels = sum(x["n_pixels"] for x in sub)
        clip = sum(x["clip_count"] for x in sub) / pixels if pixels and ceiling is not None else None
        row["native_p99"] = float(np.median([x["p99"] for x in sub])) if sub else None
        # Brightest field: weak signal must hold everywhere, not just in most fields (a marker confined to
        # one tissue compartment, e.g. keratins in the epithelium, has a low median but strong signal).
        row["max_field_p99"] = float(max(x["p99"] for x in sub)) if sub else None
        row["native_clip_fraction"] = clip
        row["sampled_pixels"] = pixels
        native_bg = np.concatenate(background_values[i]) if background_values[i] else np.array([])
        # Compare native tissue p99 with native background p99; the pyramid background is smoothed by
        # downsampling and is used only when native off-tissue sampling is insufficient.
        row["native_background_p99"] = safe_q(native_bg, 99) if native_bg.size >= 1024 else None
        if row["native_background_p99"] is not None:
            contrast_bg, row["contrast_background"] = row["native_background_p99"], "native"
        else:
            contrast_bg, row["contrast_background"] = row["background_p99"], "overview fallback"
        status, reasons = channel_status(
            row["max_field_p99"], contrast_bg, clip, c["clip_fraction"], c["weak_signal_delta"]
        )
        row["fields_with_signal"] = (
            sum(x["p99"] - contrast_bg > c["weak_signal_delta"] for x in sub)
            if sub and contrast_bg is not None
            else None
        )
        if not sub:
            status = "NOT ASSESSABLE"
            reasons = ["No valid tissue ROIs sampled"]
        elif contrast_bg is None:
            status = "REVIEW"
            reasons.append("No off-tissue background available")
        elif row["contrast_background"] == "overview fallback":
            reasons.append(
                "Contrast screen used pyramid-resolution background (native background insufficient)"
            )
        row["contrast_margin"] = (
            row["max_field_p99"] - contrast_bg
            if row["max_field_p99"] is not None and contrast_bg is not None
            else None
        )
        if (
            status == "PASS"
            and row["fields_with_signal"] is not None
            and row["fields_with_signal"] < len(sub) / 2
            and row["contrast_margin"] is not None
            and row["contrast_margin"] <= 3 * c["weak_signal_delta"]
        ):
            # Regional markers stay PASS when their signal is strong (keratins in epithelium: p99 255);
            # signal confined to few fields AND barely above the weak threshold is a review case.
            status = "REVIEW"
            reasons.append(
                f"Weak and regional: signal in {row['fields_with_signal']} of {len(sub)} fields, at most "
                f"{row['contrast_margin']:g} units above background; check the images"
            )
        row["status"] = status
        row["reasons"] = reasons
        row["native_mean"] = sum(x["mean"] * x["n_pixels"] for x in sub) / pixels if pixels else None
        signal = row["slide_mean"] if row.get("slide_mean") is not None else row["native_mean"]
        row.update(background_snr(signal, row["native_p99"], native_bg, ceiling))
        if clip is not None and clip >= c["clip_fraction"] and row["snr_status"] == "ESTIMATED":
            row["snr_reason"] += " Tissue clipping makes intensity estimates unreliable."
    eligible = 0  # channel pairs the cycle-aware screen can compare at all
    cutoff, null_level = c["pair_correlation"], None
    null = []  # pairs that cannot spill over: background level of correlation
    eligible_r = []
    corr = None
    if native:
        arr = np.array([np.concatenate(v) for v in vectors])
        std = arr.std(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            corr = np.corrcoef(arr)
        for i in range(n):
            for j in range(i + 1, n):
                x, y = rows[i], rows[j]
                if screens.is_nuclear(x) or screens.is_nuclear(y):
                    continue  # nuclear stain in every cycle: not a spillover pair
                if screens.is_background(x) and screens.is_background(y):
                    continue  # two background images share autofluorescence; uninformative
                same = x["cycle"] is not None and x["cycle"] == y["cycle"] and x["dye"] != y["dye"]
                adj = (
                    x["cycle"] is not None
                    and y["cycle"] is not None
                    and abs(x["cycle"] - y["cycle"]) == 1
                    and x["dye"] == y["dye"]
                )
                eligible += bool(same or adj)
                v = float(corr[i, j])
                if (same or adj) and np.isfinite(v) and std[i] > 0 and std[j] > 0:
                    eligible_r.append((x["marker"], y["marker"], v))
                if (
                    not (same or adj)
                    and x["cycle"] is not None
                    and y["cycle"] is not None
                    and std[i] > 0
                    and std[j] > 0
                ):
                    null.append(v)
                if (
                    (same or adj)
                    and np.isfinite(v)
                    and v >= c["pair_correlation"]
                    and std[i] > 0
                    and std[j] > 0
                ):
                    pairs.append(
                        {
                            "marker_a": x["marker"],
                            "marker_b": y["marker"],
                            "index_a": i,
                            "index_b": j,
                            "relation": screens.pair_relation(x, y, same)
                            + (
                                " (inferred cycles)" if "inferred" in str(x.get("mapping_source", "")) else ""
                            ),
                            "highpass_correlation": v,
                            "correlation": v,
                            "status": "REVIEW",
                            "interpretation": "Similarity candidate only; coexpression/background may explain it. Not a spillover coefficient.",
                        }
                    )
    cutoff, null_level = null_threshold(null, c["pair_correlation"])
    pairs = sorted((p for p in pairs if p["correlation"] >= cutoff), key=lambda p: -p["correlation"])
    atomic_json(out / "pairs.json", pairs)
    counts = {s: sum(r["status"] == s for r in rows) for s in ["PASS", "REVIEW", "NOT ASSESSABLE"]}
    warnings = list(m["warnings"])
    if m["dapi_index"] is None:
        warnings.append("No DAPI channel found: tissue mask uses a cross-channel fallback.")
    else:
        # Backstop for a wrong tissue mask: a field whose nuclear stain does not rise above the off-tissue
        # background is probably on glass and dilutes every channel's statistics.
        drow = rows[m["dapi_index"]]
        bgp = (
            drow.get("native_background_p99")
            if drow.get("native_background_p99") is not None
            else drow.get("background_p99")
        )
        off = [
            x["roi"]
            for x in native
            if x["index"] == m["dapi_index"]
            and bgp is not None
            and x["p99"] is not None
            and x["p99"] - bgp <= c["weak_signal_delta"]
        ]
        if off:
            warnings.append(
                f"Fields without nuclear signal above background (probably off tissue): {', '.join(off)}. "
                "Check the field map; their values dilute every channel's statistics."
            )
    if not reg.get("groups") and len(reg["rois"]) < c["roi_count"]:
        warnings.append(
            f"Only {len(reg['rois'])}/{c['roi_count']} non-overlapping tissue fields could be sampled."
        )
    if reg["tissue_fraction"] < c["min_tissue_fraction"]:
        warnings.append("Tissue fraction below configured review threshold.")
    zero_bg = [r for r in rows if (r.get("native_background_zero_fraction") or 0) >= 0.95]
    if rows and len(zero_bg) >= len(rows) / 2:
        warnings.append(
            f"The glass is (almost) exactly zero in {len(zero_bg)} of {len(rows)} channels: the image was "
            "background-subtracted or thresholded at export. 'Above glass noise' (CNR) cannot be computed "
            "for these channels, and the weak-signal check compares tissue with zero."
        )
    with_cycle = sum(r["cycle"] is not None for r in rows)
    if native and eligible == 0:
        warnings.append(
            f"Spillover/carryover screen not run: {with_cycle}/{n} channels have a known cycle and no "
            "same-cycle or adjacent-cycle pair could be formed. Supply a panel CSV with a cycle column "
            "(see config/panel.example.csv) to enable it."
        )
    nuclear = {"DAPI", "HOECHST", "HOECHST33342"}
    markers = [
        r
        for r in rows
        if str(r.get("original_marker", r["marker"])).upper() not in nuclear and not screens.is_background(r)
    ]
    weak = [r["marker"] for r in markers if any(x.startswith("Low contrast") for x in r["reasons"])]
    n_fields = len(reg["rois"])
    regional = [
        (r["marker"], r["fields_with_signal"])
        for r in markers
        if r["marker"] not in weak
        and r.get("fields_with_signal") is not None
        and r["fields_with_signal"] < n_fields / 2
    ]
    ranked = sorted(
        ((r["marker"], r["contrast_margin"]) for r in markers if r.get("contrast_margin") is not None),
        key=lambda t: t[1],
    )
    checks = screening_checks(
        weak,
        ranked,
        pairs,
        eligible,
        "brightest-field p99 minus background p99",
        cutoff if native else None,
        null_level if native else None,
        regional,
        n_fields,
    )
    by_field = {}
    for x in native:
        by_field.setdefault(x["roi"], {})[x["index"]] = x["normalized_laplacian"]
    focus = (
        screens.focus_screen(
            {f: v[m["dapi_index"]] for f, v in by_field.items() if m["dapi_index"] in v},
            {f: float(np.median(list(v.values()))) for f, v in by_field.items()},
        )
        if m["dapi_index"] is not None
        else {"fields": {}, "candidates": [], "screened": False}
    )
    nuclear_names = [rows[i]["marker"] for i in nuclear_idx]
    registration = (
        screens.registration_screen(nuclear_tiles, nuclear_names, m.get("pixel_um"))
        if len(nuclear_idx) > 1 and nuclear_tiles
        else None
    )
    checks.append(screens.focus_check(focus))
    if registration is not None:  # only shown when the file has a nuclear stain in several cycles
        checks.append(screens.registration_check(registration, len(nuclear_idx)))
    overall = (
        "NOT ASSESSABLE" if not native else "REVIEW" if counts["REVIEW"] or warnings or pairs else "PASS"
    )
    if reg.get("groups"):
        # Whole image / drawn ROIs: tissue pixels of all fields of a region pooled per channel.
        group_of = {r["id"]: r["group"] for r in reg["rois"]}
        for row in rows:
            row["group_values"] = []
            for g in reg["groups"]:
                sub = [x for x in native if x["index"] == row["index"] and group_of[x["roi"]] == g["id"]]
                px = sum(x["n_pixels"] for x in sub)
                p99s = [x["p99"] for x in sub if x["p99"] is not None]
                row["group_values"].append(
                    {
                        "group": g["id"],
                        "label": g["label"],
                        "fields": len(sub),
                        "tissue_pixels": px,
                        "mean": sum(x["mean"] * x["n_pixels"] for x in sub) / px if px else None,
                        "p99_median": float(np.median(p99s)) if p99s else None,
                        "p99_max": float(max(p99s)) if p99s else None,
                        "clip_fraction": sum(x["clip_count"] for x in sub) / px
                        if px and ceiling is not None
                        else None,
                    }
                )
    result = {
        "sample": c["sample"],
        "status": overall,
        "status_scope": "Basic sampled image QC only; not antibody validation or assay acceptance.",
        "created": now(),
        "counts": counts,
        "channels": rows,
        "warnings": warnings,
        "checks": checks,
        "focus": focus,
        "registration": registration,
        "pair_screen": {
            "eligible_pairs": eligible,
            "channels_with_cycle": with_cycle,
            "null_pairs": len(null),
            "null_p99": null_level,
            "cutoff": cutoff,
        },
        "pair_count": len(pairs),
        "roi_count": len(reg["rois"]),
        "roi_mode": reg.get("mode", "auto"),
        "groups": reg.get("groups"),
        "snr_method": {
            "name": "Native background-referenced SNR proxy (CNR)",
            "formula": "(whole-slide tissue mean - pooled native background mean) / native background sample SD",
            "p99_formula": "(median native tissue field p99 - pooled background mean) / background sample SD",
            "background_rois": background_rois,
            "notes": "Tissue mean from the whole slide at pyramid resolution; background mean and SD at native resolution (noise is not preserved by downsampling). No photon calibration or shot-noise estimate. Off-tissue background excludes tissue autofluorescence. Zero-dominated or constant background is not assessable; no SNR PASS/FAIL threshold.",
        },
        "config": c,
        "coverage": {
            "overview_level": reg["level"],
            "mask_method": reg["mask_method"],
            "tissue_fraction": reg["tissue_fraction"],
            "native_sampled_fraction_of_canvas": sum(r["height"] * r["width"] for r in reg["rois"])
            / (m["height"] * m["width"]),
        },
    }
    draw_screens(
        out, rows, native, gallery, m["dapi_index"], weak, ranked, eligible_r, null, pairs, cutoff, focus
    )
    keep = [
        i for i, r in enumerate(rows) if str(r.get("original_marker", r["marker"])).upper() not in NUCLEAR
    ]
    screens.plot_correlation_heatmap(
        out / "correlation.png",
        [rows[i] for i in keep],
        corr[np.ix_(keep, keep)] if corr is not None else np.full((len(keep), len(keep)), np.nan),
        pairs,
        cutoff,
        "pixel high-pass correlation (r)",
    )
    save_csv(
        out / "channels.csv",
        [
            {k: v for k, v in r.items() if k != "group_values"}
            | {"reasons": "; ".join(r["reasons"])}
            | {
                f"{g['group']}_{key}": g[key]
                for g in r.get("group_values", [])
                for key in ("mean", "p99_median", "clip_fraction")
            }
            for r in rows
        ],
    )
    atomic_json(out / "result.json", result)
    fig, axs = plt.subplots(1, 3, figsize=(14, max(4, n * 0.21)), gridspec_kw={"width_ratios": [2, 1, 1.4]})
    ys = np.arange(n)
    axs[0].barh(
        ys,
        [r["native_p99"] or 0 for r in rows],
        color=["#c08031" if r["status"] == "REVIEW" else "#286b7c" for r in rows],
    )
    axs[0].set_yticks(ys, [r["marker"] for r in rows], fontsize=7)
    axs[0].invert_yaxis()
    axs[0].set_xlabel("Median native-field p99")
    axs[0].set_title("All channels • sampled intensity")
    axs[1].barh(ys, [100 * (r["native_clip_fraction"] or 0) for r in rows], color="#c08031")
    axs[1].axvline(100 * c["clip_fraction"], color="gray", ls="--")
    axs[1].set_yticks(ys, [])
    axs[1].invert_yaxis()
    axs[1].set_xlabel("Final ceiling pixels (%)")
    axs[1].set_title("Clipping screen")
    axs[2].barh(ys, [r["snr_proxy"] if r["snr_proxy"] is not None else 0 for r in rows], color="#286b7c")
    axs[2].set_yticks(ys, [])
    axs[2].invert_yaxis()
    axs[2].set_xscale("symlog", linthresh=1)
    axs[2].set_xlabel("Above glass noise (×, symlog)")
    axs[2].set_title("Above glass noise · no pass mark")
    for y, row in zip(ys, rows):
        if row["snr_proxy"] is None:
            axs[2].text(0, y, "N/A", fontsize=6, va="center", color="#777777")
    fig.tight_layout()
    fig.savefig(out / "all_channels.png", dpi=145)
    plt.close(fig)
    cols = 7
    nr = int(np.ceil(n / cols))
    fig, axs = plt.subplots(nr, cols, figsize=(14, max(3, nr * 2.15)), squeeze=False)
    for i, ax in enumerate(axs.flat):
        ax.axis("off")
        if i < n:
            z = thumbnails[i]
            if z is not None:
                ax.imshow(z, cmap="gray", vmin=0, vmax=max(1, float(np.percentile(z, 99.5))))
            ax.set_title(rows[i]["marker"], fontsize=8)
    fig.suptitle("First sampled field • independent channel scales • morphology review only", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out / "channel_montage.jpg", dpi=130)
    plt.close(fig)


class FieldGallery(dict):
    """Candidate-gallery tiles read on demand: with hundreds of tiled fields, keeping a thumbnail of every
    channel and field in memory is not affordable; the gallery needs a few dozen."""

    def __init__(self, path, rois):
        super().__init__()
        self.path, self.rois = path, {r["id"]: r for r in rois}

    def __missing__(self, key):
        i, f = key
        r = self.rois[f]
        with ImageReader(self.path) as reader:
            z = reader.roi(i, r["y"], r["x"], r["height"], r["width"])
        self[key] = z[:: max(1, z.shape[0] // 256), :: max(1, z.shape[1] // 256)].copy()
        return self[key]

    def get(self, key, default=None):
        try:
            return self[key]
        except KeyError:
            return default


def draw_screens(
    out, rows, native, gallery, dapi_index, weak, ranked, eligible_r, null, pairs, cutoff, focus
):
    """screening.png (overview) and candidates.jpg (image gallery) for the basic QC."""
    screens.plot_screening(
        out / "screening.png",
        ranked,
        weak,
        "brightest-field p99 − background p99 (stored units)",
        eligible_r,
        null,
        pairs,
        cutoff if eligible_r else None,
        focus,
    )
    p99 = {(x["index"], x["roi"]): x["p99"] or 0 for x in native}
    fields = sorted({x["roi"] for x in native})
    index = {r["marker"]: i for i, r in enumerate(rows)}
    weak_items = []
    for name in weak[:6]:
        i = index[name]
        f = max(fields, key=lambda f: p99.get((i, f), 0))  # the brightest field: is even that weak?
        d = gallery.get((dapi_index, f)) if dapi_index is not None else None
        weak_items.append(
            (name, gallery[(i, f)], d if d is not None else gallery[(i, f)], f, f"p99 {p99[(i, f)]:.0f}")
        )
    pair_items = []
    for pr in pairs[:6]:
        a, b = pr["index_a"], pr["index_b"]
        top_a = max(p99.get((a, f), 0) for f in fields) or 1
        top_b = max(p99.get((b, f), 0) for f in fields) or 1
        f = max(fields, key=lambda f: min(p99.get((a, f), 0) / top_a, p99.get((b, f), 0) / top_b))
        pair_items.append(
            (pr["marker_a"], pr["marker_b"], gallery[(a, f)], gallery[(b, f)], pr["correlation"], f)
        )
    screens.plot_candidates(out / "candidates.jpg", weak_items, pair_items)


def report(config, out):
    out = Path(out)
    stage_progress(out, "report", "Building portable report and provenance manifest")
    r = read_json(out / "result.json")
    m = read_json(out / "metadata.json")
    reg = read_json(out / "regions.json")
    pairs = read_json(out / "pairs.json")
    e = html.escape

    def image(name):
        return (
            '<img src="data:image/'
            + ("png" if name.endswith("png") else "jpeg")
            + ";base64,"
            + base64.b64encode((out / name).read_bytes()).decode()
            + '">'
        )

    sections = [
        f"<h1>{e(r['sample'])}</h1><p>PhenoCycler QC · {e(r['created'][:10])} · <b>{r['status']}</b></p>",
        f"<p>{e(r['status_scope'])}</p>",
        f"<p>{len(r['channels'])} channels · {r['roi_count']} native fields · {100 * r['coverage']['tissue_fraction']:.1f}% overview tissue support.</p>",
    ]
    sections += ['<p class="warning">' + e(w) + "</p>" for w in r["warnings"]]
    sections += [
        "<h2>Channel overview</h2>",
        image("all_channels.png"),
        "<p>Intensity is not comparable between different antibodies. Clipping is the stored integer ceiling, not necessarily camera saturation. PASS means no configured basic-QC trigger, not validated staining.</p>",
        "<h2>Sampling coverage</h2>",
        image("roi_map.png"),
        "<p>Regions are geometric components, not automatic tissue diagnoses. Native fields are density-selected with deterministic spatial coverage; the complete slide is screened at pyramid resolution.</p>",
        "<h2>Channel review</h2>",
        "<table><tr><th>Channel</th><th>Status</th><th>Native p99</th><th>Clipping</th><th>Above glass noise (CNR)</th><th>p99 CNR</th><th>Evidence</th></tr>",
    ]
    for ch in r["channels"]:
        intensity = "N/A" if ch["native_p99"] is None else f"{ch['native_p99']:.1f}"
        clip = "N/A" if ch["native_clip_fraction"] is None else f"{100 * ch['native_clip_fraction']:.2f}%"
        sections.append(
            f"<tr><td>{e(ch['marker'])}</td><td>{ch['status']}</td><td>{intensity}</td><td>{clip}</td><td>{format(ch['snr_proxy'], '.1f') + '×' if ch.get('snr_proxy') is not None else 'N/A'}</td><td>{format(ch['p99_cnr'], '.2f') if ch.get('p99_cnr') is not None else 'N/A'}</td><td>{e(ch.get('snr_reason', ''))}<br>{e('; '.join(ch['reasons']) or 'No configured basic-QC trigger')}</td></tr>"
        )
    sections += [
        "</table>",
        "<h2>SNR estimation</h2>",
        "<p><b>Above glass noise</b> tells how far the average tissue signal rises above the empty glass, counted in units of the glass noise. Rough visibility guide (Rose criterion): below 3× the tissue blends into the background, 3–5× is faint, above 5× is clearly visible. It is not a pass mark: autofluorescence also rises above glass. Formally, this contrast-to-noise ratio (CNR) = (whole-slide tissue mean − native off-tissue mean) / native off-tissue sample standard deviation. The tissue mean covers all detected tissue at pyramid resolution (a mean is preserved by downsampling); the background mean and noise SD are measured at native resolution. p99 CNR uses the median native field p99 instead. These descriptive measures are not calibrated detector SNR, do not measure tissue autofluorescence, and have no universal acceptance cutoff. Zero-dominated, constant, clipped or insufficient background is N/A. Tissue clipping and positive-cell abundance affect interpretation.</p>",
        "<pre>" + e(json.dumps(r.get("snr_method", {}), indent=2)) + "</pre>",
        "<h2>Screening checks</h2>",
        image("screening.png"),
        image("candidates.jpg"),
        image("correlation.png"),
        "<h2>Whole-slide signal</h2>",
        image("slide_maps.png"),
    ]
    for check in r["checks"]:
        sections.append(f"<p><b>{e(check['name'])} — {check['status']}.</b> {e(check['detail'])}</p>")
    sections += ["<h2>Potential spillover / carryover (pair screen)</h2>"]
    screened = r.get("pair_screen", {}).get("eligible_pairs")
    if screened == 0:
        sections.append(
            "<p><b>Screen not run:</b> no channel pair could be formed because cycle assignments are "
            "unavailable. Supply a panel CSV with a cycle column. Zero candidates here says nothing about "
            "spillover.</p>"
        )
    elif not pairs:
        sections.append(
            "<p>No mapped pair crossed the configured screening threshold. This does not rule out spillover.</p>"
        )
    for p in pairs[:40]:
        sections.append(
            f"<p>{e(p['marker_a'])} / {e(p['marker_b'])}: r={p['highpass_correlation']:.3f}; {e(p['relation'])}. Screening candidate only.</p>"
        )
    sections += [
        "<h2>Illustrative native channel montage</h2>",
        image("channel_montage.jpg"),
        "<h2>Parameters and provenance</h2>",
        "<pre>"
        + e(
            json.dumps(
                {
                    "config": r["config"],
                    "source": m["source"],
                    "signature": m["signature"],
                    "environment": m["environment"],
                },
                indent=2,
            )
        )
        + "</pre>",
    ]
    css = "body{font:15px/1.6 system-ui;max-width:1100px;margin:36px auto;padding:0 24px;color:#243c45}h1,h2{color:#165469}img{max-width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:13px}td,th{padding:8px;border-bottom:1px solid #ddd;text-align:left}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f3f6f7;padding:16px;font-size:11px}.warning{background:#fff3d8;padding:12px}"
    content = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>'
        + e(r["sample"])
        + " · QC report</title><style>"
        + css
        + "</style></head><body>"
        + "".join(sections)
        + "</body></html>"
    )
    (out / "report.tmp.html").write_text(content, encoding="utf-8")
    replace(out / "report.tmp.html", out / "report.html")
    files = [
        "metadata.json",
        "regions.json",
        "channels.csv",
        "native_fields.csv",
        "pairs.json",
        "result.json",
        "all_channels.png",
        "roi_map.png",
        "channel_montage.jpg",
        "screening.png",
        "candidates.jpg",
        "correlation.png",
        "slide_maps.png",
        "report.html",
    ]
    manifest = {f: hashlib.sha256((out / f).read_bytes()).hexdigest() for f in files}
    atomic_json(out / "manifest.json", {"created": now(), "sha256": manifest})
