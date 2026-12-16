"""Review screens shared by basic QC and cell SNR: focus, registration, and the screening figures.

These list candidates for visual review; none of them is an acceptance test.
"""

from __future__ import annotations
import numpy as np
from scipy import ndimage as ndi
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

FOCUS_RATIO = 0.5  # candidate below half the median field sharpness, if the other channels agree
FOCUS_SEVERE = 0.35  # candidate on DAPI alone (clear defocus even when other channels are AF-dominated)
# Channels named after a filter/fluorophore are background (autofluorescence) acquisitions, e.g. COMET
BACKGROUND_NAMES = {"TRITC", "CY5", "CY3", "CY7", "FITC", "AF488", "AF555", "AF647", "AF750", "ATTO550"}
BACKGROUND_DYES = {
    "SAMPLEAF",
    "AUTOFLUORESCENCE",
    "AF",
}  # sample autofluorescence channels (Opal/PhenoImager)


def spearman_matrix(table):
    """Spearman correlation matrix of the columns of a DataFrame/2-D array, always square.

    scipy returns a scalar when given exactly two columns, so build that case explicitly.
    """
    from scipy.stats import spearmanr

    a = np.asarray(table, dtype=float)
    n = a.shape[1] if a.ndim == 2 else 1
    if n == 1:
        return np.ones((1, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = spearmanr(a).statistic
    if np.ndim(r) == 0:
        return np.array([[1.0, float(r)], [float(r), 1.0]])
    return np.asarray(r, dtype=float)


def is_background(channel):
    """Background/autofluorescence acquisitions: named after a filter, or marked non-signal by COMET."""
    if channel.get("signal_type") in ("Background", "Unknown"):
        return True
    if channel.get("signal_type") == "Signal":
        return False
    if str(channel.get("dye", "")).replace(" ", "").upper() in BACKGROUND_DYES:
        return True
    return (
        str(channel.get("original_marker", channel.get("marker", ""))).replace(" ", "").upper()
        in BACKGROUND_NAMES
    )


def is_nuclear(channel):
    return str(channel.get("original_marker", channel.get("marker", ""))).upper() in {
        "DAPI",
        "HOECHST",
        "HOECHST33342",
    }


def pair_relation(x, y, same):
    """Why a pair can spill over; COMET elution images make carryover explicit."""
    if same:
        return "same-cycle cross-channel"
    if is_background(x) != is_background(y):
        return "marker vs next-cycle background (residual after elution)"
    return "adjacent-cycle same-dye"


AMBER, TEAL, GREY, RED = "#c08031", "#286b7c", "#b9c4c7", "#b5452f"


def sharpness(tile):
    """Normalised Laplacian energy: high-frequency content relative to contrast."""
    f = np.asarray(tile, dtype="float32")
    return float(np.mean(ndi.laplace(f) ** 2) / (np.var(f) + 1e-9))


def focus_screen(dapi, channels=None):
    """dapi: {field: DAPI sharpness}; channels: {field: median sharpness over all channels}.

    A field is a candidate when its DAPI sharpness is below FOCUS_SEVERE of the median field, or below
    FOCUS_RATIO with the all-channel median (if given) also below FOCUS_RATIO. Sharpness depends on tissue too (dense nuclei vs stroma; empty noisy
    fields score high), so requiring agreement across channels limits tissue-driven flags.
    """
    if len(dapi) < 3:
        return {"fields": {}, "candidates": [], "screened": False}
    med = float(np.median(list(dapi.values()))) or 1e-9
    cmed = float(np.median(list(channels.values()))) if channels else None
    fields, candidates = {}, []
    for f, v in dapi.items():
        rel = v / med
        crel = channels[f] / (cmed or 1e-9) if channels else None
        fields[f] = {"dapi_relative": rel, "channels_relative": crel}
        if rel < FOCUS_SEVERE or (rel < FOCUS_RATIO and (crel is None or crel < FOCUS_RATIO)):
            candidates.append(f)
    return {"fields": fields, "candidates": candidates, "screened": True}


def _ncc(a, b):
    a = a - a.mean()
    b = b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d else 0.0


def registration_screen(tiles, names, pixel_um=None):
    """tiles: {field: [nuclear-stain tile per cycle]}; names: label per cycle.

    Each later cycle is aligned to the first by phase correlation on high-passed tiles. A shift counts
    only if applying it improves the correlation (otherwise the estimate is a false match, e.g. on blurred
    or damaged areas). Candidates: shift above 1 µm (3 px when the pixel size is unknown).
    """
    from skimage.registration import phase_cross_correlation

    limit_px = 1.0 / pixel_um if pixel_um else 3.0
    rows, candidates = [], []
    hp = lambda z: (lambda f: f - ndi.gaussian_filter(f, 8))(np.asarray(z, dtype="float32"))
    for field, stack in tiles.items():
        ref = hp(stack[0])
        for name, tile in zip(names[1:], stack[1:]):
            mov = hp(tile)
            shift, _, _ = phase_cross_correlation(ref, mov, upsample_factor=10)
            before, after = _ncc(ref, mov), _ncc(ref, ndi.shift(mov, shift, order=1))
            dist = float(np.hypot(*shift)) if after > before + 0.05 else 0.0
            row = {"field": field, "cycle": name, "shift_px": dist, "ncc_zero_shift": before}
            rows.append(row)
            if dist > limit_px:
                candidates.append(row)
    return {"rows": rows, "candidates": candidates, "limit_px": limit_px}


def focus_check(focus):
    if not focus["screened"]:
        return {
            "name": "Potential focus problems",
            "status": "NOT SCREENED",
            "detail": "Needs at least 3 fields to compare.",
            "candidates": [],
        }
    rel = ", ".join(f"{f} ({v['dapi_relative']:.2f})" for f, v in focus["fields"].items())
    c = focus["candidates"]
    return {
        "name": "Potential focus problems",
        "status": f"{len(c)} CANDIDATE{'S' if len(c) != 1 else ''}" if c else "NONE FLAGGED",
        "detail": (f"Blurred-looking fields: {', '.join(c)}. " if c else "")
        + f"DAPI sharpness relative to the median field: {rel}. Flagged below {FOCUS_SEVERE:g}, or below "
        f"{FOCUS_RATIO:g} when the other channels agree. Tissue type also affects sharpness; check the field images.",
        "candidates": c,
    }


def registration_check(reg, n_nuclear):
    if reg is None:
        return {
            "name": "Potential registration problems",
            "status": "NOT SCREENED",
            "detail": f"Needs a nuclear stain in more than one cycle (found {n_nuclear}); final PhenoCycler "
            "QPTIFFs keep a single DAPI. Multi-cycle exports such as Lunaphore COMET are screened.",
            "candidates": [],
        }
    c = reg["candidates"]
    worst = max((r["shift_px"] for r in reg["rows"]), default=0.0)
    return {
        "name": "Potential registration problems",
        "status": f"{len(c)} CANDIDATE{'S' if len(c) != 1 else ''}" if c else "NONE FLAGGED",
        "detail": (
            "Shifted cycles: "
            + ", ".join(f"{r['field']} {r['cycle']} ({r['shift_px']:.1f} px)" for r in c)
            + ". "
            if c
            else ""
        )
        + f"Each cycle's nuclear stain aligned to the first in every field; largest shift {worst:.1f} px, "
        f"flagged above {reg['limit_px']:.1f} px (1 µm).",
        "candidates": [[r["field"], r["cycle"]] for r in c],
    }


def plot_screening(path, ranked, weak, signal_label, eligible_r, null, pairs, cutoff, focus):
    """Overview: marker signal ranking, pair correlations against non-spilling pairs, field sharpness."""
    fig, axs = plt.subplots(
        1, 3, figsize=(17, max(4.5, 0.2 * len(ranked) + 1.5)), width_ratios=[1.3, 1.4, 0.8]
    )
    names = [m for m, _ in ranked]
    vals = [v for _, v in ranked]
    y = np.arange(len(names))
    axs[0].barh(y, vals, color=[AMBER if m in weak else TEAL for m in names])
    axs[0].set_yticks(y, names, fontsize=7)
    axs[0].invert_yaxis()
    axs[0].set_xlabel(signal_label)
    axs[0].set_title("Potential marker loss · weakest first\n(orange = flagged as weak)", fontsize=11)
    ax = axs[1]
    if eligible_r:
        flagged = {(p["marker_a"], p["marker_b"]) for p in pairs}
        top = sorted(eligible_r, key=lambda t: -t[2])[:15]
        yy = np.arange(len(top))
        if null:
            lo, hi = np.percentile(null, [5, 99])
            ax.axvspan(lo, hi, color=GREY, alpha=0.35, lw=0)
            ax.text(
                (lo + hi) / 2, -0.9, "normal range", ha="center", va="bottom", fontsize=8, color="#5f6f73"
            )
        ax.hlines(yy, -1, [r for _, _, r in top], color="#dfe6e7", lw=1, zorder=1)
        colors = [RED if (a, b) in flagged else TEAL for a, b, _ in top]
        ax.scatter([r for _, _, r in top], yy, s=36, color=colors, zorder=3)
        ax.set_yticks(yy, [f"{a} / {b}" for a, b, _ in top], fontsize=8)
        for t, c in zip(ax.get_yticklabels(), colors):
            t.set_color(c)
        ax.invert_yaxis()
        if cutoff is not None:
            ax.axvline(cutoff, color=RED, ls="--", lw=1)
            ax.text(cutoff, len(top) - 0.4, f" threshold {cutoff:.2f}", color=RED, fontsize=8, va="bottom")
        lo_x = min([r for _, _, r in top] + ([lo] if null else [])) - 0.05
        ax.set_xlim(max(-1, lo_x), 1.0)
        ax.set_ylim(len(top) - 0.4, -1.2)
        ax.set_xlabel("correlation between the two channels")
    else:
        ax.text(
            0.5,
            0.5,
            "Not screened: cycle of each channel unknown",
            ha="center",
            transform=ax.transAxes,
            color="#5f6f73",
        )
        ax.set_xticks([])
        ax.set_yticks([])
    ax.set_title(
        "Potential spillover / carryover · strongest pairs first\n"
        "(red = beyond threshold → check Candidates; grey band = normal range)",
        fontsize=11,
    )
    ax = axs[2]
    if focus.get("screened"):
        fields = list(focus["fields"])
        rel = [focus["fields"][f]["dapi_relative"] for f in fields]
        ax.bar(fields, rel, color=[AMBER if f in focus["candidates"] else TEAL for f in fields])
        ax.axhline(FOCUS_RATIO, color=RED, ls="--", lw=1)
        ax.tick_params(axis="x", labelrotation=90, labelsize=7)
        ax.set_ylabel("DAPI sharpness / median field")
    ax.set_title("Potential focus problems\n(orange = flagged field)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)


def _show(ax, tile, title, color=None):
    t = np.asarray(tile, dtype="float32")
    hi = max(float(np.percentile(t, 99.5)), 1e-9)
    ax.imshow(np.clip(t / hi, 0, 1), cmap="gray")
    ax.set_title(title, fontsize=8, color=color or "black")
    ax.axis("off")


def plot_candidates(path, weak_items, pair_items):
    """Gallery: weak markers next to DAPI of the same field; candidate pairs as A | B | overlay."""
    rows = len(weak_items) + len(pair_items)
    if rows == 0:
        fig, ax = plt.subplots(figsize=(6, 1.6))
        ax.text(0.5, 0.5, "No marker-loss or spillover candidates in this run.", ha="center", va="center")
        ax.axis("off")
        fig.savefig(path, dpi=110)
        plt.close(fig)
        return
    fig, axs = plt.subplots(rows, 3, figsize=(9.6, 3.2 * rows), squeeze=False)
    for k, (marker, tile, dapi, field, note) in enumerate(weak_items):
        _show(axs[k, 0], tile, f"{marker} · {field} · {note}", AMBER)
        _show(axs[k, 1], dapi, f"DAPI · {field}")
        axs[k, 2].axis("off")
        axs[k, 2].text(
            0,
            0.5,
            "Weak signal candidate.\nIndependent contrast per image;\nis the stain absent where\ncells should be positive?",
            fontsize=8,
            va="center",
        )
    for k, (a, b, ta, tb, r, field) in enumerate(pair_items, start=len(weak_items)):
        _show(axs[k, 0], ta, f"{a} · {field}", RED)
        _show(axs[k, 1], tb, f"{b} · {field}", RED)
        fa = np.asarray(ta, dtype="float32")
        fb = np.asarray(tb, dtype="float32")
        na = np.clip(fa / max(float(np.percentile(fa, 99.5)), 1e-9), 0, 1)
        nb = np.clip(fb / max(float(np.percentile(fb, 99.5)), 1e-9), 0, 1)
        axs[k, 2].imshow(np.dstack([na, nb, na]))
        axs[k, 2].set_title(f"overlay r={r:.2f}: magenta {a}, green {b}\nwhite = same pattern", fontsize=8)
        axs[k, 2].axis("off")
    fig.suptitle("Screening candidates · check whether the patterns are biology or artefact", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(path, dpi=110)
    plt.close(fig)


DYE_RANK = {"ATTO550": 1, "AF750": 2, "CY5": 3}
FLAG = "#39e639"  # visible on both red and blue cells


def plot_correlation_heatmap(path, channels, matrix, pairs, cutoff, method):
    """Channel x channel correlation, ordered by cycle then dye.

    Thin outlines mark pairs where spillover/carryover is physically possible (same cycle with
    different dyes, adjacent cycles with the same dye); thick red outlines mark flagged pairs.
    channels: dicts with marker, cycle, dye (same order as matrix rows).
    """
    n = len(channels)
    if n < 2:
        fig, ax = plt.subplots(figsize=(5, 1.5))
        ax.text(0.5, 0.5, "Fewer than two channels to correlate.", ha="center", va="center")
        ax.axis("off")
        fig.savefig(path, dpi=110)
        plt.close(fig)
        return
    key = lambda k: (
        channels[k].get("cycle") is None,
        channels[k].get("cycle") or 0,
        DYE_RANK.get(channels[k].get("dye"), 9),
        k,
    )
    order = sorted(range(n), key=key)
    mat = np.asarray(matrix, float)[np.ix_(order, order)]
    ch = [channels[k] for k in order]
    size = min(22, max(6, 0.22 * n + 3))
    fig, ax = plt.subplots(figsize=(size + 1.5, size))
    im = ax.imshow(np.ma.masked_invalid(mat), cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
    labels = [c["marker"] + (f" ·c{c['cycle']}" if c.get("cycle") is not None else "") for c in ch]
    fs = 7 if n <= 40 else 5
    ax.set_xticks(range(n), labels, rotation=90, fontsize=fs)
    ax.set_yticks(range(n), labels, fontsize=fs)
    flagged = {frozenset((p["marker_a"], p["marker_b"])) for p in pairs}
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            x, y = ch[i], ch[j]
            if x.get("cycle") is None or y.get("cycle") is None:
                continue
            same = x["cycle"] == y["cycle"] and x["dye"] != y["dye"]
            adj = abs(x["cycle"] - y["cycle"]) == 1 and x["dye"] == y["dye"]
            if frozenset((x["marker"], y["marker"])) in flagged:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=FLAG, lw=2.5, zorder=5))
            elif same or adj:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="#243c45", lw=0.4))
    cycles = [c.get("cycle") for c in ch]
    for k in range(1, n):
        if cycles[k] != cycles[k - 1]:
            ax.axhline(k - 0.5, color="white", lw=0.8)
            ax.axvline(k - 0.5, color="white", lw=0.8)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label(method)
    note = (
        f"Thin outline: same cycle / different dye or adjacent cycle / same dye (spillover possible). "
        f"Green outline: flagged (r ≥ {cutoff:.2f})."
        if any(c.get("cycle") is not None for c in ch)
        else "No cycle assignments: spillover-possible pairs cannot be marked."
    )
    ax.set_title("Channel correlation · ordered by cycle and dye\n" + note, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def tile_means(plane, mask, tile):
    """Mean signal per tile over tissue pixels; NaN where a tile is less than half tissue."""
    h, w = plane.shape
    H, W = h // tile * tile, w // tile * tile
    z = np.asarray(plane[:H, :W], dtype="float64")
    m = mask[:H, :W].astype("float64")
    shape = (H // tile, tile, W // tile, tile)
    s = (z * m).reshape(shape).sum(axis=(1, 3))
    n = m.reshape(shape).sum(axis=(1, 3))
    out = np.full(s.shape, np.nan)
    ok = n >= 0.5 * tile * tile
    out[ok] = s[ok] / n[ok]
    return out


def plot_slide_maps(path, overview, mask, channels, tile, tile_um):
    """Whole-slide signal map per channel (pyramid resolution), each scaled to its own 2–98 % range."""
    n = len(channels)
    cols = min(8, n)
    rows = int(np.ceil(n / cols))
    aspect = overview.shape[1] / overview.shape[2]
    fig, axs = plt.subplots(rows, cols, figsize=(2.2 * cols, 2.2 * aspect * rows + 0.8), squeeze=False)
    cmap = matplotlib.colormaps["magma"].copy()
    cmap.set_bad("#e7ecec")
    for ax in axs.flat:
        ax.axis("off")
    for k, ch in enumerate(channels):
        t = tile_means(overview[ch["index"]], mask, tile)
        finite = t[np.isfinite(t)]
        lo, hi = np.percentile(finite, [2, 98]) if finite.size else (0, 1)
        axs.flat[k].imshow(
            np.ma.masked_invalid(t), cmap=cmap, vmin=lo, vmax=max(hi, lo + 1e-9), interpolation="nearest"
        )
        axs.flat[k].set_title(ch["marker"], fontsize=8)
    size = f"{tile_um:.0f} µm tiles" if tile_um else f"{tile}-pixel overview tiles"
    fig.suptitle(
        f"Whole-slide signal per channel · mean over tissue in {size} · each channel scaled to its own range\n"
        "Look for gradients, edges or patches where every channel drops together (staining or tissue artefacts).",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=110)
    plt.close(fig)
