#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]}, writes {"label": ..., "onset_time": ...}
to MAKEFUN_OUTPUT_DIR (default /output) under the same stem.

Method (all work in log10 space, where multiplicative changes are additive):
  * separate inactive "floor" readings (a low cluster cut off by the largest
    log-value gap) from active readings, validated by time-pattern checks
    (interleaving with active readings, return to the same level across a
    block, or a leading sensor-floor block with a short active tail); a
    stable, long sub-cluster above a big internal gap inside the low cluster
    is a genuine lower plateau instead, and the split moves there;
  * drop isolated sensor glitches (single readings far from both neighbours);
  * apply the brief's insufficient-data rules A (fewer than 15 active
    readings) and B (active span under 14 days) on the active set;
  * build a robust profile of window medians and test, in order, for a
    spike that recovers, a persistent step / sustained rise (change-point
    scan, with the onset refined at reading level by a least-squares split
    search for steps and a level-shift scan for rises), and the tail-only
    rule C; otherwise no_change.
Pure Python 3.13 standard library; deterministic (no randomness, no clock).
"""

import bisect
import json
import math
import os
import sys

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

# thresholds, all in log10 dex unless noted
STEP_MIN = 0.07       # smallest persistent level shift counted as a change
RISE_MIN_TOTAL = 0.12  # smallest total rise counted as a sustained rise
SPIKE_MIN = 0.15      # smallest peak elevation counted as a spike
C_MIN_JUMP = 0.10     # smallest tail departure counted for rule C
GLITCH_DEV = 0.40     # deviation from local median that marks a glitch


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return float("nan")
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def detect_active(t, v):
    """Boolean list: True for active readings, False for inactive floor ones."""
    n = len(v)
    y = [math.log10(x) for x in v]
    order = sorted(range(n), key=lambda i: y[i])
    ys = [y[i] for i in order]
    gaps = sorted(((ys[i + 1] - ys[i], i) for i in range(n - 1)), reverse=True)
    tried = 0
    for gap, i in gaps:
        if gap < 0.15 or tried >= 5:
            break
        tried += 1
        n_low = i + 1
        n_high = n - n_low
        if n_low < 2 or n_high < 5:
            continue
        thr = math.sqrt((10 ** ys[i]) * (10 ** ys[i + 1]))
        low_idx = set(order[:n_low])
        low_t = sorted(t[j] for j in low_idx)
        high_t = sorted(t[j] for j in range(n) if j not in low_idx)
        if not _looks_like_floor(t, y, low_idx, low_t, high_t):
            continue
        # plateau refinement inside the low cluster: a stable, long,
        # much higher sub-cluster above a big internal gap is a real
        # lower plateau (a step), not floor.
        low_ys = ys[:n_low]
        inner = sorted(((low_ys[k + 1] - low_ys[k], k)
                        for k in range(n_low - 1)), reverse=True)
        if inner and inner[0][0] >= 0.30:
            _, k2 = inner[0]
            hi_part = [order[j] for j in range(k2 + 1, n_low)]
            lo_part = [order[j] for j in range(0, k2 + 1)]
            if len(hi_part) >= 5:
                hi_t = [t[j] for j in hi_part]
                hi_v = [v[j] for j in hi_part]
                lo_med = median([v[j] for j in lo_part])
                if (max(hi_t) - min(hi_t) >= 10.0
                        and max(hi_v) / min(hi_v) <= 1.8
                        and median(hi_v) > 3.0 * lo_med):
                    thr = math.sqrt((10 ** low_ys[k2])
                                    * (10 ** low_ys[k2 + 1]))
        return [x > thr for x in v]
    return [True] * n


def _looks_like_floor(t, y, low_idx, low_t, high_t):
    """Time-pattern checks that a low cluster is inactive floor readings."""
    if not low_t or not high_t:
        return False
    # (i) low readings interleaved with active readings on >= 2 distinct
    # days spanning >= 5 days (a step's ramp can interleave low/high
    # readings, but only within its own short transition window), or the
    # low readings' time range overlapping the active range by >= 5 days
    high_days = {int(math.floor(ht)) for ht in high_t}
    inter_days = set()
    for lt in low_t:
        d = int(math.floor(lt))
        if d in high_days or d + 1 in high_days or d - 1 in high_days:
            inter_days.add(d)
    if len(inter_days) >= 2 and max(inter_days) - min(inter_days) >= 5:
        return True
    overlap = min(low_t[-1], high_t[-1]) - max(low_t[0], high_t[0])
    if overlap >= 5.0:
        return True
    # (ii) a low block with the same active level on both sides
    low_set = set(low_t)
    blocks = [[low_t[0]]]
    for lt in low_t[1:]:
        if lt - blocks[-1][-1] > 5.0:
            blocks.append([lt])
        else:
            blocks[-1].append(lt)
    for b in blocks:
        before = [yj for tj, yj in zip(t, y)
                  if tj not in low_set and b[0] - 15.0 <= tj < b[0]]
        after = [yj for tj, yj in zip(t, y)
                 if tj not in low_set and b[-1] < tj <= b[-1] + 15.0]
        if before and after and abs(median(after) - median(before)) < 0.35:
            return True
    # (iii) a leading low block: true sensor floor, short active tail.
    # The absolute level and the ratio to the active level are the signal:
    # a genuine active plateau never sits at the sensor-floor level.
    if low_t[0] <= t[0] + 2.0:
        floor_level = median([10 ** y[j] for j in low_idx])
        high_v = [10 ** y[j] for j in range(len(y)) if j not in low_idx]
        if (floor_level < 0.15 and high_v
                and median(high_v) > 10.0 * floor_level):
            return True
    return False


def flag_glitches(tc, yc):
    """Boolean list (aligned with tc/yc): True where a reading is a glitch.

    An isolated reading far from the median of its neighbours on both sides,
    while the two sides agree with each other.
    """
    n = len(yc)
    bad = [False] * n
    for i in range(n):
        lo = max(0, i - 3)
        hi = min(n, i + 4)
        neigh = [yc[j] for j in range(lo, hi) if j != i]
        if len(neigh) < 3:
            continue
        left = [yc[j] for j in range(max(0, i - 3), i)]
        right = [yc[j] for j in range(i + 1, min(n, i + 4))]
        if left and right and abs(median(left) - median(right)) > 0.25:
            continue
        if abs(yc[i] - median(neigh)) > GLITCH_DEV:
            bad[i] = True
    return bad


def build_windows(tc, yc):
    """Robust profile: list of dicts {c, m, n, t0, t1, ys} over ~13 windows."""
    t0, t1 = tc[0], tc[-1]
    span = t1 - t0
    if span <= 0:
        return [{"c": t0, "m": median(yc), "n": len(yc), "t0": t0, "t1": t1,
                 "ys": list(yc), "ts": list(tc)}]
    wd = min(14.0, max(2.0, span / 13.0))
    bins = {}
    for ti, yi in zip(tc, yc):
        k = int((ti - t0) / wd)
        bins.setdefault(k, []).append((ti, yi))
    merged = []
    cur = []
    for k in sorted(bins):
        cur.extend(bins[k])
        if len(cur) >= 3:
            merged.append(cur)
            cur = []
    if cur:
        if merged:
            merged[-1].extend(cur)
        else:
            merged.append(cur)
    out = []
    for grp in merged:
        ts = [g[0] for g in grp]
        ys = [g[1] for g in grp]
        out.append({"c": median(ts), "m": median(ys), "n": len(ys),
                    "t0": ts[0], "t1": ts[-1], "ys": ys, "ts": ts})
    return out


def _pooled_median(windows, a, b):
    ys = []
    for w in windows[a:b]:
        ys.extend(w["ys"])
    return median(ys) if ys else float("nan")


def _confirm(tc, onset):
    """Confirmation minima: >=6 readings before onset spanning >=10 days,
    >=7 at/after onset spanning >=14 days (cleaned active readings)."""
    pre = [x for x in tc if x < onset]
    post = [x for x in tc if x >= onset]
    if len(pre) < 6 or len(post) < 7:
        return False
    if pre[-1] - pre[0] < 10.0:
        return False
    if post[-1] - post[0] < 14.0:
        return False
    return True


def _prefix(ts, ys):
    n = len(ys)
    pt = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    ptt = [0.0] * (n + 1)
    pty = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    for i in range(n):
        pt[i + 1] = pt[i] + ts[i]
        py[i + 1] = py[i] + ys[i]
        ptt[i + 1] = ptt[i] + ts[i] * ts[i]
        pty[i + 1] = pty[i] + ts[i] * ys[i]
        pyy[i + 1] = pyy[i] + ys[i] * ys[i]
    return pt, py, ptt, pty, pyy


def _sse_flat(py, pyy, a, b):
    n = b - a
    if n <= 0:
        return 0.0
    s = py[b] - py[a]
    return (pyy[b] - pyy[a]) - s * s / n


def _sse_lin(pt, py, ptt, pty, pyy, a, b):
    n = b - a
    if n <= 1:
        return 0.0
    st = pt[b] - pt[a]
    sy = py[b] - py[a]
    stt = ptt[b] - ptt[a]
    sty = pty[b] - pty[a]
    syy = pyy[b] - pyy[a]
    den = n * stt - st * st
    if abs(den) < 1e-12:
        return _sse_flat(py, pyy, a, b)
    num = n * sty * sty - 2.0 * st * sy * sty + stt * sy * sy
    val = syy - num / den
    return val if val > 0.0 else 0.0


def _refine_step_onset(tc, yc, t_lo, t_hi):
    """Two-level least-squares split search over readings in [t_lo, t_hi].

    Returns the midpoint of the two readings bracketing the best split.
    """
    lo = bisect.bisect_left(tc, t_lo)
    hi = bisect.bisect_right(tc, t_hi)
    ts = tc[lo:hi]
    ys = yc[lo:hi]
    m = len(ts)
    if m < 8:
        return _bracket_midpoint(tc, 0.5 * (t_lo + t_hi))
    _, py, _, _, pyy = _prefix(ts, ys)
    best_k, best_sse = None, None
    for k in range(3, m - 2):
        sse = _sse_flat(py, pyy, 0, k) + _sse_flat(py, pyy, k, m)
        if best_sse is None or sse < best_sse:
            best_sse, best_k = sse, k
    if best_k is None:
        return _bracket_midpoint(tc, 0.5 * (t_lo + t_hi))
    return 0.5 * (ts[best_k - 1] + ts[best_k])


def _refine_rise_onset(tc, yc, t_star, e_log, windows):
    """Onset of a sustained rise: the first time the 10-day forward median
    sits >= 0.06 dex above both the 10-day backward median and the early
    baseline, and >= 0.05 dex above every earlier window median (so a
    recovery from a dip, or a return to a recurring high level, cannot
    trigger it). Falls back to a flat+linear least-squares breakpoint search.
    """
    wc = [w["c"] for w in windows]
    wm = [w["m"] for w in windows]
    pre_max = [float("-inf")] * (len(wm) + 1)
    for i, v in enumerate(wm):
        pre_max[i + 1] = max(pre_max[i], v)
    lo = bisect.bisect_left(tc, t_star - 14.0)
    hi = bisect.bisect_right(tc, t_star + 14.0)
    for k in range(lo, hi):
        tau = tc[k]
        a0 = bisect.bisect_left(tc, tau - 10.0)
        b1 = bisect.bisect_right(tc, tau + 10.0)
        pre = yc[a0:k]
        post = yc[k:b1]
        if len(pre) < 4 or len(post) < 4:
            continue
        a, b = median(pre), median(post)
        j = bisect.bisect_left(wc, tau)
        if b - a >= 0.06 and b - e_log >= 0.06 and b - pre_max[j] >= 0.05:
            return _bracket_midpoint(tc, tau)
    # fallback: flat-then-linear least-squares breakpoint search near t_star
    lo = bisect.bisect_left(tc, t_star - 21.0)
    hi = bisect.bisect_right(tc, t_star + 28.0)
    ts = tc[lo:hi]
    ys = yc[lo:hi]
    m = len(ts)
    if m < 12:
        return _bracket_midpoint(tc, t_star)
    pt, py, ptt, pty, pyy = _prefix(ts, ys)
    best_k, best_sse = None, None
    for k in range(4, m - 4):
        sse = _sse_flat(py, pyy, 0, k) + _sse_lin(pt, py, ptt, pty, pyy, k, m)
        if best_sse is None or sse < best_sse:
            best_sse, best_k = sse, k
    if best_k is None:
        return _bracket_midpoint(tc, t_star)
    return _bracket_midpoint(tc, ts[best_k])


def _breakpoint_onset(windows):
    """Flat-then-linear breakpoint fit on window medians; coarse onset time."""
    W = len(windows)
    if W < 4:
        return windows[-1]["c"]
    c = [w["c"] for w in windows]
    m = [w["m"] for w in windows]
    wt = [float(w["n"]) for w in windows]
    pw = [0.0]
    pc = [0.0]
    pm = [0.0]
    pcc = [0.0]
    pcm = [0.0]
    pmm = [0.0]
    for i in range(W):
        pw.append(pw[-1] + wt[i])
        pc.append(pc[-1] + wt[i] * c[i])
        pm.append(pm[-1] + wt[i] * m[i])
        pcc.append(pcc[-1] + wt[i] * c[i] * c[i])
        pcm.append(pcm[-1] + wt[i] * c[i] * m[i])
        pmm.append(pmm[-1] + wt[i] * m[i] * m[i])

    def sse_flat(a, b):
        sw = pw[b] - pw[a]
        if sw <= 0:
            return 0.0
        sm = pm[b] - pm[a]
        smm = pmm[b] - pmm[a]
        return smm - sm * sm / sw

    def sse_lin(a, b):
        sw = pw[b] - pw[a]
        if sw <= 0:
            return 0.0
        sc = pc[b] - pc[a]
        sm = pm[b] - pm[a]
        scc = pcc[b] - pcc[a]
        scm = pcm[b] - pcm[a]
        smm = pmm[b] - pmm[a]
        den = sw * scc - sc * sc
        if abs(den) < 1e-12:
            return sse_flat(a, b)
        num = sw * scm * scm - 2.0 * sc * sm * scm + scc * sm * sm
        val = smm - num / den
        return val if val > 0.0 else 0.0

    best_b, best_sse = None, None
    for b in range(2, W - 1):
        sse = sse_flat(0, b) + sse_lin(b, W)
        if best_sse is None or sse < best_sse:
            best_sse, best_b = sse, b
    if best_b is None:
        return windows[-1]["c"]
    return c[best_b]


def _bracket_midpoint(tc, t_star):
    """Midpoint of the cleaned readings bracketing t_star (or t_star itself)."""
    i = bisect.bisect_left(tc, t_star)
    if i <= 0:
        return tc[0]
    if i >= len(tc):
        return tc[-1]
    return 0.5 * (tc[i - 1] + tc[i])


def classify(t, v):
    # ---- sort, log space -------------------------------------------------
    pairs = sorted(zip(t, v))
    t = [p[0] for p in pairs]
    v = [p[1] for p in pairs]
    y = [math.log10(x) for x in v]

    # ---- active readings -------------------------------------------------
    active = detect_active(t, v)
    ta = [ti for ti, a in zip(t, active) if a]
    ya = [yi for yi, a in zip(y, active) if a]
    if not ta:
        return "insufficient_data", None

    # ---- rules A and B (glitches count, floor readings excluded) --------
    if len(ta) < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # ---- glitch removal for analysis -------------------------------------
    glitch = flag_glitches(ta, ya)
    tc = [ti for ti, g in zip(ta, glitch) if not g]
    yc = [yi for yi, g in zip(ya, glitch) if not g]
    if len(tc) < 8:  # degenerate: keep everything
        tc, yc = ta, ya

    windows = build_windows(tc, yc)
    W = len(windows)
    span = tc[-1] - tc[0]
    early = [yi for ti, yi in zip(tc, yc) if ti <= tc[0] + 0.20 * span]
    late = [yi for ti, yi in zip(tc, yc) if ti >= tc[-1] - 0.20 * span]
    E = median(early)
    L = median(late)
    P = max(w["m"] for w in windows)
    p_idx = max(range(W), key=lambda i: windows[i]["m"])

    # ---- spike that recovers ---------------------------------------------
    if P - E >= SPIKE_MIN and P - L >= 0.12 and p_idx <= W - 3:
        thr = E + 0.5 * (P - E)
        peak_ts = windows[p_idx]["ts"]
        peak_ys = windows[p_idx]["ys"]
        onset = None
        for ti, yi in zip(peak_ts, peak_ys):
            if yi > thr:
                onset = _bracket_midpoint(tc, ti)
                break
        if onset is None:
            onset = windows[p_idx]["c"]
        # elevated run must be multi-reading and multi-day
        run = [(ti, yi) for ti, yi in zip(tc, yc)
               if yi > thr and windows[p_idx]["t0"] - 7.0 <= ti <= windows[p_idx]["t1"] + 7.0]
        if len(run) >= 4 and run[-1][0] - run[0][0] >= 2.0 and _confirm(tc, onset):
            return "spike_recovery", onset

    # ---- persistent departure: step or sustained rise --------------------
    # window medians of medians: O(1) per boundary, fast even for long series
    wmed = [w["m"] for w in windows]
    best = None  # (d, boundary index)
    for b in range(W - 1):
        pre = median(wmed[max(0, b - 2):b + 1])
        post = median(wmed[b + 1:min(W, b + 4)])
        if math.isnan(pre) or math.isnan(post):
            continue
        d = post - pre
        if best is None or d > best[0]:
            best = (d, b)
    if best is not None and best[0] >= STEP_MIN:
        d, b = best
        # post-split behaviour: still rising, or flat plateau?
        post_first = _pooled_median(windows, b + 1, min(W, b + 3))
        post_last = _pooled_median(windows, max(b + 1, W - 2), W)
        still_rising = (not math.isnan(post_first) and not math.isnan(post_last)
                        and post_last - post_first >= 0.08)
        if still_rising and L - E >= RISE_MIN_TOTAL:
            t_star = _breakpoint_onset(windows)
            onset = _refine_rise_onset(tc, yc, t_star, E, windows)
            if _confirm(tc, onset):
                return "sustained_rise", onset
        onset = _refine_step_onset(tc, yc,
                                   windows[b]["t0"] - 3.0,
                                   windows[b + 1]["t1"] + 3.0)
        if _confirm(tc, onset):
            return "step_stable", onset

    # ---- gradual rise with no sharp jump ---------------------------------
    if L - E >= 0.15 and p_idx >= W - 3:
        t_star = _breakpoint_onset(windows)
        onset = _refine_rise_onset(tc, yc, t_star, E, windows)
        if _confirm(tc, onset):
            return "sustained_rise", onset

    # ---- rule C: tail-only departure (reading level) ----------------------
    # A clear upward departure only at the very end: 2 to 5 elevated active
    # readings (glitches excluded), with the tail time under 7 days.
    if W >= 3:
        B0 = median([w["m"] for w in windows[:-2]])
        # walk backward from the end while readings are clearly elevated
        j = len(tc) - 1
        while j >= 0 and yc[j] > B0 + C_MIN_JUMP:
            j -= 1
        n_elev = len(tc) - 1 - j
        if 2 <= n_elev <= 5 and j >= 0:
            t_first_elev = tc[j + 1]
            t_last_pre = max([ti for ti in ta if ti < t_first_elev],
                             default=None)
            if t_last_pre is not None:
                mid = 0.5 * (t_last_pre + t_first_elev)
                tail_time = ta[-1] - mid
                if tail_time < 7.0:
                    tail_level = median(yc[j + 1:])
                    gap_before = t_first_elev - t_last_pre
                    decays = yc[j + 1] - yc[-1] >= 0.10
                    earlier_high = any(w["m"] >= tail_level - 0.05
                                       for w in windows[:-2])
                    if not (gap_before > 5.0 and decays) and not earlier_high:
                        return "insufficient_data", None

    return "no_change", None


def run_case(data):
    t = data["timestamps"]
    v = data["values"]
    label, onset = classify(t, v)
    if onset is not None:
        onset = round(float(onset), 4)
        onset = min(max(onset, float(t[0])), float(t[-1]))
    return {"label": label, "onset_time": onset}


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if os.path.isfile(in_dir):
        jobs = [(in_dir, os.path.basename(in_dir))]
    else:
        jobs = []
        for name in sorted(os.listdir(in_dir)):
            if name.endswith(".in"):
                jobs.append((os.path.join(in_dir, name), name))
    os.makedirs(out_dir, exist_ok=True)
    for path, name in jobs:
        stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
        try:
            with open(path, "r", encoding="utf-8") as fh:
                text = fh.read().strip()
            data = json.loads(text.splitlines()[0] if "\n" in text else text)
            result = run_case(data)
        except Exception:
            result = {"label": "no_change", "onset_time": None}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
