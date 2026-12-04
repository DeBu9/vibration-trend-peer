"""Vibration trend classification and onset estimation (make.fun entry).

Reads each .in file in MAKEFUN_INPUT_DIR (a JSON line with "timestamps" and
"values"), writes a matching .out JSON line {"label": ..., "onset_time": ...}
in MAKEFUN_OUTPUT_DIR.  Python standard library only, fully deterministic:
no wall clock, no randomness, every decision is a function of the input.
"""

import json
import math
import os
import sys

LABELS_CHANGE = ("sustained_rise", "step_stable", "spike_recovery")


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


# ---------------------------------------------------------------- floor ----
def remove_floor(t, v):
    """Drop the low inactive ('floor') readings.

    Floor readings form a cluster far below the active level: in the sorted
    values they are separated from the active values by the largest relative
    gap.  A split only counts as a floor split when the lower cluster is far
    below the upper one (median ratio), and either the gap is huge (>=5x, a
    genuine level change that large always shows intermediate ramp readings)
    or the low readings are interleaved in time with the active ones (a
    pre-change regime, by contrast, sits strictly before the new level).
    Applied repeatedly (at most 3 rounds) for multi-level floors.
    """
    t = list(t)
    v = list(v)
    for _ in range(3):
        n = len(v)
        if n < 10:
            break
        order = sorted(range(n), key=lambda i: v[i])
        sv = [v[i] for i in order]
        overall_med = median(v)
        # candidate splits at large relative gaps; evaluate only the 50
        # largest gaps so pathological inputs stay fast
        cands = []
        for s in range(2, n - 4):
            if sv[s - 1] <= 0:
                continue
            ratio = sv[s] / sv[s - 1]
            if ratio >= 1.4:
                cands.append((ratio, s))
        cands.sort(reverse=True)
        best = None  # (ratio, split)
        for ratio, s in cands[:50]:
            lower_med = median(sv[:s])
            upper_med = median(sv[s:])
            if lower_med >= 0.35 * upper_med:
                continue
            if lower_med >= 0.5 * overall_med and ratio < 5.0:
                continue
            if best is None or ratio > best[0]:
                best = (ratio, s)
        if best is None:
            break
        ratio, s = best
        lower_idx = set(order[:s])
        if ratio < 5.0:
            # need time interleaving: some low reading after the first
            # upper-level reading, or low readings bracketing active ones
            low_times = [t[i] for i in lower_idx]
            up_times = [t[i] for i in range(n) if i not in lower_idx]
            if not (max(low_times) > min(up_times) and min(low_times) < max(up_times)):
                break
            if max(low_times) <= min(up_times):
                break
        t = [t[i] for i in range(n) if i not in lower_idx]
        v = [v[i] for i in range(n) if i not in lower_idx]
    return t, v


# -------------------------------------------------------------- glitches ----
def glitch_mask(t, y):
    """Isolated one-reading glitches: a point far from the median of its
    neighbours while the neighbours agree with each other."""
    n = len(y)
    mask = [False] * n
    if n < 5:
        return mask
    for i in range(1, n - 1):
        lo = max(0, i - 3)
        hi = min(n, i + 4)
        neigh = [y[j] for j in range(lo, hi) if j != i]
        med = median(neigh)
        spread = median([abs(x - med) for x in neigh])
        dev = abs(y[i] - med)
        if dev > 0.9 and dev > 8.0 * (spread + 0.02):
            mask[i] = True
    return mask


# ------------------------------------------------------------- transients ---
def transient_mask(t, y):
    """Restart transients: a short run, right after a long gap (or at the very
    start), that starts high and decays back to the surrounding baseline.
    Returns a boolean mask over the cleaned series."""
    n = len(y)
    mask = [False] * n
    if n < 8:
        return mask
    gaps = [t[i + 1] - t[i] for i in range(n - 1)]
    med_gap = median(gaps) if gaps else 0.0
    base = median(y)
    i = 0
    while i < n:
        starts = (i == 0) or (t[i] - t[i - 1] >= max(5.0, 5.0 * med_gap))
        if starts and y[i] - base > 0.5:
            # candidate run: values decaying toward base
            j = i
            while j + 1 < n and j - i < 6 and t[j + 1] - t[i] <= 12.0:
                j += 1
                if y[j] - base <= 0.25:
                    break
            run = list(range(i, j + 1))
            if 1 <= len(run) <= 6 and y[run[-1]] - base <= 0.35:
                seg = [y[k] for k in run]
                # broadly decaying: last below first, no late re-rise
                if seg[-1] < seg[0] - 0.2 and max(seg[1:]) <= seg[0] + 0.1:
                    # and what follows sits at baseline
                    after = [y[k] for k in range(j + 1, min(n, j + 5))]
                    if after and median(after) - base <= 0.3:
                        for k in run:
                            mask[k] = True
                        i = j + 1
                        continue
        i += 1
    return mask


# ------------------------------------------------------------ prefix sums ---
class Prefix:
    def __init__(self, t, y):
        n = len(y)
        self.n = n
        self.st = [0.0] * (n + 1)
        self.sy = [0.0] * (n + 1)
        self.syy = [0.0] * (n + 1)
        self.stt = [0.0] * (n + 1)
        self.sty = [0.0] * (n + 1)
        for i in range(n):
            self.st[i + 1] = self.st[i] + t[i]
            self.sy[i + 1] = self.sy[i] + y[i]
            self.syy[i + 1] = self.syy[i] + y[i] * y[i]
            self.stt[i + 1] = self.stt[i] + t[i] * t[i]
            self.sty[i + 1] = self.sty[i] + t[i] * y[i]

    def seg_mean_sse(self, a, b):
        """(mean, sse) of y over [a, b)."""
        cnt = b - a
        if cnt <= 0:
            return 0.0, 0.0
        sy = self.sy[b] - self.sy[a]
        syy = self.syy[b] - self.syy[a]
        m = sy / cnt
        return m, syy - sy * sy / cnt

    def seg_line_sse(self, a, b):
        """(slope, sse) of the least-squares line of y vs t over [a, b)."""
        cnt = b - a
        if cnt < 2:
            m, sse = self.seg_mean_sse(a, b)
            return 0.0, sse
        st = self.st[b] - self.st[a]
        sy = self.sy[b] - self.sy[a]
        stt = self.stt[b] - self.stt[a]
        sty = self.sty[b] - self.sty[a]
        syy = self.syy[b] - self.syy[a]
        denom = cnt * stt - st * st
        if denom <= 1e-12:
            m = sy / cnt
            return 0.0, syy - sy * sy / cnt
        slope = (cnt * sty - st * sy) / denom
        intercept = (sy - slope * st) / cnt
        sse = syy - 2.0 * intercept * sy - 2.0 * slope * sty \
            + cnt * intercept * intercept + 2.0 * intercept * slope * st \
            + slope * slope * stt
        return slope, max(sse, 0.0)


def robust_sigma(y):
    """Noise scale from first differences (robust to level/trend changes)."""
    if len(y) < 4:
        return 0.1
    diffs = [y[i + 1] - y[i] for i in range(len(y) - 1)]
    med = median(diffs)
    mad = median([abs(d - med) for d in diffs])
    sigma = 1.4826 * mad / math.sqrt(2.0)
    return max(sigma, 0.01)


# ------------------------------------------------------------- classify -----
def classify(timestamps, values):
    t_all = [float(x) for x in timestamps]
    v_all = [float(x) for x in values]

    # ---- active readings: drop the low inactive floor ----------------------
    ta, va = remove_floor(t_all, v_all)
    if not ta:  # degenerate: everything looked like floor
        ta, va = t_all, v_all
    n_act = len(ta)
    if n_act < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    y = [math.log(v) for v in va]
    gmask = glitch_mask(ta, y)
    # series used for shape analysis: glitches removed
    tc = [ta[i] for i in range(n_act) if not gmask[i]]
    yc = [y[i] for i in range(n_act) if not gmask[i]]
    # restart transients removed from shape analysis too
    tmask = transient_mask(tc, yc)
    if any(tmask) and sum(1 for m in tmask if not m) >= 12:
        tc = [tc[i] for i in range(len(tc)) if not tmask[i]]
        yc = [yc[i] for i in range(len(yc)) if not tmask[i]]
    n = len(tc)
    if n < 12:
        return "no_change", None
    P = Prefix(tc, yc)
    sigma = robust_sigma(yc)
    total_span = tc[-1] - tc[0]
    _, sse_flat = P.seg_mean_sse(0, n)

    def onset_at(k):
        """Midpoint between the active readings bracketing split index k
        (first post-change index in the cleaned series)."""
        tt = tc[k]
        # map back to active series times around tt
        prev = None
        nxt = None
        for x in ta:
            if x < tt:
                prev = x
            elif x >= tt:
                nxt = x
                break
        if prev is None:
            return nxt if nxt is not None else tt
        if nxt is None:
            return prev
        return 0.5 * (prev + nxt)

    # ---- spike search on binned series ------------------------------------
    spike = _find_spike(tc, yc, sigma)
    if spike is not None:
        a_idx, onset_time = spike
        return "spike_recovery", onset_time

    # ---- step / sustained-rise split search --------------------------------
    best_step = None   # (sse, k, pre_mean, post_mean)
    best_rise = None   # (sse, k, slope, pre_mean)
    for k in range(6, n - 6):
        if k < 6 or (n - k) < 7:
            continue
        if tc[k - 1] - tc[0] < 10.0:      # pre spans >= 10 days
            continue
        if tc[-1] - tc[k] < 14.0:          # post spans >= 14 days
            continue
        pre_mean, sse_pre = P.seg_mean_sse(0, k)
        post_mean, sse_post = P.seg_mean_sse(k, n)
        sse = sse_pre + sse_post
        if best_step is None or sse < best_step[0]:
            best_step = (sse, k, pre_mean, post_mean)
        # anchored rise: post follows pre_mean + slope * (t - t_k), slope >= 0
        tk = tc[k]
        cnt = n - k
        st = P.st[n] - P.st[k]
        sy = P.sy[n] - P.sy[k]
        stt = P.stt[n] - P.stt[k]
        sty = P.sty[n] - P.sty[k]
        syy = P.syy[n] - P.syy[k]
        suu = stt - 2.0 * tk * st + cnt * tk * tk
        suy = (sty - tk * sy) - pre_mean * (st - cnt * tk)
        ss_dev = syy - 2.0 * pre_mean * sy + cnt * pre_mean * pre_mean
        if suu > 1e-9 and suy > 0:
            slope = suy / suu
            sse_r = sse_pre + max(ss_dev - slope * slope * suu, 0.0)
            if best_rise is None or sse_r < best_rise[0]:
                best_rise = (sse_r, k, slope, pre_mean)

    change = None  # (label, k)
    if best_step is not None:
        sse_s, k_s, pre_m, post_m = best_step
        shift = post_m - pre_m
        # post-segment slope (skip the first fifth: a step's ramp lives there)
        k2 = k_s + max(1, int(0.2 * (n - k_s)))
        slope_post, _ = P.seg_line_sse(k2, n)
        post_span = tc[-1] - tc[k_s]
        growth_post = slope_post * max(post_span, 0.0)
        rise_better = False
        rise_effect = 0.0
        if best_rise is not None:
            sse_r, k_r, slope_r, pre_r = best_rise
            rise_effect = slope_r * (tc[-1] - tc[k_r])
            # the rise model must explain the post segment much better and
            # predict a large total rise
            if sse_r < sse_s - max(6.0 * sigma * sigma, 0.04 * sse_s) \
                    and rise_effect > 0.35:
                rise_better = True
        if shift > max(0.15, 4.0 * sigma * math.sqrt(1.0 / k_s + 1.0 / (n - k_s))) \
                and sse_flat - sse_s > 9.0 * sigma * sigma:
            if rise_better and growth_post > 0.3:
                change = ("sustained_rise", best_rise[1])
            elif growth_post > 0.45 and rise_effect > 0.45:
                change = ("sustained_rise", best_rise[1] if best_rise else k_s)
            else:
                change = ("step_stable", k_s)
        elif best_rise is not None and rise_better:
            sse_r, k_r, slope_r, pre_r = best_rise
            _, post_mean_r = P.seg_mean_sse(k_r, n)
            if post_mean_r - pre_r > 0.15:
                change = ("sustained_rise", k_r)

    if change is not None:
        label, k = change
        # Guard: if the post segment's elevation vanishes once its last
        # five readings are removed, the "change" is only a tail departure
        # (rule C territory), not a confirmed change.
        if n - 5 - k >= 3:
            pre_m, _ = P.seg_mean_sse(0, k)
            mid_m, _ = P.seg_mean_sse(k, n - 5)
            if mid_m - pre_m < 0.12:
                change = None
    if change is not None:
        label, k = change
        if label == "sustained_rise":
            k = _rise_onset_index(tc, yc, k)
        return label, onset_at(k)

    # ---- rule C: clear upward departure only at the very end ---------------
    if _tail_departure(ta, y, gmask, sigma):
        return "insufficient_data", None

    return "no_change", None


def _rise_onset_index(tc, yc, k_rise):
    """Refine a sustained-rise onset: the rise departs smoothly, so the
    least-squares breakpoint lands early.  Instead take the last moment the
    smoothed series was still at the pre-rise baseline level (baseline +
    a noise-scaled margin); the departure begins right after it."""
    n = len(tc)
    pre = yc[:k_rise] if k_rise >= 6 else yc[:max(6, n // 3)]
    base = median(pre)
    mad = median([abs(x - base) for x in pre])
    sigma_level = 1.4826 * mad
    delta = max(0.18, 1.1 * sigma_level)
    thr = base + delta
    w = 5 if n <= 200 else 21
    half = w // 2
    sm = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        sm.append(median(yc[lo:hi]))
    last_below = None
    for i in range(n):
        if sm[i] < thr:
            last_below = i
    if last_below is None or last_below + 1 >= n:
        return k_rise
    k = last_below + 1
    # keep the confirmation shape: at least 6 pre readings spanning 10 days
    if k < 6 or tc[k - 1] - tc[0] < 10.0:
        return k_rise
    return k


def _find_spike(tc, yc, sigma):
    """Elevated middle segment that recovers toward the earlier baseline.
    Searches on a binned copy (<= 360 bins) so large inputs stay fast, then
    refines the onset on the original series.  Returns (index, onset_time)
    or None."""
    n = len(tc)
    if n < 20:
        return None
    # bin by index into at most 360 bins
    nb = min(n, 360)
    bins_t = []
    bins_y = []
    bins_w = []
    for b in range(nb):
        a = b * n // nb
        c = (b + 1) * n // nb
        if c <= a:
            continue
        bins_t.append(median(tc[a:c]))
        bins_y.append(median(yc[a:c]))
        bins_w.append(c - a)
    m = len(bins_t)
    P = Prefix(bins_t, bins_y)  # unweighted prefix over bin medians (approx)
    w_pref = [0] * (m + 1)
    for i in range(m):
        w_pref[i + 1] = w_pref[i] + bins_w[i]
    best = None  # (score, a, b, in_mean, pre_mean, post_mean)
    for a in range(3, m - 6):
        if bins_t[a] - bins_t[0] < 10.0:
            continue
        pre_mean, _ = P.seg_mean_sse(0, a)
        for b in range(a + 2, m - 2):
            if bins_t[-1] - bins_t[a] < 14.0:
                continue
            in_mean, _ = P.seg_mean_sse(a, b)
            post_mean, _ = P.seg_mean_sse(b, m)
            elev = in_mean - max(pre_mean, post_mean)
            if elev < 0.3:
                continue
            # recovery: post back near pre (fully or mostly: at least ~40%
            # of the way back from the elevated level toward the baseline)
            if post_mean - pre_mean > min(0.4, 0.6 * (in_mean - pre_mean)):
                continue
            if pre_mean - post_mean > 0.35:
                continue
            cnt_in = w_pref[b] - w_pref[a]
            score = elev * math.sqrt(min(cnt_in, 40))
            if best is None or score > best[0]:
                best = (score, a, b, in_mean, pre_mean, post_mean)
    if best is None:
        return None
    _, a, b, in_mean, pre_mean, post_mean = best
    elev = in_mean - max(pre_mean, post_mean)
    if elev < max(0.35, 2.5 * sigma):
        return None
    # the elevated segment must be a genuine multi-day, multi-reading event,
    # not a one-bin blip; and it must peak inside, not decay from its first
    # reading like a restart transient (checked on the original series).
    t_start = bins_t[a]
    t_end = bins_t[b - 1] if b > a else bins_t[a]
    if t_end - t_start < 1.0:
        return None
    idx = [i for i in range(n) if t_start <= tc[i] <= t_end]
    if len(idx) < 3:
        return None
    # onset: the first reading that is clearly on its way up (past the
    # halfway level between the pre-spike baseline and the segment mean);
    # the onset time is the midpoint to the reading just before it
    halfway = pre_mean + 0.5 * (in_mean - pre_mean)
    first_in = idx[0]
    for i in idx:
        if yc[i] >= halfway:
            first_in = i
            break
    if first_in == 0:
        return None
    onset = 0.5 * (tc[first_in - 1] + tc[first_in])
    return first_in, onset


def _tail_departure(ta, y, gmask, sigma):
    """Rule C: the only departure is a clear upward tail of 2-5 elevated
    active readings (glitches excluded) right at the end, close in time."""
    n = len(ta)
    # work on glitch-free tail but full active timestamps for the clock rule
    clean_idx = [i for i in range(n) if not gmask[i]]
    if len(clean_idx) < 10:
        return False
    base_vals = [y[i] for i in clean_idx]
    base = median(base_vals[:-5]) if len(base_vals) > 8 else median(base_vals)
    for m in (5, 4, 3, 2):
        tail = clean_idx[-m:]
        pre = clean_idx[:-m]
        if len(pre) < 8:
            continue
        pre_mean = mean([y[i] for i in pre])
        tail_mean = mean([y[i] for i in tail])
        if tail_mean - pre_mean < max(0.3, 5.0 * sigma):
            continue
        if min(y[i] for i in tail) - pre_mean < 0.15:
            continue
        # not a return to an earlier high regime: no earlier window of the
        # same length reaches the tail level
        vals = [y[i] for i in clean_idx]
        earlier_max = max(mean(vals[j:j + m]) for j in range(0, len(vals) - m))
        if earlier_max >= tail_mean - 0.05:
            continue
        # not a decaying restart transient: values do not fall steadily
        tv = [y[i] for i in tail]
        if all(tv[j] >= tv[j + 1] for j in range(len(tv) - 1)) and tv[0] - tv[-1] > 0.3:
            continue
        # clock rule on the full active timestamps (glitches kept)
        first_tail_time = ta[tail[0]]
        pre_times = [ta[i] for i in range(n) if ta[i] < first_tail_time]
        if not pre_times:
            continue
        mid = 0.5 * (pre_times[-1] + first_tail_time)
        if ta[-1] - mid < 7.0:
            return True
    return False


# ------------------------------------------------------------------ main ----
def solve_file(path_in, path_out):
    with open(path_in, "r", encoding="utf-8") as f:
        text = f.read()
    line = next((ln for ln in text.splitlines() if ln.strip()), "")
    data = json.loads(line)
    try:
        label, onset = classify(data["timestamps"], data["values"])
    except Exception:
        # One malformed or pathological case must not take down the whole
        # run: fall back to the safest valid answer for that case alone.
        label, onset = "no_change", None
    out = {"label": label, "onset_time": onset}
    with open(path_out, "w", encoding="utf-8") as f:
        f.write(json.dumps(out) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if name.endswith(".in"):
            solve_file(os.path.join(in_dir, name),
                       os.path.join(out_dir, name[:-3] + ".out"))


if __name__ == "__main__":
    main()
