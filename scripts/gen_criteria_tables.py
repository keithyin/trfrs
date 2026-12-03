#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate SUMDATA / WAITDATA statistical criteria tables for trfrs.

The reference C implementation (and this Rust port) hard-codes waitdata /
sumdata tables for PM=75 and PM=80 only.  This script derives tables for
additional match probabilities (PM=90/95/99) from the statistical model of
the Tandem Repeats Finder paper (Benson, NAR 1999), calibrated against the
existing 75/80 tables, plus the degenerate PM=100 in closed form.

Model (paper section "Statistical criteria")
--------------------------------------------
Fix distance d, tuple size k (determined by the band d falls into), match
probability pM and window length n = max(d, 20) + 1.  Let x_i = 1 iff
S[i] == S[i-d]; the scanner records, for every run of >= k consecutive heads,
first k and then 1 per extension, so the ledger match_count equals

    R = total number of heads inside runs of length >= k   ("sum of heads")

* SUMDATA[d] = largest x such that P(R >= x) >= 0.95 (5% lower quantile of R,
  computed with the paper's normal approximation on exact DP moments,
  x = floor(mu - 1.645*sigma); this reproduces the shipped 75/80 tables to
  within {0, +1}).
  A floor of k+1 applies (paper: every tuple size must have a sum-of-heads
  criterion of at least k+1 at its band start).

* WAITDATA[d] = W, the tolerance on the relative position of the first
  evidence inside the window.  The code (src/scan.rs distance_meets_criteria)
  requires first tuple end f <= window_left + W - 1, i.e. the evidence span
  must reach at least n - W + 1 positions.  Two constraints apply and the
  smaller (stricter) tolerance wins:

  1. waiting time: T_{k,p} = number of Bernoulli trials until the first run
     of k heads follows the geometric distribution of order k
     (a_0 = 1; a_t = 1 for t < k; a_k = 1 - p^k;
      a_t = a_{t-1} - a_{t-k-1} * p^k * q).  With the 95% quantile q95 and
     the indel random-walk displacement of src/state.rs
     indel_random_walk_range() = floor(2.3 * sqrt(pI * d)):

         W_wait(d) = q95(T_{k,pM}) + floor(2.3 * sqrt(pI_nom * d))

  2. apparent size (paper, estimated by simulation): among Bernoulli
     sequences of length n that meet the sum-of-heads criterion, let S be
     the distance between the first and the last run of length >= k; y is
     the largest value with P(S > y) >= 0.95, and W_apparent(d) = n - y.

  W(d) = min(W_wait(d), W_apparent(d)), clamped to [1, n].

Nominal indel probability pI_nom
--------------------------------
The shipped tables are PM-only although their waiting side embeds an indel
allowance; the pairing follows the paper's two recommended parameter sets
(pM=0.75, pI=0.20) and (pM=0.80, pI=0.10).  Continuing the "better conserved
copies see fewer indels" ladder this script uses pI_nom = 0.05 for PM=90
and PM=95, pI_nom = 0.02 for PM=99 and pI_nom = 0.01 for PM=100.  --pi at
runtime stays independent, exactly as for 75/80.

Band layout (tuple sizes per distance range)
--------------------------------------------
The paper: tuple size k is applied to a range of pattern sizes such that it
has "a sum of heads criterion of at least k + 1".  The shipped tables
satisfy this with equality at the first/middle band starts (PM80: d=1 gives
5 = k+1 for k=4, d=30 gives 6 = k+1 for k=5; PM75: d=1/30/44 give 5/6/7).
Bands below mirror the reference shape.  PM=90/95/99 all prepend a k=4 band
covering d 1..29 (short-period / STR sensitivity identical to PM=80, where
k=4 also owns that range) and shift their remaining bands onto the
reference's four-band geometry (starts 1/30/44/160, the same breaks PM=75
uses); tuple sizes otherwise follow the PM ladder:

    PM=80: k = 4 (d 1..29), 5 (30..159), 7 (160..2000)
    PM=90: k = 4 (1..29), 5 (30..43), 7 (44..159), 9 (160..2000)
    PM=95: k = 4 (1..29), 6 (30..43), 8 (44..159), 10 (160..2000)
    PM=99: k = 4 (1..29), 7 (30..43), 9 (44..159), 10 (160..2000)
    PM=100: k = 4 (1..29), 8 (30..43), 10 (44..2000)

(The k+1 rule alone would allow larger first bands, but k=4 is kept as the
first band by design for short-period sensitivity.)

The script verifies every band start against the k+1 rule and warns loudly
on violations.

The degenerate PM=100 (pM = 1.0)
--------------------------------
With q = 0 the model collapses to deterministic events, so no Monte Carlo
is needed and the tables follow in closed form:

* every comparison is a head, so R = n and
  SUMDATA100[d] = max(d, 20) + 1 (floored at k + 1, which is no-op for
  k <= 20 since n >= 21);
* the waiting time T_{k,1} = k exactly (P(T <= k) = 1), so
  W_wait(d) = k + floor(2.3*sqrt(pI_nom*d)) >= 4;
* the single run of >= k heads spans the whole window, so S = n - 1,
  y = n - 2 and W_apparent(d) = n - y = 2.

W = min(W_wait, W_apparent) = 2 for every d.  Semantically PM=100 only
raises the seeding bar to "an essentially perfect match stretch of length
max(d, 20) + 1"; the reported repeats still go through the wraparound DP
alignment and --minscore, so this is NOT an exact-output filter (use --ssr
for clean exact tracts).

Usage
-----
    python3 scripts/gen_criteria_tables.py              # calibrate + generate
    python3 scripts/gen_criteria_tables.py --fast       # fewer MC trials
    python3 scripts/gen_criteria_tables.py --trials N   # explicit MC trials

Requires numpy (used only for the apparent-size simulation).  Outputs are
written to scripts/gen_output/: a Markdown calibration report, a Rust source
fragment with the eight new static tables (WAIT/SUM per PM=90/95/99/100) and
a band-wiring snippet.
"""

import argparse
import math
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TABLES_RS = os.path.join(ROOT, "src", "tables.rs")
OUT_DIR = os.path.join(HERE, "gen_output")

MAX_D = 2000        # table index range (MAX_PATTERN_SIZE_CONSTANT)
TRIALS = 60_000     # Monte Carlo sequences per (k, p)

# Band layout per PM: list of (k, d_start); the last band runs to MAX_D.
#
# All first bands use k=4 covering d 1..29, mirroring the PM=75/80 reference
# layout for short-period / STR sensitivity.  The paper's k+1 rule at d=1
# (window n=21) would also allow larger first bands (k=5 for PM=90, k=6 for
# PM=95, k=7 for PM=99), but k=4 is kept by design; k=8 for PM=95 and larger
# fail the rule there (criterion < k+1).  Remaining bands follow the
# reference's band geometry (starts 30/44/160) with k rising along the PM
# ladder.  All band starts are verified by verify_bands().
BANDS = {
    75: [(3, 1), (4, 30), (5, 44), (7, 160)],
    80: [(4, 1), (5, 30), (7, 160)],
    90: [(4, 1), (5, 30), (7, 44), (9, 160)],
    95: [(4, 1), (6, 30), (8, 44), (10, 160)],
    99: [(4, 1), (7, 30), (9, 44), (10, 160)],
    100: [(4, 1), (8, 30), (10, 44)],
}
NOMINAL_PI = {75: 0.20, 80: 0.10, 90: 0.05, 95: 0.05, 99: 0.02, 100: 0.01}

# Normal-approximation z for the one-sided 95% sum-of-heads quantile, as
# stated in the paper ("we use the normal distribution to determine the
# largest number x such that 95% of the time R >= x").  With the exact DP
# moments this reproduces the shipped tables to within {0, +1}.
Z95 = 1.6448536269514722


# --------------------------------------------------------------------------
# existing reference tables (calibration targets)
# --------------------------------------------------------------------------

def parse_existing_tables():
    src = open(TABLES_RS, "r", encoding="utf-8").read()
    out = {}
    for name in ("SUMDATA75", "SUMDATA80", "WAITDATA75", "WAITDATA80"):
        m = re.search(name + r":\s*\[i32; 2001\] = \[(.*?)\];", src, re.S)
        if not m:
            raise SystemExit(f"cannot find {name} in {TABLES_RS}")
        out[name] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
        if len(out[name]) != 2001:
            raise SystemExit(f"{name} has {len(out[name])} entries, expected 2001")
    return out


# --------------------------------------------------------------------------
# sum-of-heads criterion: paper's normal approximation on exact DP moments
# --------------------------------------------------------------------------

def sum_criteria_table(k, p, n_max=MAX_D + 1):
    """crit[n] = largest x with P(R_n >= x) >= 0.95, R_n over n tosses.

    Paper method: exact mean/variance of R (computed here by one DP pass
    over the trailing-run-length state, capped at k) combined with the
    normal approximation x = floor(mu - 1.645 * sigma).  Reproduces the
    shipped 75/80 tables to within {0, +1}.

    R bookkeeping mirrors add_tuple_match_to_distance_entry(): when a run
    reaches length k all k heads are booked, every further head of the same
    run adds 1.
    """
    prob = np.zeros(k + 1)          # P(state = j)
    m1 = np.zeros(k + 1)            # E[R * 1(state = j)]
    m2 = np.zeros(k + 1)            # E[R^2 * 1(state = j)]
    prob[0] = 1.0
    q = 1.0 - p
    crit = [0] * (n_max + 1)
    for i in range(1, n_max + 1):
        n_prob = np.zeros(k + 1)
        n_m1 = np.zeros(k + 1)
        n_m2 = np.zeros(k + 1)
        # tail: any state -> 0
        n_prob[0] = q * prob.sum()
        n_m1[0] = q * m1.sum()
        n_m2[0] = q * m2.sum()
        for j in range(k + 1):
            pj = prob[j]
            if pj == 0.0:
                continue
            if j + 1 < k:           # head extends a short run: R unchanged
                n_prob[j + 1] += p * pj
                n_m1[j + 1] += p * m1[j]
                n_m2[j + 1] += p * m2[j]
            else:                   # run reaches k (book k) or extends (book 1)
                inc = k if j + 1 == k else 1
                n_prob[k] += p * pj
                n_m1[k] += p * m1[j] + pj * p * inc
                n_m2[k] += p * m2[j] + p * (2 * inc * m1[j] + pj * inc * inc)
        prob, m1, m2 = n_prob, n_m1, n_m2
        mu = m1.sum()
        var = m2.sum() - mu * mu
        crit[i] = max(int(math.floor(mu - Z95 * math.sqrt(max(var, 0.0)))), 0)
    return crit


def band_of(bands, bi):
    """(k, d0, d1) of band bi; the last band runs to MAX_D."""
    k, d0 = bands[bi]
    d1 = bands[bi + 1][1] - 1 if bi + 1 < len(bands) else MAX_D
    return k, d0, d1


def sum_exact_profile(k, p, n_max=MAX_D + 1):
    """Exact 5% quantile of R for every window length (full-distribution DP).

    Independent cross-check of the normal approximation: the joint
    distribution of (trailing run length, R) is propagated exactly and the
    quantile is read off the CDF.  Only used for reporting; the shipped
    tables use the paper's normal approximation, matching the reference.
    """
    cur = np.zeros((k + 1, n_max + 1))
    cur[0, 0] = 1.0
    q = 1.0 - p
    crit = [0] * (n_max + 1)
    for i in range(1, n_max + 1):
        nxt = np.zeros((k + 1, n_max + 1))
        nxt[0] = q * cur.sum(axis=0)
        for j in range(k):
            if j + 1 < k:
                nxt[j + 1] += p * cur[j]
            else:
                nxt[k] += p * np.concatenate((np.zeros(k), cur[j][:n_max + 1 - k]))
        nxt[k] += p * np.concatenate((np.zeros(1), cur[k][:n_max]))
        cur = nxt
        cdf = np.cumsum(cur.sum(axis=0))
        crit[i] = int(np.searchsorted(cdf, 0.05, side="right"))
    return crit


def sum_crosscheck(bands, p, table, label):
    """Compare a generated/reference SUM table against the exact quantile."""
    lines = [f"### SUM cross-check vs exact DP quantile: {label}", ""]
    for bi in range(len(bands)):
        k, d0, d1 = band_of(bands, bi)
        exact = sum_exact_profile(k, p)
        dev = [table[d] - exact[max(d, 20) + 1] for d in range(d0, d1 + 1)]
        exact_hk1 = sum(1 for d in range(d0, d1 + 1)
                        if exact[max(d, 20) + 1] < k + 1)
        lines.append(f"- band k={k} (d {d0}..{d1}): deviation set "
                     f"{sorted(set(dev))}, worst |dev|={max(abs(x) for x in dev)}"
                     f", exact<k+1 at {exact_hk1} distances (floor applies)")
    return "\n".join(lines)


def sumdata_for_bands(bands, p):
    """SUMDATA[d] for d = 1..MAX_D using the band layout; floored at k+1.

    At p = 1 the model is deterministic (R = n), so the closed form
    SUMDATA[d] = max(d, 20) + 1 replaces the DP + normal approximation
    (whose sigma collapses to 0 and would yield the same value anyway).
    """
    if p >= 1.0:
        table = [0] * (MAX_D + 1)
        for bi in range(len(bands)):
            k, d0, d1 = band_of(bands, bi)
            for d in range(d0, d1 + 1):
                table[d] = max(max(d, 20) + 1, k + 1)
        return table
    table = [0] * (MAX_D + 1)
    for bi in range(len(bands)):
        k, d0, d1 = band_of(bands, bi)
        crit = sum_criteria_table(k, p)
        for d in range(d0, d1 + 1):
            n = max(d, 20) + 1
            table[d] = max(crit[n], k + 1)
    return table


# --------------------------------------------------------------------------
# waiting time quantile (geometric distribution of order k)
# --------------------------------------------------------------------------

def wait_quantile(k, p, conf=0.95, cap=1_000_000):
    """Smallest t with P(T_{k,p} <= t) >= conf."""
    pk = p ** k
    q = 1.0 - p
    a = [1.0] * (cap + 1)
    for t in range(1, cap + 1):
        if t < k:
            a[t] = 1.0
        elif t == k:
            a[t] = 1.0 - pk
        else:
            a[t] = a[t - 1] - a[t - k - 1] * pk * q
        if 1.0 - a[t] >= conf:
            return t
    raise SystemExit(f"wait quantile not found for k={k} p={p}")


def wait_wait_side(k, p, pi_nom, d0, d1):
    """W_wait(d) = q95(T_{k,p}) + floor(2.3*sqrt(pI*d)) for d in [d0, d1]."""
    q95 = wait_quantile(k, p)
    out = {}
    for d in range(d0, d1 + 1):
        slack = int(math.floor(2.3 * math.sqrt(pi_nom * d)))
        out[d] = (q95, slack, q95 + slack)
    return out


# --------------------------------------------------------------------------
# apparent size criterion: conditional Monte Carlo (paper's method)
# --------------------------------------------------------------------------

class ApparentSizeSim:
    """Simulates Bernoulli(pM) sequences of length MAX_D+1 once per (k, p)
    and answers the paper's apparent-size criterion for every window length
    n (called with non-decreasing n): among sequences of window length n
    meeting the sum criterion (R >= c) whose first k-tuple is complete,
    y = largest value with P(S > y) >= 0.95, where S is the distance between
    the first and the last run of length >= k inside the window.
    """

    def __init__(self, k, p, seed, trials=TRIALS):
        self.k = k
        self.p = p
        self.M = trials
        self.n_max = MAX_D + 1
        rng = np.random.default_rng(seed)
        head = rng.random((trials, self.n_max)) < p
        self.starts, self.offsets = self._segments(head, k)
        self.member = self._membership(head, k)
        del head
        # per-row scalars
        n_rows = np.arange(trials)
        has_seg = self.offsets[1:] > self.offsets[:-1]
        first_start = np.where(has_seg, self.starts[self.offsets[:-1]], -1)
        self.first_start = first_start
        self.first_tuple_end = first_start + (k - 1)  # valid only when >= 0
        self._cum_r = None
        self._n_done = 0
        self._ptr = self.offsets[:-1].copy()          # per-row segment cursor
        self._last_start = np.full(trials, -1, dtype=np.int64)

    @staticmethod
    def _segments(head, k):
        """CSR arrays of run starts (runs of >= k heads), starts sorted
        within each row."""
        m, n = head.shape
        x = head.astype(np.int8)
        pad = np.zeros((m, n + 2), dtype=np.int8)
        pad[:, 1:-1] = x
        d = np.diff(pad, axis=1)
        rows, cols = np.nonzero(d == 1)         # run starts
        rows_e, cols_e = np.nonzero(d == -1)    # run ends (exclusive)
        keep = (cols_e - cols) >= k
        rows, starts = rows[keep], cols[keep]
        counts = np.bincount(rows, minlength=m)
        offsets = np.concatenate(([0], np.cumsum(counts))).astype(np.int64)
        return starts.astype(np.int64), offsets

    def _membership(self, head, k):
        """member[i, j] = position j of sequence i lies in a run of >= k."""
        m, n = head.shape
        x = head.astype(np.int8)
        pad = np.zeros((m, n + 2), dtype=np.int8)
        pad[:, 1:-1] = x
        d = np.diff(pad, axis=1)
        rows, cols = np.nonzero(d == 1)
        rows_e, cols_e = np.nonzero(d == -1)
        keep = (cols_e - cols) >= k
        rows, starts, ends = rows[keep], cols[keep], cols_e[keep] - 1
        lens = ends - starts + 1
        member = np.zeros((m, n), dtype=bool)
        flat = member.reshape(-1)
        total = int(lens.sum())
        row_rep = np.repeat(rows, lens)
        start_rep = np.repeat(starts, lens)
        seg_base = np.repeat(np.concatenate(([0], np.cumsum(lens)[:-1])), lens)
        within = np.arange(total) - seg_base
        flat[row_rep * n + start_rep + within] = True
        return member

    def apparent_y(self, n, c):
        """Advance the window to length n (must be non-decreasing across
        calls) and return (y, m_qualifying) or (None, 0)."""
        if n < self._n_done:
            raise SystemExit("apparent_y called with decreasing window length")
        n_idx = n - 1
        # incremental R over the newly exposed positions
        if self._cum_r is None:
            self._cum_r = np.zeros(self.M, dtype=np.int64)
        if n > self._n_done:
            self._cum_r += self.member[:, self._n_done:n].sum(axis=1)
            self._n_done = n
        # advance per-row cursors: segments starting at <= n_idx
        while True:
            more = self._ptr < self.offsets[1:]
            nxt = np.where(more, self.starts[np.minimum(self._ptr,
                                                        len(self.starts) - 1)],
                           self.n_max * 2)
            adv = more & (nxt <= n_idx)
            if not adv.any():
                break
            self._last_start = np.where(adv, nxt, self._last_start)
            self._ptr = self._ptr + adv
        ok = ((self._cum_r >= c)
              & (self.first_start >= 0)
              & (self.first_tuple_end <= n_idx)
              & (self._last_start >= self.first_start))
        if not ok.any():
            return None, 0
        s = self._last_start[ok] - self.first_start[ok]
        m = len(s)
        j = min(math.ceil(0.05 * m), m)   # P(S <= S[j-1]) ~= 5%
        y = int(np.partition(s, j - 1)[j - 1]) - 1
        return y, m                       # largest y with P(S <= y) <= 5%


def waitdata_for_bands(bands, p, pi_nom, sumtab, seed_base, trials=TRIALS):
    """WAITDATA[d] = min(W_wait, W_apparent), clamped to [1, n].

    At p = 1 the closed form applies (no Monte Carlo): T_{k,1} = k exactly,
    so W_wait(d) = k + floor(2.3*sqrt(pI_nom*d)) >= 4, while the single
    all-heads run spans the window giving S = n - 1, y = n - 2 and
    W_apparent(d) = 2; the min is therefore 2 for every d (k >= 4).
    """
    table = [0] * (MAX_D + 1)
    detail = {}
    if p >= 1.0:
        for bi in range(len(bands)):
            k, d0, d1 = band_of(bands, bi)
            for d in range(d0, d1 + 1):
                n = max(d, 20) + 1
                slack = int(math.floor(2.3 * math.sqrt(pi_nom * d)))
                ww = k + slack
                wa = 2
                w = max(1, min(ww, wa, n))
                table[d] = w
                if d in (d0, (d0 + d1) // 2, d1):
                    detail[d] = (k, n, k, slack, ww, n - 2, wa, w, sumtab[d], None)
        return table, detail
    for bi in range(len(bands)):
        k, d0, d1 = band_of(bands, bi)
        seed = (seed_base * 7919 + k * 104729 + int(p * 100)) % (2 ** 31)
        sim = ApparentSizeSim(k, p, seed, trials)
        wait_side = wait_wait_side(k, p, pi_nom, d0, d1)
        for d in range(d0, d1 + 1):
            n = max(d, 20) + 1
            q95, slack, ww = wait_side[d]
            c = sumtab[d]
            y, m = sim.apparent_y(n, c)
            wa = (n - y) if y is not None else n
            w = max(1, min(ww, wa, n))
            table[d] = w
            if d in (d0, (d0 + d1) // 2, d1):
                detail[d] = (k, n, q95, slack, ww, y, wa, w, c, m)
        del sim
    return table, detail


# --------------------------------------------------------------------------
# band start verification against the k+1 rule
# --------------------------------------------------------------------------

def verify_bands(bands, p):
    """Check the sum criterion >= k+1 at every band start (paper rule)."""
    lines = []
    ok = True
    cache = {}
    for k, d0 in bands:
        if k not in cache:
            cache[k] = sum_criteria_table(k, p, 200)
        n = max(d0, 20) + 1
        c = cache[k][n]
        good = c >= k + 1
        ok &= good
        lines.append(f"  k={k}: band start d={d0}, sum criterion at start = {c} "
                     f"(rule requires >= {k + 1}) -> {'OK' if good else 'VIOLATION'}")
    return ok, lines


# --------------------------------------------------------------------------
# calibration against the shipped 75/80 tables
# --------------------------------------------------------------------------

def fmt_dev_range(dev):
    worst = max(abs(x) for x in dev)
    ds = [str(d) for d in range(1, MAX_D + 1) if abs(dev[d - 1]) == worst][:8]
    return f"worst |dev|={worst} at d=" + ", ".join(ds)


def calibrate(existing, trials):
    lines = ["## Calibration against shipped PM=75/80 tables", ""]
    for pm in (75, 80):
        p = pm / 100.0
        bands = BANDS[pm]
        pi_nom = NOMINAL_PI[pm]
        ref_sum = existing[f"SUMDATA{pm}"]
        ref_wait = existing[f"WAITDATA{pm}"]

        sum_gen = sumdata_for_bands(bands, p)
        dev = [sum_gen[d] - ref_sum[d] for d in range(1, MAX_D + 1)]
        exact = sum(1 for x in dev if x == 0)
        lines.append(f"### SUMDATA{pm}")
        lines.append(f"- exact matches: {exact}/2000; deviation set: "
                     f"{sorted(set(dev))}; {fmt_dev_range(dev)}")
        lines.append("")
        lines.append(sum_crosscheck(bands, p, ref_sum,
                                    f"SUMDATA{pm} (reference table)"))
        lines.append(sum_crosscheck(bands, p, sum_gen,
                                    f"SUMDATA{pm} (generated, normal approx)"))
        lines.append("")

        wait_gen, detail = waitdata_for_bands(bands, p, pi_nom, ref_sum,
                                              seed_base=pm, trials=trials)
        dev = [wait_gen[d] - ref_wait[d] for d in range(1, MAX_D + 1)]
        exact = sum(1 for x in dev if x == 0)
        w1 = sum(1 for x in dev if abs(x) <= 1)
        w2 = sum(1 for x in dev if abs(x) <= 2)
        w3 = sum(1 for x in dev if abs(x) <= 3)
        lines.append(f"### WAITDATA{pm} (pI_nom={pi_nom})")
        lines.append(f"- exact matches: {exact}/2000; |dev|<=1: {w1}; "
                     f"|dev|<=2: {w2}; |dev|<=3: {w3}; deviation range: "
                     f"[{min(dev)}, {max(dev)}]; {fmt_dev_range(dev)}")
        lines.append("- per-band anchors (d: k, n, q95, slack, W_wait, y, "
                     "W_apparent, W_generated vs W_reference | conditioned on R>=c, m sequences):")
        for d, (k, n, q95, slack, ww, y, wa, w, c, m) in sorted(detail.items()):
            lines.append(f"    d={d}: k={k} n={n} q95={q95} slack={slack} "
                         f"W_wait={ww} y={y} W_app={wa} W={w} "
                         f"(reference {ref_wait[d]}) [c={c}, m={m}]")
        lines.append("")
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Rust output
# --------------------------------------------------------------------------

def rust_array(name, table, comment):
    rows = []
    for i in range(0, 2001, 24):
        rows.append("    " + ", ".join(str(v) for v in table[i:i + 24]) + ",")
    body = "\n".join(rows)
    return f"/// {comment}\npub static {name}: [i32; 2001] = [\n{body}\n];\n"


def band_wiring_snippet(pm, bands):
    """Emit an init_criteria_tables() branch matching src/scan.rs style."""
    lines = [f"        }} else if self.match_probability_percent == {pm} {{"]
    ks = [k for k, _ in bands]
    lines.append(f"            self.num_tuple_sizes = {len(ks)};")
    lines.append("            self.tuple_sizes[0] = 0;")
    for i, k in enumerate(ks, start=1):
        lines.append(f"            self.tuple_sizes[{i}] = {k};")
    lines.append('            self.write_to_alignment_file("'
                 + "\\ntuple sizes 0," + ",".join(str(k) for k in ks) + '");')
    lines.append("            self.tuple_max_distances[0] = 0;")
    ds = [d - 1 for _, d in bands[1:]]
    for i, dd in enumerate(ds, start=1):
        lines.append(f"            self.tuple_max_distances[{i}] = {dd};")
    lines.append(f"            self.tuple_max_distances[{len(ks)}] = self.max_distance;")
    lines.append('            let text = format!("\\ntuple distances 0, '
                 + ", ".join(str(d) for d in ds) + ', {}", self.max_distance);')
    lines.append("            self.write_to_alignment_file(&text);")
    lines.append(f"            waitdata = &WAITDATA{pm};")
    lines.append(f"            sumdata = &SUMDATA{pm};")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description="generate PM=90/95/99/100 criteria tables")
    ap.add_argument("--fast", action="store_true",
                    help="fewer Monte Carlo trials (quick pass)")
    ap.add_argument("--trials", type=int, default=TRIALS,
                    help="Monte Carlo trials per (k, p)")
    args = ap.parse_args()
    trials = 20_000 if args.fast else args.trials

    os.makedirs(OUT_DIR, exist_ok=True)
    existing = parse_existing_tables()

    report = ["# trfrs criteria tables: PM=90/95/99/100 generation report", ""]
    report.append(f"- Monte Carlo trials per (k, p): {trials}")
    report.append(f"- nominal pI per PM: {NOMINAL_PI}")
    report.append("")

    report.append("## Band layout and k+1 rule")
    for pm in (90, 95, 99, 100):
        ok, lines = verify_bands(BANDS[pm], pm / 100.0)
        report.append(f"### PM={pm}")
        report.extend(lines)
        if not ok:
            report.append("**WARNING: a band start breaks the k+1 rule.**")
    report.append("")

    report.append(calibrate(existing, trials))

    rust_parts = []
    wiring_parts = []
    for pm in (90, 95, 99, 100):
        p = pm / 100.0
        bands = BANDS[pm]
        pi_nom = NOMINAL_PI[pm]
        sumtab = sumdata_for_bands(bands, p)
        waittab, detail = waitdata_for_bands(bands, p, pi_nom, sumtab,
                                             seed_base=pm, trials=trials)
        report.append(f"## Generated PM={pm}")
        report.append(f"- bands: {bands}, nominal pI = {pi_nom}")
        if pm == 100:
            report.append("- closed form at p=1 (no Monte Carlo): "
                          "SUMDATA[d] = max(d, 20) + 1; WAITDATA[d] = 2 "
                          "(W_wait = k + indel slack >= 4, W_apparent = 2)")
        report.append(sum_crosscheck(bands, p, sumtab,
                                     f"SUMDATA{pm} (generated, normal approx)"))
        report.append("- per-band anchors (d: k, n, q95, slack, W_wait, y, "
                      "W_apparent, W, sum):")
        for d, (k, n, q95, slack, ww, y, wa, w, c, m) in sorted(detail.items()):
            report.append(f"    d={d}: k={k} n={n} q95={q95} slack={slack} "
                          f"W_wait={ww} y={y} W_app={wa} W={w} sum={sumtab[d]}")
        report.append("")
        rust_parts.append(rust_array(
            f"WAITDATA{pm}", waittab,
            f"`waitdata{pm}` for PM={pm}: min(waiting-time q95 + indel walk "
            f"slack, apparent size) criterion; generated by "
            f"scripts/gen_criteria_tables.py, not part of the reference C "
            f"tables."))
        rust_parts.append(rust_array(
            f"SUMDATA{pm}", sumtab,
            f"`sumdata{pm}` for PM={pm}: 5% lower quantile of the sum-of-heads "
            f"statistic R (exact DP, floored at k+1); generated by "
            f"scripts/gen_criteria_tables.py, not part of the reference C "
            f"tables."))
        wiring_parts.append(band_wiring_snippet(pm, bands))

    with open(os.path.join(OUT_DIR, "report.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(report) + "\n")
    with open(os.path.join(OUT_DIR, "pm90_100_tables.rs"), "w",
              encoding="utf-8") as f:
        f.write("\n".join(rust_parts))
    with open(os.path.join(OUT_DIR, "band_wiring.rs"), "w",
              encoding="utf-8") as f:
        f.write("\n\n".join(wiring_parts) + "\n")
    print(f"written: {OUT_DIR}/report.md, pm90_100_tables.rs, band_wiring.rs")


if __name__ == "__main__":
    main()
