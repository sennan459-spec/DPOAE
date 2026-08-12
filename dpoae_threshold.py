#!/usr/bin/env python3
"""
dpoae_threshold.py
==================

Read a TDT BioSigRZ ".arf" DPOAE file (the multi-trace kind: 7 frequencies x
13 levels) and produce a table of, for each test frequency, the threshold: the
quietest stimulus level (dB) at which a spectral peak is still detected, reading
down from the loudest level.

Detection method (exactly as specified):
  1. For each trace, predict the point of the target tone:
         exact = target_freq / (sample_rate / (n_points - 1)) + 1
     The exact (unrounded) point is reported for reference; the FLOORED point
     is what is read and used. No peak search is performed.
     The default target tone is the distortion product 2*F1 - F2 (the actual
     otoacoustic emission, whose peak fades with level).  Use --target F1 to use
     the lower primary instead (always present, so it pins to the lowest level).
  2. Take the ACTUAL point (for DP, derived from the F1/F2 actual points), and
     compare the value there to the AVERAGE of the window running BACK points
     before to FWD points after it (default 4 before, 5 after), point excluded. Both are plain statistics of the
     dB values (SD is the sample SD, n-1).
  3. If (peak - average) >= DELTA (default 3 dB) the trace is a "Yes"
     (a distinct peak is present), otherwise "No".
  4. For each frequency, read DOWN from the loudest level: walk down while the
     trace stays "Yes" and stop at the first "No". The threshold is the quietest
     level of that unbroken run. If the loudest level is already "No" there is
     no response, reported as the loudest level tested and flagged in the CSV.

Output: a CSV with one row per frequency (Frequency_Hz, Threshold_dB, Response),
plus an optional per-trace detail CSV.

Usage:
    python dpoae_threshold.py INPUT.arf [OUTPUT.csv]
                              [--target F1|DP] [--back 4] [--fwd 5] [--delta 3]
                              [--detail DETAIL.csv]

No third-party dependencies (standard library only).
"""

import struct
import csv
import math
import sys
import argparse
from collections import Counter, defaultdict

# ---- Fixed layout of this BioSigRZ DPOAE ".arf" format --------------------
HEADER_FIELDS = 0x326      # byte offset of the per-record offset table (uint32 * nrecs)
OFF_NRECS     = 4          # int16: number of records
OFF_NPTS      = 18         # int16 (within record): number of spectrum points
OFF_FS        = 24         # float32 (within record): acquisition sample rate (Hz)
OFF_LEVEL     = 62         # float32: stimulus Level (dB) -- the swept variable
OFF_AUDFREQ   = 66         # float32: nominal test frequency (geom. mean of primaries)
OFF_F1        = 78         # float32: F1 (lower primary, Hz)
OFF_F2        = 82         # float32: F2 (upper primary, Hz)


def _f32(buf, off):
    return struct.unpack_from('<f', buf, off)[0]


def _i16(buf, off):
    return struct.unpack_from('<h', buf, off)[0]


def read_arf(path):
    """Parse the .arf file into a list of per-record dicts."""
    with open(path, 'rb') as fh:
        data = fh.read()

    nrecs = _i16(data, OFF_NRECS)
    if nrecs <= 0 or nrecs > 100000:
        raise ValueError("Unexpected record count (%d) -- is this a BioSigRZ .arf file?" % nrecs)

    # Per-record DATA offsets (the spectrum sits at the END of each record block).
    table = list(struct.unpack_from('<%dI' % nrecs, data, HEADER_FIELDS))
    bounds = table + [len(data)]
    rec_bytes = [data[bounds[i]:bounds[i + 1]] for i in range(nrecs)]

    # Number of spectrum points (constant across the file).
    npts = _i16(rec_bytes[0], OFF_NPTS) or 2048

    # Header size is constant within a file; the one oddball record (a duplicate
    # preview sweep) is longer, so derive the header from the MOST COMMON length.
    common_len = Counter(len(c) for c in rec_bytes).most_common(1)[0][0]
    header_bytes = common_len - npts * 4
    if header_bytes < 0:
        raise ValueError("Could not determine spectrum offset (header_bytes=%d)." % header_bytes)

    records = []
    for idx, c in enumerate(rec_bytes):
        if len(c) != common_len:
            continue  # skip the oversized duplicate "preview" sweep -> 91 real traces
        spec = list(struct.unpack_from('<%df' % npts, c, header_bytes))
        records.append({
            'index':   idx,
            'level':   _f32(c, OFF_LEVEL),
            'audfreq': _f32(c, OFF_AUDFREQ),
            'f1':      _f32(c, OFF_F1),
            'f2':      _f32(c, OFF_F2),
            'fs':      _f32(c, OFF_FS),
            'npts':    npts,
            'spectrum': spec,
        })
    return records


def spacing(fs, npts):
    """Hz per point: the export maps points 1..N across 0..fs, i.e. N-1 intervals."""
    return fs / (npts - 1)


def prominence_at(spectrum, center, back, fwd, delta):
    """Compare the peak to the average of the points within `radius` of it,
    excluding the peak itself. Plain arithmetic mean of the dB values. The SD
    (sample SD, n-1) of the same points is returned for reference only -- the
    test compares the peak to the AVERAGE.
    Yes when peak - average >= delta.
    Returns (is_peak, peak - average, average, sd, n)."""
    lo = max(0, center - back)
    hi = min(len(spectrum) - 1, center + fwd)
    peak = spectrum[center]
    side = [spectrum[k] for k in range(lo, hi + 1) if k != center]
    if not side:
        return False, 0.0, peak, 0.0, 0
    n = len(side)
    avg = sum(side) / n
    sd = math.sqrt(sum((v - avg) ** 2 for v in side) / (n - 1)) if n > 1 else 0.0
    prom = peak - avg
    return (prom >= delta), prom, avg, sd, n


def peak_point(spectrum, freq_hz, fs, npts):
    """The PREDICTED point for a frequency, as (exact, used).
    `exact` is the unrounded position (display only); `used` is the floored
    point that is actually read and used in every calculation.
    No peak search is performed."""
    est_idx = freq_hz / spacing(fs, npts)        # 0-indexed, fractional
    c = max(0, min(npts - 1, int(est_idx)))      # floor (est_idx is positive)
    return est_idx + 1, c + 1                     # (exact point, used point)


def actual_point(spectrum, freq_hz, fs, npts, back, fwd):
    """Where the largest value actually sits in the window around the predicted
    point. DISPLAY ONLY -- never used in the detection maths."""
    c = peak_point(spectrum, freq_hz, fs, npts)[1] - 1
    lo, hi = max(0, c - back), min(npts - 1, c + fwd)
    best = max(range(lo, hi + 1), key=lambda i: spectrum[i])
    return best + 1


def dp_actual_point(f1_actual, f2_actual, npts):
    """The 2F1-F2 actual point, derived from the F1 and F2 actual points:
        2*(F1_actual - 1) - (F2_actual - 1) + 1
    (i.e. 2*f1 - f2 on 0-indexed positions, then back to 1-indexed).
    DISPLAY ONLY -- never used in the detection maths."""
    p = 2 * (f1_actual - 1) - (f2_actual - 1) + 1
    return max(1, min(npts, p))


def analyze(records, target='DP', back=4, fwd=5, delta=3.0):
    """Return (thresholds, detail_rows)."""
    by_freq = defaultdict(list)
    detail = []
    for r in records:
        res = spacing(r['fs'], r['npts'])
        f1_exact, f1_pt = peak_point(r['spectrum'], r['f1'], r['fs'], r['npts'])
        f2_exact, f2_pt = peak_point(r['spectrum'], r['f2'], r['fs'], r['npts'])
        dp_hz = 2 * r['f1'] - r['f2']
        dp_exact, dp_pt = peak_point(r['spectrum'], dp_hz, r['fs'], r['npts'])
        dp_amp = r['spectrum'][dp_pt - 1]        # amplitude at the predicted DP point
        f1_actual = actual_point(r['spectrum'], r['f1'], r['fs'], r['npts'], back, fwd)
        f2_actual = actual_point(r['spectrum'], r['f2'], r['fs'], r['npts'], back, fwd)
        dp_actual = dp_actual_point(f1_actual, f2_actual, r['npts'])
        # The point is the ACTUAL point (DP derived from the F1/F2 actual points).
        if target.upper() == 'DP':
            tgt, center = dp_hz, dp_actual - 1
        else:
            tgt, center = r['f1'], f1_actual - 1
        is_peak, prom, avg, sd, nside = prominence_at(r['spectrum'], center, back, fwd, delta)
        freq = round(r['audfreq'])
        by_freq[freq].append((r['level'], is_peak))
        detail.append({
            'record': r['index'], 'frequency_Hz': freq, 'level_dB': r['level'],
            'target_Hz': round(tgt, 1), 'point': center + 1,
            'peak_dB': round(r['spectrum'][center], 3),
            'avg_dB': round(avg, 3),
            'sd_dB': round(sd, 3),
            'n_in_window': nside,
            'peak_minus_avg_dB': round(prom, 3), 'peak': 'Yes' if is_peak else 'No',
            'F1_pred_point_exact': round(f1_exact, 3), 'F1_point_used': f1_pt,
            'F1_actual_point': f1_actual,
            'F2_pred_point_exact': round(f2_exact, 3), 'F2_point_used': f2_pt,
            'F2_actual_point': f2_actual,
            'DP_pred_point_exact': round(dp_exact, 3), 'DP_point_used': dp_pt,
            'DP_actual_point': dp_actual,
            'DP_amplitude_dB': round(dp_amp, 3),
        })

    # Threshold rule: start at the LOUDEST level and walk down while the DP
    # stays detected; the threshold is the quietest level of that unbroken run.
    # A plain "lowest level with any Yes" rule would latch onto stray noise
    # crossings far below the real edge. If the loudest level itself is not
    # detected there is no response, reported as the loudest level tested
    # (a censored ">= max" value) and flagged in no_response.
    thresholds, no_response = {}, {}
    for freq, items in by_freq.items():
        ladder = sorted(items, key=lambda t: -t[0])      # loud -> quiet
        if not ladder:
            thresholds[freq] = None
            continue
        loudest = ladder[0][0]
        if not ladder[0][1]:
            no_response[freq] = True
            thresholds[freq] = loudest
            continue
        last = loudest
        for lvl, ok in ladder:
            if ok:
                last = lvl
            else:
                break
        thresholds[freq] = last
    return thresholds, detail, no_response


def main(argv=None):
    p = argparse.ArgumentParser(description="DPOAE per-frequency detection threshold from a BioSigRZ .arf file.")
    p.add_argument('input', help='input .arf file')
    p.add_argument('output', nargs='?', default=None, help='output CSV (default: <input>_thresholds.csv)')
    p.add_argument('--target', choices=['F1', 'DP'], default='DP',
                   help="tone to test for a peak: DP = distortion product 2*f1-f2 (default, the actual "
                        "emission); F1 = lower primary (always present, so it pins to the lowest level)")
    p.add_argument('--back', type=int, default=4, help='window points before the actual point (default 4)')
    p.add_argument('--fwd', type=int, default=5, help='window points after the actual point (default 5)')
    p.add_argument('--delta', type=float, default=3.0, help='min (peak - average) to count as a peak, in dB (default 3)')
    p.add_argument('--detail', default=None, help='optional path to also write a per-trace detail CSV')
    args = p.parse_args(argv)

    out = args.output or (args.input.rsplit('.', 1)[0] + '_thresholds.csv')

    records = read_arf(args.input)
    thresholds, detail, no_response = analyze(records, args.target, args.back, args.fwd, args.delta)

    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['Frequency_Hz', 'Threshold_dB', 'Response'])
        for freq in sorted(thresholds):
            t = thresholds[freq]
            w.writerow([freq, '' if t is None else int(t),
                        'no response' if no_response.get(freq) else 'response'])

    if args.detail:
        with open(args.detail, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(detail[0].keys()))
            w.writeheader()
            w.writerows(detail)

    # Console summary
    print("Target tone : %s" % args.target)
    print("Window      : %d before, %d after the actual point (point excluded)   Criterion : peak-avg >= %g dB" % (args.back, args.fwd, args.delta))
    print("Records read: %d" % len(records))
    print("\nFrequency (Hz)   Threshold")
    for freq in sorted(thresholds):
        t = thresholds[freq]
        if t is None:
            s_ = '(none)'
        elif no_response.get(freq):
            s_ = '>= %g dB (no response)' % t
        else:
            s_ = '%g dB' % t
        print("  %8d        %s" % (freq, s_))
    print("\nWrote: %s" % out)
    if args.detail:
        print("Wrote: %s" % args.detail)


if __name__ == '__main__':
    main()