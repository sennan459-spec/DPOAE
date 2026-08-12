# DPOAE Threshold Reader

A single-page, no-build website that reads a TDT **BioSigRZ `.arf`** DPOAE file
in the browser and reports, for each test frequency, the **minimum stimulus level
(dB)** at which a spectral peak is detected. Everything runs locally — the file is
never uploaded.

## Files

| File | What it is |
|------|------------|
| `index.html` | The page structure |
| `styles.css` | All styling |
| `app.js` | Binary `.arf` parsing, peak detection, rendering, CSV export |

Drag all three into the same folder in VS Code.

## Run it

**Easiest:** double-click `index.html`, or right-click → *Open with* → your browser.
It works straight from the file system; no server needed.

**With live reload (recommended while editing):**
1. In VS Code, install the **Live Server** extension (by Ritwick Dey).
2. Right-click `index.html` → **Open with Live Server**.

> The page links Google Fonts for a nicer display face. If you're offline it falls
> back to system fonts automatically — everything still works.

## How detection works

For each trace the app finds the spectral bin of a target tone:

```
point = floor( target_Hz / (sample_rate / (n_points - 1)) ) + 1
```

The actual peak is then the largest value among that point and the **3 points in
front** of it. The trace is marked as a peak ("lit" cell) when

```
peak − average(points within RADIUS of the peak, peak excluded) >= Δ
```

with RADIUS defaulting to 5 and Δ to 3 dB (the average is a plain arithmetic mean
of the dB values).

For each frequency, the threshold is read **down from the loudest level**: walk
down while the peak stays detected and stop at the first gap; the threshold is the
quietest level of that unbroken run. If the loudest level itself isn't detected,
there is **no response**, reported as `>= <loudest level>`.

### Target tone

- **DP (2·f1 − f2)** (default): the distortion product the cochlea actually
  generates. Its peak fades as the level drops, so it gives frequency-dependent
  thresholds — a real DP-gram.
- **F1 primary**: the lower stimulus tone. Because it's physically played into the
  ear, its peak is always present, so the threshold lands at the lowest tested level
  for every frequency. Useful only as a stimulus-presence check.

Both the window size and Δ are adjustable in the UI.

## Output

- **Detection matrix** — frequencies (rows) × levels (columns); lit cells passed the
  test, the ringed cell is the threshold. Click any cell to see its spectrum with the
  search window drawn on it.
- **Thresholds table** + **Download CSV** (`Frequency_Hz, Threshold_dB, Response`).
- **Detail CSV** — one row per trace (record, frequency, level, target Hz, peak
  point, peak dB, average dB, peak − average, Yes/No).

## Expected input

The multi-trace DPOAE `.arf` format: seven frequencies, each stepped across a range
of levels. Field offsets and the spectrum block are read directly from the binary.