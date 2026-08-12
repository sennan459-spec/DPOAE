/* ============================================================
   DPOAE Threshold Reader
   Parses a TDT BioSigRZ ".arf" DPOAE file in the browser and
   reports, per frequency, the minimum level at which a spectral
   peak is detected. No dependencies, no build step, no uploads.
   ============================================================ */
(function () {
  "use strict";

  // ---- fixed layout of the .arf record format ----
  var TBL = 0x326, O_NPTS = 18, O_FS = 24, O_LVL = 62, O_AUD = 66, O_F1 = 78, O_F2 = 82;

  var state = { records: null, result: null, selected: null };

  // ---------- binary parsing ----------
  function readCString(dv, off, maxlen) {
    var s = "";
    for (var i = 0; i < maxlen; i++) {
      var b = dv.getUint8(off + i);
      if (b === 0) break;
      if (b >= 32 && b < 127) s += String.fromCharCode(b);
    }
    return s;
  }

  function parseArf(buffer) {
    var dv = new DataView(buffer);
    var nrecs = dv.getInt16(4, true);
    if (nrecs <= 0 || nrecs > 100000)
      throw new Error("This doesn't look like a BioSigRZ .arf file (record count = " + nrecs + ").");

    var off = [], i;
    for (i = 0; i < nrecs; i++) off.push(dv.getUint32(TBL + i * 4, true));
    var bounds = off.concat([buffer.byteLength]);
    var lens = [];
    for (i = 0; i < nrecs; i++) lens.push(bounds[i + 1] - bounds[i]);

    var npts = dv.getInt16(off[0] + O_NPTS, true) || 2048;

    // header size is constant within a file; the lone oversized record (a
    // duplicate preview sweep) is ignored by using the most common length.
    var counts = {}, commonLen = lens[0], best = -1;
    for (i = 0; i < lens.length; i++) { counts[lens[i]] = (counts[lens[i]] || 0) + 1; }
    for (var L in counts) { if (counts[L] > best) { best = counts[L]; commonLen = +L; } }
    var header = commonLen - npts * 4;
    if (header < 0) throw new Error("Could not locate the spectrum block in this file.");

    // Subject ID lives in the group header (a null-terminated string at +6).
    var gh = dv.getUint32(6, true);
    var subject = readCString(dv, gh + 6, 32);

    var records = [];
    for (i = 0; i < nrecs; i++) {
      // Keep only full-size traces. The one oversized record is a duplicate
      // "preview" sweep, so this yields the 91 real traces.
      if (lens[i] !== commonLen) continue;
      var s = off[i];
      var spec = new Float32Array(npts);
      for (var k = 0; k < npts; k++) spec[k] = dv.getFloat32(s + header + k * 4, true);
      records.push({
        index: i,
        subject: subject,
        level: dv.getFloat32(s + O_LVL, true),
        audfreq: Math.round(dv.getFloat32(s + O_AUD, true)),
        f1: dv.getFloat32(s + O_F1, true),
        f2: dv.getFloat32(s + O_F2, true),
        fs: dv.getFloat32(s + O_FS, true),
        npts: npts,
        spectrum: spec
      });
    }
    if (!records.length) throw new Error("No readable traces found in this file.");
    return records;
  }

  // ---------- detection ----------
  // Point spacing: the export maps points 1..N across 0..fs Hz, i.e. N-1
  // intervals, so the spacing is fs/(N-1) Hz per point.
  function spacing(r) { return r.fs / (r.npts - 1); }
  function targetHz(r, target) { return target === "DP" ? (2 * r.f1 - r.f2) : r.f1; }

  // Estimated point (1-indexed) for a frequency, and the actual peak point
  // (max amplitude) found within a 3-point radius of that estimate.
  // The point a frequency is predicted to land on. `exact` is the unrounded
  // position (display only); `point` is the floored point that is actually
  // read and used in every calculation. No peak search.
  function peakPoint(r, freqHz) {
    var estIdx = freqHz / spacing(r);          // 0-indexed, fractional
    var c = Math.max(0, Math.min(r.npts - 1, Math.floor(estIdx)));  // round DOWN
    return { exact: estIdx + 1, point: c + 1, db: r.spectrum[c], hz: c * spacing(r) };
  }

  // Where the largest value actually sits within the window around the
  // predicted point. DISPLAY ONLY — never used in the detection maths.
  function actualPoint(r, freqHz, back, fwd) {
    var c = peakPoint(r, freqHz).point - 1;
    var lo = Math.max(0, c - back), hi = Math.min(r.npts - 1, c + fwd);
    var best = lo, bv = r.spectrum[lo];
    for (var k = lo + 1; k <= hi; k++) {
      if (r.spectrum[k] > bv) { bv = r.spectrum[k]; best = k; }
    }
    return { point: best + 1, db: bv, hz: best * spacing(r), offset: best - c };
  }

  // The 2F1-F2 actual point, derived from the F1 and F2 actual points:
  //   2*(F1_actual - 1) - (F2_actual - 1) + 1
  // (i.e. 2*f1 - f2 done on 0-indexed positions, then back to 1-indexed).
  // DISPLAY ONLY — never used in the detection maths.
  function dpActualPoint(r, a1, a2) {
    var p = 2 * (a1.point - 1) - (a2.point - 1) + 1;
    p = Math.max(1, Math.min(r.npts, p));
    return { point: p, db: r.spectrum[p - 1], hz: (p - 1) * spacing(r) };
  }

  function detect(r, target, back, fwd, delta) {
    // The point is the ACTUAL point for the target. For DP the actual point is
    // derived from the F1/F2 actual points: 2*(F1a-1) - (F2a-1) + 1.
    var tgt = (target === "DP") ? (2 * r.f1 - r.f2) : r.f1;
    var center;
    if (target === "DP") {
      var a1 = actualPoint(r, r.f1, back, fwd);
      var a2 = actualPoint(r, r.f2, back, fwd);
      center = dpActualPoint(r, a1, a2).point - 1;   // 0-indexed actual 2F1-F2 point
    } else {
      center = actualPoint(r, r.f1, back, fwd).point - 1;   // 0-indexed actual F1 point
    }
    // Window: `back` points before and `fwd` points after the actual point,
    // excluding the point itself. The average and SD are plain statistics of
    // the dB values in that window (SD is the sample SD, n-1). The SD is
    // reported for reference only -- the test compares the peak to the AVERAGE.
    // Yes when peak - average >= delta.
    var lo = Math.max(0, center - back), hi = Math.min(r.npts - 1, center + fwd);
    var mx = r.spectrum[center];
    var sum = 0, n = 0;
    for (var k = lo; k <= hi; k++) {
      if (k === center) continue;              // exclude the point itself
      sum += r.spectrum[k]; n++;
    }
    var avg = n ? sum / n : mx;
    var sd = 0;
    if (n > 1) {
      var ss = 0;
      for (var j = lo; j <= hi; j++) {
        if (j === center) continue;
        var dv2 = r.spectrum[j] - avg; ss += dv2 * dv2;
      }
      sd = Math.sqrt(ss / (n - 1));
    }
    var baseline = avg;                        // what the peak is compared against
    var prom = mx - baseline;                  // Yes when peak - avg >= delta
    return { tgt: tgt, center: center, lo: lo, hi: hi + 1, max: mx, avg: avg,
             sd: sd, n: n, baseline: baseline, prom: prom, ok: prom >= delta };
  }

  function analyze(records, opts) {
    var freqs = [], levels = [], byKey = {}, byFreq = {};
    records.forEach(function (r) {
      var d = detect(r, opts.target, opts.back, opts.fwd, opts.delta);
      if (freqs.indexOf(r.audfreq) < 0) freqs.push(r.audfreq);
      if (levels.indexOf(r.level) < 0) levels.push(r.level);
      var key = r.audfreq + "|" + r.level;
      // keep the strongest of any duplicate (freq,level)
      if (!byKey[key] || d.prom > byKey[key].prom) byKey[key] = { r: r, d: d };
      (byFreq[r.audfreq] = byFreq[r.audfreq] || []).push({ level: r.level, ok: d.ok });
    });
    freqs.sort(function (a, b) { return a - b; });
    levels.sort(function (a, b) { return b - a; });   // loud -> quiet

    // Threshold rule: start at the LOUDEST level and walk down while the DP
    // stays detected; the threshold is the quietest level of that unbroken run.
    // This ignores stray noise crossings far below the real edge, which a
    // plain "lowest level with any Yes" rule would wrongly latch onto.
    // If the loudest level itself isn't detected there is no response, which is
    // reported as the loudest level tested (a censored ">= max" value).
    var thresholds = {}, noResponse = {};
    freqs.forEach(function (f) {
      var ladder = levels.filter(function (lv) { return byKey[f + "|" + lv]; });
      if (!ladder.length) { thresholds[f] = null; return; }
      var loudest = ladder[0];
      if (!byKey[f + "|" + loudest].d.ok) {     // no response at all
        noResponse[f] = true;
        thresholds[f] = loudest;
        return;
      }
      var last = loudest;
      for (var i = 0; i < ladder.length; i++) {
        if (byKey[f + "|" + ladder[i]].d.ok) last = ladder[i];
        else break;
      }
      thresholds[f] = last;
    });
    return { freqs: freqs, levels: levels, byKey: byKey,
             thresholds: thresholds, noResponse: noResponse };
  }

  // ---------- formatting helpers ----------
  function fmtFreq(hz) { return hz >= 1000 ? (hz / 1000) + "k" : "" + hz; }
  function fmtNum(x, dec) {
    if (dec == null) return (Math.round(x) === x) ? String(x) : String(x);
    return x.toFixed(dec);
  }

  function opts() {
    return {
      target: document.querySelector('input[name="target"]:checked').value,
      back: Math.max(0, parseInt($("winback").value, 10) || 0),
      fwd: Math.max(0, parseInt($("winfwd").value, 10) || 0),
      delta: parseFloat($("delta").value) || 0
    };
  }
  function $(id) { return document.getElementById(id); }

  // ---------- rendering ----------
  function render() {
    if (!state.records) return;
    var o = opts();
    var res = analyze(state.records, o);
    state.result = res;
    state.selected = null;

    $("results").hidden = false;
    $("emptyhelp").hidden = true;

    renderMatrix(res, o);
    renderTable(res);
    drawScopeIdle();
    $("params").hidden = true;
    $("scope-title").textContent = "Spectrum";
    $("scope-meta").textContent = "Pick a cell in the matrix to inspect its trace.";
  }

  function intensity(prom, delta) {
    // map prominence above the threshold delta to 0.45..1 brightness
    var t = (prom - delta) / 30; if (t < 0) t = 0; if (t > 1) t = 1;
    return 0.45 + 0.55 * t;
  }

  function renderMatrix(res, o) {
    var m = $("matrix");
    m.innerHTML = "";
    m.style.setProperty("--cols", res.levels.length);

    // header row: corner + level labels
    m.appendChild(el("div", "m-corner"));
    res.levels.forEach(function (lv) {
      m.appendChild(el("div", "m-coltop", lv));
    });

    res.freqs.forEach(function (f, ri) {
      var lab = el("div", "m-rowlab");
      lab.innerHTML = fmtFreq(f) + "<small>Hz</small>";
      m.appendChild(lab);

      res.levels.forEach(function (lv, ci) {
        var entry = res.byKey[f + "|" + lv];
        var c = el("div", "cell");
        if (!entry) { c.className = "cell empty"; m.appendChild(c); return; }
        var d = entry.d;
        c.tabIndex = 0;
        c.setAttribute("role", "button");
        c.dataset.freq = f; c.dataset.level = lv;
        var peakDb = d.max, avgDb = d.avg;   // peak & window average (the two compared)
        c.title = fmtFreq(f) + "Hz · " + lv + "dB · peak " + peakDb.toFixed(3)
                + " dB · avg " + d.avg.toFixed(3) + " dB · SD " + d.sd.toFixed(3)
                + " dB · peak−avg=" + d.prom.toFixed(3);
        c.innerHTML = '<span class="pk">' + peakDb.toFixed(3) + '</span>'
                    + '<span class="nd">' + avgDb.toFixed(3) + '</span>';
        if (d.ok) {
          c.classList.add("on");
          c.style.background = "rgba(72,201,184," + intensity(d.prom, o.delta).toFixed(3) + ")";
        }
        if (res.thresholds[f] === lv && !res.noResponse[f]) c.classList.add("thr");
        if (!prefersReduced()) c.style.animationDelay = (ri * 28 + ci * 10) + "ms";
        c.addEventListener("click", function () { selectCell(f, lv, c); });
        c.addEventListener("keydown", function (e) {
          if (e.key === "Enter" || e.key === " ") { e.preventDefault(); selectCell(f, lv, c); }
        });
        m.appendChild(c);
      });
    });

    // x-axis caption + legend
    var cap = el("div", "m-axis-x", "stimulus level (dB) — loud → quiet");
    m.appendChild(cap);

    var lg = $("matrix-legend") || el("div", "m-legend");
    lg.id = "matrix-legend"; lg.innerHTML = "";
    lg.appendChild(chip("rgba(72,201,184,.9)", "detected (lit) — every cell: top = peak dB, bottom = window avg dB"));
    lg.appendChild(chip("var(--quiet)", "no peak"));
    var thrChip = chip("transparent", "threshold (quietest in the unbroken run)");
    thrChip.querySelector(".sw").style.boxShadow = "0 0 0 2px var(--signal)";
    lg.appendChild(thrChip);
    var scroll = document.querySelector(".matrix-scroll");
    scroll.parentNode.insertBefore(lg, scroll.nextSibling);
  }

  function chip(bg, text) {
    var c = el("span", "chip");
    var sw = el("span", "sw"); sw.style.background = bg;
    c.appendChild(sw); c.appendChild(document.createTextNode(text));
    return c;
  }

  function renderTable(res) {
    var tb = $("thr-table").querySelector("tbody");
    tb.innerHTML = "";
    res.freqs.forEach(function (f) {
      var tr = document.createElement("tr");
      var t = res.thresholds[f];
      var td1 = el("td", "freq"); td1.innerHTML = fmtFreq(f) + " <small>Hz</small>";
      var nr = res.noResponse[f];
      var td2 = el("td", "val" + (t === null || nr ? " none" : ""),
                   t === null ? "—" : (nr ? "≥ " + t + " dB (no response)" : t + " dB"));
      tr.appendChild(td1); tr.appendChild(td2); tb.appendChild(tr);
    });
  }

  // ---------- spectrum scope ----------
  function setParams(r, d) {
    var o = opts();
    var p1 = peakPoint(r, r.f1), p2 = peakPoint(r, r.f2);
    var dpHz = 2 * r.f1 - r.f2, pd = peakPoint(r, dpHz);
    var a1 = actualPoint(r, r.f1, o.back, o.fwd),
        a2 = actualPoint(r, r.f2, o.back, o.fwd),
        ad = dpActualPoint(r, a1, a2);
    function predRow(p) {
      return p.exact.toFixed(3) + " → uses " + p.point + "   (" + p.db.toFixed(3) + " dB)";
    }
    function actRow(p, a) {
      var off = a.point - p.point;
      return a.point + "   (" + a.db.toFixed(3) + " dB)   "
           + (off === 0 ? "same" : (off > 0 ? "+" : "") + off);
    }
    var rows = [
      ["Subject ID", r.subject || "—"],
      ["Aqu. Duration", fmtNum(r.fs, 1) + " ms"],
      ["No. Points", r.npts],
      ["Level", fmtNum(r.level)],
      ["AudFreq", r.audfreq + " Hz"],
      ["F1", fmtNum(r.f1, 1) + " Hz"],
      ["F1 point · pred → used", predRow(p1)],
      ["F1 actual point", actRow(p1, a1)],
      ["F2", fmtNum(r.f2, 1) + " Hz"],
      ["F2 point · pred → used", predRow(p2)],
      ["F2 actual point", actRow(p2, a2)],
      ["2F1−F2 actual point", actRow(pd, ad)],
      ["2F1−F2 amplitude (predicted pt)", pd.db.toFixed(3) + " dB"]
    ];
    if (d) {
      rows.push(["Window (excl. the point)", "points " + (d.lo + 1) + "–" + d.hi
                 + " minus " + (d.center + 1)]);
      rows.push(["Window average (excl. peak)", d.avg.toFixed(3) + " dB"]);
    }
    var p = $("params");
    p.innerHTML = "";
    rows.forEach(function (kv) {
      p.appendChild(el("dt", null, kv[0]));
      p.appendChild(el("dd", null, String(kv[1])));
    });
    p.hidden = false;
  }

  function selectCell(f, lv, cellEl) {
    var prev = document.querySelector(".cell.sel");
    if (prev) prev.classList.remove("sel");
    cellEl.classList.add("sel");
    var entry = state.result.byKey[f + "|" + lv];
    setParams(entry.r, entry.d);
    drawScope(entry.r, entry.d);
    $("scope-title").textContent = fmtFreq(f) + " Hz · " + lv + " dB";
    var word = entry.d.ok ? "peak present" : "no peak";
    var dpAmp = peakPoint(entry.r, 2 * entry.r.f1 - entry.r.f2).db;
    $("scope-meta").innerHTML =
      "2F1−F2 amplitude = <b>" + dpAmp.toFixed(3) + " dB</b> · bin " + entry.d.center +
      " · avg " + entry.d.avg.toFixed(3) + " dB · peak−avg = "
      + entry.d.prom.toFixed(3) + " dB → " + word;
  }

  function drawScopeIdle() {
    var cv = $("scope"), x = cv.getContext("2d");
    x.clearRect(0, 0, cv.width, cv.height);
    x.fillStyle = "#0c151e"; x.fillRect(0, 0, cv.width, cv.height);
    x.fillStyle = "#3a4d61"; x.font = "13px ui-monospace, monospace";
    x.textAlign = "center";
    x.fillText("spectrum appears here", cv.width / 2, cv.height / 2);
  }

  function drawScope(r, d) {
    var cv = $("scope"), x = cv.getContext("2d");
    var W = cv.width, H = cv.height, pad = 30;
    x.clearRect(0, 0, W, H);
    x.fillStyle = "#0c151e"; x.fillRect(0, 0, W, H);

    // view a frequency span around the target bin
    var span = Math.max(60, (d.hi - d.lo) * 5);
    var b0 = Math.max(0, d.center - span), b1 = Math.min(r.npts, d.center + span);
    var vmin = Infinity, vmax = -Infinity, k;
    for (k = b0; k < b1; k++) { var v = r.spectrum[k]; if (v < vmin) vmin = v; if (v > vmax) vmax = v; }
    var range = (vmax - vmin) || 1; vmin -= range * 0.08; vmax += range * 0.12;

    var bx = function (b) { return pad + (b - b0) / (b1 - b0) * (W - pad - 8); };
    var by = function (v) { return pad - 6 + (vmax - v) / (vmax - vmin) * (H - pad - 18); };

    // detection window band
    x.fillStyle = "rgba(242,169,59,.10)";
    x.fillRect(bx(d.lo), 6, bx(d.hi) - bx(d.lo), H - 24);
    x.strokeStyle = "rgba(242,169,59,.35)"; x.lineWidth = 1;
    x.beginPath(); x.moveTo(bx(d.lo), 6); x.lineTo(bx(d.lo), H - 18);
    x.moveTo(bx(d.hi), 6); x.lineTo(bx(d.hi), H - 18); x.stroke();

    // trace
    x.strokeStyle = d.ok ? "#48C9B8" : "#7d93a8"; x.lineWidth = 1.4;
    x.beginPath();
    for (k = b0; k < b1; k++) {
      var px = bx(k), py = by(r.spectrum[k]);
      if (k === b0) x.moveTo(px, py); else x.lineTo(px, py);
    }
    x.stroke();

    // peak marker
    var py = by(d.max), pxm = bx(d.center);
    x.fillStyle = "#F2A93B";
    x.beginPath(); x.arc(pxm, py, 3.2, 0, 6.29); x.fill();

    // axes labels
    x.fillStyle = "#5a6f85"; x.font = "10px ui-monospace, monospace"; x.textAlign = "left";
    x.fillText(Math.round(vmax) + " dB", 4, 12);
    x.fillText(Math.round(vmin) + " dB", 4, H - 6);
    x.textAlign = "center";
    x.fillText(Math.round(spacing(r) * b0) + " Hz", bx(b0) + 18, H - 4);
    x.fillText(Math.round(spacing(r) * b1) + " Hz", bx(b1) - 18, H - 4);
  }

  // ---------- CSV download ----------
  function download(name, text) {
    var blob = new Blob([text], { type: "text/csv" });
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  }

  function thrCsv() {
    var res = state.result, out = "Frequency_Hz,Threshold_dB,Response\n";
    res.freqs.forEach(function (f) {
      out += f + "," + (res.thresholds[f] === null ? "" : res.thresholds[f])
           + "," + (res.noResponse[f] ? "no response" : "response") + "\n";
    });
    return out;
  }

  function detailCsv() {
    var o = opts(), out = "record,frequency_Hz,level_dB,target_Hz,peak_point,"
                        + "peak_dB,avg_dB,sd_dB,peak_minus_avg_dB,peak,"
                        + "F1_pred_point_exact,F1_point_used,F1_actual_point,"
                        + "F2_pred_point_exact,F2_point_used,F2_actual_point,"
                        + "DP_pred_point_exact,DP_point_used,DP_actual_point\n";
    state.records.forEach(function (r) {
      var d = detect(r, o.target, o.back, o.fwd, o.delta);
      var dpHz = 2 * r.f1 - r.f2;
      out += [r.index, r.audfreq, r.level, d.tgt.toFixed(1), d.center + 1,
        d.max.toFixed(3), d.avg.toFixed(3), d.sd.toFixed(3), d.prom.toFixed(3),
        d.ok ? "Yes" : "No",
        peakPoint(r, r.f1).exact.toFixed(3), peakPoint(r, r.f1).point,
        actualPoint(r, r.f1, o.back, o.fwd).point,
        peakPoint(r, r.f2).exact.toFixed(3), peakPoint(r, r.f2).point,
        actualPoint(r, r.f2, o.back, o.fwd).point,
        peakPoint(r, dpHz).exact.toFixed(3), peakPoint(r, dpHz).point,
        dpActualPoint(r, actualPoint(r, r.f1, o.back, o.fwd),
                         actualPoint(r, r.f2, o.back, o.fwd)).point
      ].join(",") + "\n";
    });
    return out;
  }

  // ---------- DOM utils ----------
  function el(tag, cls, text) {
    var e = document.createElement(tag);
    if (cls) e.className = cls;
    if (text !== undefined) e.textContent = text;
    return e;
  }
  function prefersReduced() {
    return window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  }

  // ---------- file loading ----------
  function loadFile(file) {
    var status = $("dz-status"), drop = $("drop");
    status.textContent = "Reading " + file.name + " …";
    var reader = new FileReader();
    reader.onload = function () {
      try {
        state.records = parseArf(reader.result);
        var nf = {}; state.records.forEach(function (r) { nf[r.audfreq] = 1; });
        status.textContent = file.name + " · " + state.records.length + " traces · " +
          Object.keys(nf).length + " frequencies";
        drop.classList.add("loaded");
        render();
        $("results").scrollIntoView({ behavior: prefersReduced() ? "auto" : "smooth", block: "start" });
      } catch (err) {
        state.records = null; drop.classList.remove("loaded");
        status.textContent = "Couldn't read that file — " + err.message;
        $("results").hidden = true; $("emptyhelp").hidden = false;
      }
    };
    reader.onerror = function () { status.textContent = "The file couldn't be opened. Try again."; };
    reader.readAsArrayBuffer(file);
  }

  // ---------- wire up ----------
  function init() {
    var drop = $("drop"), input = $("file");
    drop.addEventListener("click", function () { input.click(); });
    drop.addEventListener("keydown", function (e) {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); input.click(); }
    });
    input.addEventListener("change", function () { if (input.files[0]) loadFile(input.files[0]); });

    ["dragenter", "dragover"].forEach(function (ev) {
      drop.addEventListener(ev, function (e) { e.preventDefault(); drop.classList.add("drag"); });
    });
    ["dragleave", "drop"].forEach(function (ev) {
      drop.addEventListener(ev, function (e) { e.preventDefault(); drop.classList.remove("drag"); });
    });
    drop.addEventListener("drop", function (e) {
      var f = e.dataTransfer && e.dataTransfer.files[0];
      if (f) loadFile(f);
    });

    document.querySelectorAll('input[name="target"], #winback, #winfwd, #delta').forEach(function (n) {
      n.addEventListener("change", function () { if (state.records) render(); });
    });

    $("dl-thr").addEventListener("click", function () { if (state.result) download("dpoae_thresholds.csv", thrCsv()); });
    $("dl-detail").addEventListener("click", function () { if (state.records) download("dpoae_detail.csv", detailCsv()); });
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();