/* © 2026 Pietro Chierico. Licensed under AGPL-3.0.
   No part of this software may be copied, modified or distributed without written permission. */
/* rPPG Lab – signal processing (JavaScript port of rppg/*.py, same results).
   Algorithms: POS, LGI, OMIT, GRGB, CHROM, GREEN.
   Filters: locked presets with Butterworth SOS coefficients precomputed with
   scipy.signal.butter at fs = 30 Hz, applied zero-phase like scipy.sosfiltfilt. */
(function (root) {
  "use strict";
  const FS = 30;
  const DEFAULT_PRESET = "BP 0.7-3.5 Hz";
  const EPS = 1e-9;

  // ---------- locked filter presets (fs = 30 Hz) ----------
  const PRESETS = {
 "BP 0.7-3.5 Hz": {
  "low": 0.7,
  "high": 3.5,
  "order": 4,
  "detrend": true,
  "note": "Default. Linear detrend + Butterworth band-pass, order 4, 0.7-3.5 Hz (42-210 bpm)",
  "sos": [
   [
    0.0038108311475496827,
    0.0076216622950993655,
    0.0038108311475496827,
    1.0,
    -1.2271433060952996,
    0.4371600261357247
   ],
   [
    1.0,
    2.0,
    1.0,
    1.0,
    -1.2880743364598435,
    0.7044003616943944
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.7050320482884052,
    0.7397583464050647
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.901594951117658,
    0.9234422870053413
   ]
  ],
  "zi": [
   [
    0.068770649923408,
    -0.027918891014399788
   ],
   [
    0.6247708502426232,
    -0.4186337533347578
   ],
   [
    -0.6973523313135809,
    0.6973523313135809
   ],
   [
    -0.0,
    0.0
   ]
  ],
  "padlen": 27
 },
 "BP 0.65-4.0 Hz": {
  "low": 0.65,
  "high": 4.0,
  "order": 6,
  "detrend": false,
  "note": "Butterworth band-pass, order 6, 0.65-4.0 Hz (39-240 bpm), no detrend",
  "sos": [
   [
    0.0005969720361575797,
    0.0011939440723151595,
    0.0005969720361575797,
    1.0,
    -1.0929148062438927,
    0.32813411589116565
   ],
   [
    1.0,
    2.0,
    1.0,
    1.0,
    -1.0473498871894358,
    0.4426681614168311
   ],
   [
    1.0,
    2.0,
    1.0,
    1.0,
    -1.6747593812284873,
    0.7068253229273854
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.183720112687153,
    0.7522995273347566
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.8218962260454477,
    0.8431643850928341
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.9302547954185412,
    0.9487082038961026
   ]
  ],
  "zi": [
   [
    0.009554780165696584,
    -0.00273416419734403
   ],
   [
    0.09256803449856701,
    -0.03531902691795034
   ],
   [
    12.710848910575795,
    -8.954235045604076
   ],
   [
    -12.813568697276214,
    12.813568697276214
   ],
   [
    -0.0,
    0.0
   ],
   [
    -0.0,
    0.0
   ]
  ],
  "padlen": 39
 },
 "BP 0.7-2.0 Hz": {
  "low": 0.7,
  "high": 2.0,
  "order": 4,
  "detrend": true,
  "note": "Linear detrend + Butterworth band-pass, order 4, 0.7-2.0 Hz (42-120 bpm), for rest",
  "sos": [
   [
    0.0002463810002789039,
    0.0004927620005578078,
    0.0002463810002789039,
    1.0,
    -1.6453977363626968,
    0.7311773874320444
   ],
   [
    1.0,
    2.0,
    1.0,
    1.0,
    -1.788670360040385,
    0.8233119511878955
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.7087026399860925,
    0.8608886973506998
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.9227151625047139,
    0.9448174740259931
   ]
  ],
  "zi": [
   [
    0.01124263753535118,
    -0.008154129556761435
   ],
   [
    1.3151265502132394,
    -1.0807294338472415
   ],
   [
    -1.3266155687488697,
    1.3266155687488697
   ],
   [
    -0.0,
    0.0
   ]
  ],
  "padlen": 27
 },
 "BP 0.5-4.0 Hz": {
  "low": 0.5,
  "high": 4.0,
  "order": 4,
  "detrend": true,
  "note": "Linear detrend + Butterworth band-pass, order 4, 0.5-4.0 Hz (30-240 bpm), wide",
  "sos": [
   [
    0.008114715950793938,
    0.016229431901587876,
    0.008114715950793938,
    1.0,
    -1.0011374769931893,
    0.29511561301285805
   ],
   [
    1.0,
    2.0,
    1.0,
    1.0,
    -1.112940511263808,
    0.6325749386459433
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.7842568607944052,
    0.7994974141394621
   ],
   [
    1.0,
    -2.0,
    1.0,
    1.0,
    -1.9251826809456876,
    0.9362907049803838
   ]
  ],
  "zi": [
   [
    0.10229779377749441,
    -0.024469739541958038
   ],
   [
    0.7395120057395201,
    -0.42722843849744363
   ],
   [
    -0.8499245154678085,
    0.8499245154678085
   ],
   [
    -0.0,
    0.0
   ]
  ],
  "padlen": 27
 }
};

  // ---------- helpers ----------
  const mean = a => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i]; return s / a.length; };
  const std = a => { const m = mean(a); let s = 0; for (let i = 0; i < a.length; i++) s += (a[i] - m) ** 2; return Math.sqrt(s / a.length); };
  const col = (rgb, k) => Float64Array.from(rgb, r => r[k]);

  function resampleUniform(t, rgb, fs) {
    const out = [], tu = [];
    let j = 0;
    for (let tt = t[0]; tt < t[t.length - 1]; tt += 1 / fs) {
      while (j < t.length - 2 && t[j + 1] < tt) j++;
      const f = (tt - t[j]) / (t[j + 1] - t[j] || 1);
      out.push([0, 1, 2].map(k => rgb[j][k] + f * (rgb[j + 1][k] - rgb[j][k])));
      tu.push(tt);
    }
    return { t: tu, rgb: out };
  }

  // ---------- algorithms ----------
  function green(rgb) { return col(rgb, 1); }

  function grgb(rgb) { return Float64Array.from(rgb, c => c[1] / (c[0] + EPS) + c[1] / (c[2] + EPS)); }

  function chrom(rgb, fs, winSec = 1.6) {
    const n = rgb.length;
    let l = Math.max(Math.round(winSec * fs), 4); if (l % 2) l++;
    if (n < l) l = n - (n % 2);
    const out = new Float64Array(n), step = l / 2;
    const hann = Float64Array.from({ length: l }, (_, i) => 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (l - 1)));
    for (let s = 0; s + l <= n; s += step) {
      const seg = rgb.slice(s, s + l);
      const m = [0, 1, 2].map(k => mean(col(seg, k)));
      const x = new Float64Array(l), y = new Float64Array(l);
      for (let i = 0; i < l; i++) {
        const r = seg[i][0] / (m[0] + EPS), g = seg[i][1] / (m[1] + EPS), b = seg[i][2] / (m[2] + EPS);
        x[i] = 3 * r - 2 * g; y[i] = 1.5 * r + g - 1.5 * b;
      }
      const alpha = std(x) / (std(y) + EPS);
      const h = Float64Array.from(x, (v, i) => v - alpha * y[i]);
      const hm = mean(h);
      for (let i = 0; i < l; i++) out[s + i] += hann[i] * (h[i] - hm);
    }
    return out;
  }

  function pos(rgb, fs, winSec = 1.6) {
    const n = rgb.length;
    let l = Math.max(Math.round(winSec * fs), 4); if (n < l) l = n;
    const out = new Float64Array(n);
    const s1 = new Float64Array(l), s2 = new Float64Array(l);
    for (let m = l - 1; m < n; m++) {
      const s = m - l + 1;
      let mr = 0, mg = 0, mb = 0;
      for (let i = s; i <= m; i++) { mr += rgb[i][0]; mg += rgb[i][1]; mb += rgb[i][2]; }
      mr /= l; mg /= l; mb /= l;
      for (let i = 0; i < l; i++) {
        const c = rgb[s + i];
        const r = c[0] / (mr + EPS), g = c[1] / (mg + EPS), b = c[2] / (mb + EPS);
        s1[i] = g - b; s2[i] = -2 * r + g + b;
      }
      const a = std(s1) / (std(s2) + EPS);
      const h = Float64Array.from(s1, (v, i) => v + a * s2[i]);
      const hm = mean(h);
      for (let i = 0; i < l; i++) out[s + i] += h[i] - hm;
    }
    return out;
  }

  function projectOut(rgb, s) {
    const nrm = Math.hypot(s[0], s[1], s[2]) || 1;
    const u = s.map(v => v / nrm);
    // y = (I - u u^T) x, keep the green row
    return Float64Array.from(rgb, c => {
      const d = u[0] * c[0] + u[1] * c[1] + u[2] * c[2];
      return c[1] - u[1] * d;
    });
  }

  function lgi(rgb) {
    // first left singular vector of X (3xN) = top eigenvector of X X^T
    const C = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const c of rgb) for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[i][j] += c[i] * c[j];
    let v = [1, 1, 1];
    for (let it = 0; it < 500; it++) {
      const w = [0, 1, 2].map(i => C[i][0] * v[0] + C[i][1] * v[1] + C[i][2] * v[2]);
      const n = Math.hypot(...w) || 1; v = w.map(x => x / n);
    }
    return projectOut(rgb, v);
  }

  function omit(rgb) {
    // QR of X (3xN): first column of Q is the normalised first sample
    return projectOut(rgb, rgb[0].slice());
  }

  const ALGORITHMS = { POS: pos, LGI: lgi, OMIT: omit, GRGB: grgb, CHROM: chrom, GREEN: green };

  // ---------- filtering ----------
  function detrendLinear(x) {
    const n = x.length; let sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (let i = 0; i < n; i++) { sx += i; sy += x[i]; sxx += i * i; sxy += i * x[i]; }
    const b = (n * sxy - sx * sy) / (n * sxx - sx * sx || 1), a = (sy - b * sx) / n;
    return Float64Array.from(x, (v, i) => v - (a + b * i));
  }

  function sosfilt(sos, x, zi, scale) {
    const y = Float64Array.from(x);
    sos.forEach((s, k) => {
      const [b0, b1, b2, , a1, a2] = s;
      let z0 = zi[k][0] * scale, z1 = zi[k][1] * scale;
      for (let i = 0; i < y.length; i++) {
        const xi = y[i], yi = b0 * xi + z0;
        z0 = b1 * xi - a1 * yi + z1; z1 = b2 * xi - a2 * yi; y[i] = yi;
      }
    });
    return y;
  }

  function sosfiltfilt(p, x) {
    const n = x.length, pl = p.padlen;
    if (n <= pl) { const m = mean(x); return Float64Array.from(x, v => v - m); }
    const ext = new Float64Array(n + 2 * pl);
    for (let i = 0; i < pl; i++) ext[i] = 2 * x[0] - x[pl - i];
    ext.set(x, pl);
    for (let i = 0; i < pl; i++) ext[pl + n + i] = 2 * x[n - 1] - x[n - 2 - i];
    let y = sosfilt(p.sos, ext, p.zi, ext[0]);
    y.reverse();
    y = sosfilt(p.sos, y, p.zi, y[0]);
    y.reverse();
    return y.slice(pl, pl + n);
  }

  function applyPreset(x, name) {
    const p = PRESETS[name];
    return sosfiltfilt(p, p.detrend ? detrendLinear(x) : Float64Array.from(x));
  }

  // ---------- spectrum ----------
  function fftMag2(re) {
    const n = re.length, im = new Float64Array(n);
    for (let i = 1, j = 0; i < n; i++) {
      let bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit;
      if (i < j) { [re[i], re[j]] = [re[j], re[i]]; }
    }
    for (let len = 2; len <= n; len <<= 1) {
      const ang = -2 * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang);
      for (let i = 0; i < n; i += len) {
        let cr = 1, ci = 0;
        for (let k = 0; k < len / 2; k++) {
          const a = i + k, b = a + len / 2;
          const tr = re[b] * cr - im[b] * ci, ti = re[b] * ci + im[b] * cr;
          re[b] = re[a] - tr; im[b] = im[a] - ti; re[a] += tr; im[a] += ti;
          const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t;
        }
      }
    }
    return Float64Array.from({ length: n / 2 + 1 }, (_, k) => re[k] * re[k] + im[k] * im[k]);
  }

  function welch(x, fs) {
    const nper = Math.min(x.length, Math.round(fs * 8)), step = nper - Math.floor(nper / 2);
    let nfft = 2048; while (nfft < nper) nfft *= 2;
    const w = Float64Array.from({ length: nper }, (_, i) => 0.5 - 0.5 * Math.cos(2 * Math.PI * i / nper));
    const psd = new Float64Array(nfft / 2 + 1); let cnt = 0;
    for (let s = 0; s + nper <= x.length; s += step) {
      const seg = x.slice(s, s + nper), m = mean(seg);
      const buf = new Float64Array(nfft);
      for (let i = 0; i < nper; i++) buf[i] = (seg[i] - m) * w[i];
      const p = fftMag2(buf); for (let k = 0; k < p.length; k++) psd[k] += p[k]; cnt++;
    }
    const f = Float64Array.from(psd, (_, k) => k * fs / nfft);
    return { f, p: psd.map(v => v / Math.max(cnt, 1)) };
  }

  function estimateHR(sig, fs, lo, hi) {
    const { f, p } = welch(sig, fs);
    let best = -1, fp = NaN;
    for (let k = 0; k < f.length; k++) if (f[k] >= lo && f[k] <= hi && p[k] > best) { best = p[k]; fp = f[k]; }
    if (!(best > 0)) return { hr: NaN, snr: -Infinity, f, p };
    let ps = 0, pn = 0;
    for (let k = 0; k < f.length; k++) {
      if (f[k] < 0.5 || f[k] > 5) continue;
      const inSig = Math.abs(f[k] - fp) <= 0.1 || Math.abs(f[k] - 2 * fp) <= 0.2;
      if (inSig) ps += p[k]; else pn += p[k];
    }
    return { hr: fp * 60, snr: 10 * Math.log10((ps + 1e-12) / (pn + 1e-12)), f, p };
  }

  function qualityIndex(snr, motion, brightOk, validRatio) {
    if (!isFinite(snr)) return 0;
    const cl = v => Math.min(1, Math.max(0, v));
    const s = cl((snr + 10) / 15), m = cl(1 - motion / 0.03);
    return 100 * s * (0.5 + 0.5 * m) * (brightOk ? 1 : 0.4) * cl(validRatio);
  }

  function processWindow(rgb, algorithm, preset) {
    const raw = ALGORITHMS[algorithm](rgb, FS);
    const filt = applyPreset(raw, preset);
    const p = PRESETS[preset];
    const { hr, snr } = estimateHR(filt, FS, p.low, p.high);
    return { filt, hr, snr };
  }

  const api = { FS, DEFAULT_PRESET, PRESETS, ALGORITHMS, resampleUniform, applyPreset, estimateHR, qualityIndex, processWindow };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.DSP = api;
})(typeof self !== "undefined" ? self : this);
