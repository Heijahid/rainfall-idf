// Gumbel + IMD reduction (same math as the Python package)
const EULER = 0.5772156649015329;
const RETURN_PERIODS = [2, 5, 10, 25, 50, 100];
const DURATIONS_MIN = [5, 10, 15, 30, 60, 120, 180, 360, 720, 1440];

function parseSeries(text) {
  const nums = text.split(/[\s,;]+/).filter(Boolean).map(Number);
  if (nums.some(n => !isFinite(n) || n <= 0)) throw new Error('Only positive numbers allowed.');
  if (nums.length < 5) throw new Error('Need at least 5 annual maxima.');
  return nums;
}
function meanStd(x) {
  const n = x.length, m = x.reduce((a, b) => a + b, 0) / n;
  const s = Math.sqrt(x.reduce((a, b) => a + (b - m) ** 2, 0) / (n - 1));
  return { m, s };
}
function gumbelK(T) { return -(Math.sqrt(6) / Math.PI) * (EULER + Math.log(Math.log(T / (T - 1)))); }
function gumbelQuantile(x, T) { const { m, s } = meanStd(x); return m + gumbelK(T) * s; }
function imdDepth(p24, dMin) { return p24 * Math.pow(dMin / 60 / 24, 1 / 3); }
function idfTable(x, factor = 1) {
  const data = x.map(v => v * factor);
  const depth = RETURN_PERIODS.map(T => { const p24 = gumbelQuantile(data, T); return DURATIONS_MIN.map(d => imdDepth(p24, d)); });
  const intensity = depth.map(row => row.map((v, j) => v / (DURATIONS_MIN[j] / 60)));
  return { depth, intensity };
}
if (typeof module !== 'undefined') module.exports = { parseSeries, gumbelK, gumbelQuantile, imdDepth, idfTable, RETURN_PERIODS, DURATIONS_MIN };

if (typeof document !== 'undefined') {
  const $ = id => document.getElementById(id);
  let last = null;
  function fmtTable(title, rows, unit) {
    return `<h3>${title} <small>(${unit})</small></h3><div class="scroll"><table><tr><th>T \\ duration</th>${DURATIONS_MIN.map(d => `<th>${d < 60 ? d + ' min' : d / 60 + ' h'}</th>`).join('')}</tr>` +
      rows.map((r, i) => `<tr><th>${RETURN_PERIODS[i]} yr</th>${r.map(v => `<td>${v.toFixed(1)}</td>`).join('')}</tr>`).join('') + '</table></div>';
  }
  function draw(intensity) {
    const c = $('chart'), g = c.getContext('2d'), W = c.width, H = c.height, pad = { l: 55, r: 15, t: 30, b: 40 };
    g.clearRect(0, 0, W, H);
    const lx = v => Math.log10(v), xs = DURATIONS_MIN.map(lx);
    const all = intensity.flat(), ymin = Math.log10(Math.min(...all)), ymax = Math.log10(Math.max(...all));
    const X = v => pad.l + (lx(v) - xs[0]) / (xs[xs.length - 1] - xs[0]) * (W - pad.l - pad.r);
    const Y = v => H - pad.b - (Math.log10(v) - ymin) / (ymax - ymin) * (H - pad.t - pad.b);
    g.strokeStyle = '#ccd3de'; g.fillStyle = '#5b6678'; g.font = '12px sans-serif'; g.lineWidth = 1;
    DURATIONS_MIN.forEach(d => { g.beginPath(); g.moveTo(X(d), pad.t); g.lineTo(X(d), H - pad.b); g.stroke(); g.fillText(d < 60 ? d + 'm' : d / 60 + 'h', X(d) - 8, H - pad.b + 16); });
    const colors = ['#0b6e4f', '#2a6fdb', '#d97706', '#9333ea', '#dc2626', '#111827'];
    intensity.forEach((row, k) => {
      g.strokeStyle = colors[k]; g.lineWidth = 2; g.beginPath();
      row.forEach((v, j) => { const x = X(DURATIONS_MIN[j]), y = Y(v); j ? g.lineTo(x, y) : g.moveTo(x, y); }); g.stroke();
      g.fillStyle = colors[k]; g.fillRect(pad.l + 10 + k * 70, pad.t + 2, 12, 12); g.fillStyle = '#1b2330'; g.fillText('T=' + RETURN_PERIODS[k] + ' yr', pad.l + 26 + k * 70, pad.t + 13);
    });
    g.fillStyle = '#5b6678'; g.fillText('Duration (log)', W / 2 - 30, H - 6);
    g.save(); g.translate(14, H / 2 + 40); g.rotate(-Math.PI / 2); g.fillText('Intensity mm/h (log)', 0, 0); g.restore();
  }
  function run() {
    const err = $('err'); err.textContent = '';
    try {
      const x = parseSeries($('data').value), factor = parseFloat($('factor').value) || 1;
      last = idfTable(x, factor);
      $('out').innerHTML = fmtTable('Rainfall depth', last.depth, 'mm') + fmtTable('Rainfall intensity', last.intensity, 'mm/h');
      $('chartBox').hidden = false; draw(last.intensity);
      $('csv').hidden = false;
    } catch (e) { err.textContent = e.message; $('out').innerHTML = ''; $('chartBox').hidden = true; $('csv').hidden = true; }
  }
  $('run').onclick = run;
  $('demo').onclick = () => { $('data').value = '166.8 109.3 126.2 137 138.9 98.4 121.5 150.2 87.6 133.1 119.9 142.7'; run(); };
  $('csv').onclick = () => {
    if (!last) return;
    const head = 'T_years,' + DURATIONS_MIN.map(d => d + 'min').join(',');
    const body = last.intensity.map((r, i) => RETURN_PERIODS[i] + ',' + r.map(v => v.toFixed(2)).join(',')).join('\n');
    const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([head + '\n' + body], { type: 'text/csv' }));
    a.download = 'idf_intensity_mm_per_h.csv'; a.click();
  };
}
