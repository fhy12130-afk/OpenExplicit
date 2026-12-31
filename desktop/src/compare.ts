/** All results, including peaks and integrals, use A's sample grid inside the
 * common time interval. Preserve the sign of the first absolute extremum. */
export interface CurveMetrics {
  peak_a: number; peak_b: number; peak_error_pct: number;
  rmse: number; nrmse_pct: number; max_abs_error: number;
  impulse_a: number; impulse_b: number; impulse_error_pct: number;
  overlap_points: number;
}

export interface Comparison {
  time: number[]; a: number[]; b: number[]; residual: number[];
  metrics: CurveMetrics;
}

function validate(t: readonly number[], y: readonly number[], name: string) {
  if (!t.length || t.length !== y.length) throw Error(`${name} · Invalid series length`);
  for (let i = 0; i < t.length; i++) {
    if (!Number.isFinite(t[i]) || !Number.isFinite(y[i])) throw Error(`${name} · Missing or non-finite sample`);
    if (i && t[i] <= t[i - 1]) throw Error(`${name} · Time must be strictly increasing`);
  }
}

export function alignCurves(tA: readonly number[], yA: readonly number[], tB: readonly number[], yB: readonly number[]): Comparison {
  validate(tA, yA, "A");
  validate(tB, yB, "B");
  const start = Math.max(tA[0], tB[0]), end = Math.min(tA[tA.length - 1], tB[tB.length - 1]);
  const time: number[] = [], a: number[] = [], b: number[] = [], residual: number[] = [];
  let j = 0, peakA = 0, peakB = 0, lowB = Infinity, highB = -Infinity;
  let sum = 0, maxError = 0, impulseA = 0, impulseB = 0;
  for (let i = 0; i < tA.length; i++) {
    const t = tA[i];
    if (t < start || t > end) continue;
    while (tB[j] < t) j++;
    const x = yA[i], y = tB[j] === t ? yB[j]
      : yB[j - 1] + (t - tB[j - 1]) / (tB[j] - tB[j - 1]) * (yB[j] - yB[j - 1]);
    if (Math.abs(x) > Math.abs(peakA)) peakA = x;
    if (Math.abs(y) > Math.abs(peakB)) peakB = y;
    lowB = Math.min(lowB, y);
    highB = Math.max(highB, y);
    sum += (x - y) ** 2;
    maxError = Math.max(maxError, Math.abs(x - y));
    const last = time.length - 1;
    if (last >= 0) {
      const dt = t - time[last];
      impulseA += 0.5 * (x + a[last]) * dt;
      impulseB += 0.5 * (y + b[last]) * dt;
    }
    time.push(t);
    a.push(x);
    b.push(y);
    residual.push(x - y);
  }
  if (!time.length) throw Error("No A samples in the overlap · 重叠时间内没有 A 的采样点");
  const rmse = Math.sqrt(sum / time.length);
  const metrics = {
    peak_a: peakA, peak_b: peakB,
    peak_error_pct: 100 * (Math.abs(peakA) - Math.abs(peakB)) / Math.max(Math.abs(peakB), 1e-30),
    rmse, nrmse_pct: 100 * rmse / Math.max(highB - lowB, Math.abs(peakB), 1e-30),
    max_abs_error: maxError, impulse_a: impulseA, impulse_b: impulseB,
    impulse_error_pct: 100 * (impulseA - impulseB) / Math.max(Math.abs(impulseB), 1e-30),
    overlap_points: time.length,
  };
  if (!Object.values(metrics).every(Number.isFinite)) throw Error("Curve metric overflow");
  return {time, a, b, residual, metrics};
}

export function compareCurves(tA: readonly number[], yA: readonly number[], tB: readonly number[], yB: readonly number[]): CurveMetrics {
  return alignCurves(tA, yA, tB, yB).metrics;
}

export const colors = ["#3785f5", "#d99716", "#10a587"];
export const formatValue = (v?: number | null) => v == null ? "—" : String(Number(v.toPrecision(6)));

export function comparisonCsv({time, a, b, residual, metrics}: Comparison, labelA: string, labelB: string) {
  const quote = (s: string) => `"${s.replaceAll('"', '""').replace(/[\r\n]/g, " ")}"`;
  const header = ["time", quote("A · " + labelA), quote("B · " + labelB), "A - B", ...Object.keys(metrics)];
  const blanks = Array(Object.keys(metrics).length).fill("");
  const rows = time.map((t, i) =>
    [t, a[i], b[i], residual[i], ...(i ? blanks : Object.values(metrics))].join(","));
  return [header.join(","), ...rows, ""].join("\r\n");
}

// uPlot draws to canvas. Emit paths from the same samples and series flags
// so exported curves, text and ticks remain editable at any resolution.
export function comparisonSvg(result: Comparison, labelA: string, labelB: string, showResidual: boolean) {
  const {time, a, b, residual, metrics} = result;
  const series = showResidual ? [a, b, residual] : [a, b];
  const escape = (s: string) => s.replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;");
  const labels = [labelA, labelB, "A − B"];
  let min = Infinity, max = -Infinity;
  for (const ys of series) for (const v of ys) {
    min = Math.min(min, v);
    max = Math.max(max, v);
  }
  const start = time[0], end = time[time.length - 1];
  const x = (t: number) => end === start ? 540 : 120 + 840 * (t - start) / (end - start);
  const y = (v: number) => max === min ? 300 : 480 - 360 * (v - min) / (max - min);
  const ticks = Array.from({length: 6}, (_, i) => {
    const t = start + i / 5 * (end - start), v = min + i / 5 * (max - min);
    const xt = x(t), yt = y(v);
    return `${end === start && i ? "" : `<path stroke="#d9e1e9" d="M${xt} 120V480"/><text x="${xt}" y="505" text-anchor="middle">${formatValue(t)}</text>`}
      ${max === min && i ? "" : `<path stroke="#d9e1e9" d="M120 ${yt}H960"/><text x="110" y="${yt + 4}" text-anchor="end">${formatValue(v)}</text>`}`;
  });
  const curves = series.map((ys, i) => {
    const points = ys.map((v, k) => `${x(time[k]).toFixed(3)},${y(v).toFixed(3)}`).join(" ");
    const top = 27 + 28 * i;
    return `<g stroke="${colors[i]}" stroke-width="2.5" fill="none"${i === 1 ? ' stroke-dasharray="8 5"' : ""}>
      <path d="M120 ${top}h44"/>
      ${ys.length === 1 ? `<circle cx="540" cy="${y(ys[0])}" r="4"/>` : `<polyline points="${points}"/>`}
    </g><text x="176" y="${top + 5}">${escape(labels[i])}</text>`;
  });
  return `<svg xmlns="http://www.w3.org/2000/svg" width="1024" height="590" viewBox="0 0 1024 590">
    <rect width="1024" height="590" fill="white"/>
    <g font-family="sans-serif" fill="#152333" font-size="14">
      ${ticks.join("\n")}
      ${curves.join("\n")}
      <text x="540" y="530" text-anchor="middle">Time · n = ${time.length}</text>
      <text x="540" y="565" text-anchor="middle">Peak error ${formatValue(metrics.peak_error_pct)}%     RMSE ${formatValue(metrics.rmse)}     NRMSE ${formatValue(metrics.nrmse_pct)}%     Max |A − B| ${formatValue(metrics.max_abs_error)}     Impulse error ${formatValue(metrics.impulse_error_pct)}%</text>
    </g>
  </svg>`;
}
