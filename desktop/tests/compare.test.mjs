import assert from "node:assert/strict";
import { test } from "node:test";
import { alignCurves, compareCurves, comparisonCsv, comparisonSvg } from "../src/compare.ts";

test("interpolation uses A's overlap samples, including endpoints and unequal time steps", () => {
  const result = alignCurves([-1, 0, 1, 3, 4], [100, 0, 3, 7, -100], [0, 3], [0, 6]);
  assert.deepEqual(result.time, [0, 1, 3]);
  assert.deepEqual(result.b, [0, 2, 6]);
  assert.deepEqual(result.residual, [0, 1, 1]);
  assert.deepEqual(result.metrics, {
    peak_a: 7, peak_b: 6, peak_error_pct: 100 / 6,
    rmse: Math.sqrt(2 / 3), nrmse_pct: 100 * Math.sqrt(2 / 3) / 6,
    max_abs_error: 1, impulse_a: 11.5, impulse_b: 9, impulse_error_pct: 250 / 9,
    overlap_points: 3,
  });
});

test("signed peaks retain first tie, reference range sets NRMSE, negative impulse uses absolute denominator", () => {
  const m = compareCurves([0, 1, 2], [-3, -1, 3], [0, 1, 2], [-2, -2, 2]);
  assert.equal(m.peak_a, -3);
  assert.equal(m.peak_b, -2);
  assert.equal(m.peak_error_pct, 50);
  assert.equal(m.rmse, 1);
  assert.equal(m.nrmse_pct, 25);
  assert.equal(m.impulse_a, -1);
  assert.equal(m.impulse_b, -2);
  assert.equal(m.impulse_error_pct, 50);
});

test("exact baselines, zero reference and one common sample", () => {
  const baseline = compareCurves([0, 1, 2], [0, 1, 2], [0, 2], [0, 2]);
  assert.equal(baseline.rmse, 0);
  assert.equal(baseline.max_abs_error, 0);
  const m = compareCurves([0, 1], [2, 1], [1, 2], [0, 0]);
  assert.equal(m.overlap_points, 1);
  assert.equal(m.peak_error_pct, 100 / 1e-30);
  assert.equal(m.nrmse_pct, 100 / 1e-30);
  assert.equal(m.impulse_error_pct, 0);
});

test("no extrapolation, implicit sorting or missing samples", () => {
  for (const [t, y] of [[[], []], [[0], []], [[0, 0], [1, 2]], [[1, 0], [1, 2]], [[0], [NaN]], [[Infinity], [2]], [[8], [2]]]) {
    assert.throws(() => compareCurves(t, y, [0, 1], [0, 1]));
  }
  assert.throws(() => compareCurves([0, 2], [1, 1], [0.2, 0.7], [2, 2]));
});

test("CSV carries aligned data and metrics, SVG paths escape labels and follow residual toggle", () => {
  const c = alignCurves([0, 1], [1, 2], [0, 2], [2, 4]);
  const csv = comparisonCsv(c, 'node "1"', "ref");
  assert.match(csv, /"A · node ""1"""/);
  assert.match(csv, /overlap_points\r\n0,1,2,-1,/);
  assert.match(csv, /\r\n1,2,3,-1,/);
  const svg = comparisonSvg(c, "A <&>", "B", true);
  assert.match(svg, /A &lt;&amp;&gt;/);
  assert.match(svg, /stroke-dasharray/);
  assert.equal(svg.match(/<polyline/g).length, 3);
  assert.equal(comparisonSvg(c, "A", "B", false).match(/<polyline/g).length, 2);
});
