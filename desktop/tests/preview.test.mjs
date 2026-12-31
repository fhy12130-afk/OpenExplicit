import test from "node:test";
import assert from "node:assert/strict";
import {colorbar, modeGain, plotRoot, position} from "../src/preview.ts";

test("colorbar reports exact unfiltered extrema and independent display limits", () => {
  const data = [1e-13, 33342699.30302945];
  assert.deepEqual(colorbar(data, "", ""), {display: data, invalid: false, label: ""});
  assert.deepEqual(colorbar(data, "1", "1e5"), {
    display: [1,100000], invalid: false, label: "Clamped [1, 100000] · True data [1e-13, 33342699.30302945]",
  });
  assert.equal(colorbar(data, "", "3").label, "Clamped [1e-13, 3] · True data [1e-13, 33342699.30302945]");
  assert.deepEqual(colorbar(data, "3", "").display, [3, data[1]]);
  for (const v of ["3", "4", "NaN", "1e500"]) {
    assert.deepEqual(colorbar(data, v, "3"), {display: data, invalid: true, label: ""});
  }
  assert.deepEqual(colorbar([0,0], "", ""), {display: [0,0], invalid: false, label: ""});
});

test("sinusoidal scale applies exclusively to normalized modes", () => {
  const point = [2,4,6], reference = [1,2,3];
  assert.equal(position(point, undefined, 1e9), point);
  assert.deepEqual(position(point, reference, modeGain(0,5,10,1)), reference);
  assert.deepEqual(position(point, reference, modeGain(.25,5,10,1)), [1.5,3,4.5]);
  assert.deepEqual(position(point, reference, modeGain(.75,5,10,1)), [.5,1,1.5]);
  assert.equal(modeGain(.25,5,10,0), 0);
  assert.equal(modeGain(.25,5,10,.125) * .125, .5);
});

test("only exact d3plot and d3eigv family names dispatch to the player", () => {
  assert.equal(plotRoot("/run/d3plot"), "/run/d3plot");
  assert.equal(plotRoot("C:\\run\\d3plot101"), "C:\\run\\d3plot");
  assert.equal(plotRoot("/run/d3eigv01"), "/run/d3eigv");
  assert.equal(plotRoot("notd3eigv01"), undefined);
  assert.equal(plotRoot("/run/d3plot01.previous"), undefined);
});
