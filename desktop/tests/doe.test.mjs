import assert from "node:assert/strict";
import test from "node:test";
import { axisValues, caseCount, complete, summaryCsv, sweeps } from "../src/doe.ts";
import { createJob } from "../src/queue.ts";

const range = {name: "load", mode: "range", start: "2", stop: "-1", count: "4"};
const list = text => ({name: "E", mode: "list", list: text});

test("DOE generates inclusive descending ranges, one-point axes and decimal lists", () => {
  assert.deepEqual(axisValues(range, "I"), [2, 1, 0, -1]);
  assert.deepEqual(axisValues({...range, count: "1"}, "R"), [2]);
  assert.deepEqual(axisValues({...range, start: "0.1", stop: ".3", count: "3"}, "R"), [.1,.2,.3]);
  assert.deepEqual(axisValues(list("1D-3, -.5  0.6，2e3; +5"), "R"), [.001, -.5, .6, 2000, 5]);
  assert.throws(() => axisValues({...range, count: "3"}, "I"), /integer/);
  for (const count of ["", "0", "2.5", "1e8"]) assert.throws(() => axisValues({...range, count}, "R"));
  for (const text of ["", "0x10", "1,,3", "1,", "NaN", "1e400"]) assert.throws(() => axisValues(list(text), "R"));
});

test("DOE grids reject duplicate axes and cap the Cartesian product at exactly 100", () => {
  const axis = (name, count) => ({name, values: Array.from({length: count}, (_, i) => i)});
  assert.equal(caseCount([axis("a", 5)]), 5);
  assert.equal(caseCount([axis("a", 4), axis("b", 25)]), 100);
  for (const axes of [[], [axis("a", 0)], [axis("x", 101)], [axis("a", 4), axis("b", 26)],
    [axis("a", 1), axis("A", 2)], [axis("a", 1), axis("b", 1), axis("c", 1)]])
    assert.throws(() => caseCount(axes));
});

test("DOE exports one complete sweep per folder, with final IPC and explicit failed rows", () => {
  const base = createJob("source.k");
  const a = {...base, deck: "/test, 1/a.k", directory: '/run "A"', status: "success", start: 100, end: 600,
    events: [{step: 0}, {step: 2, time_s: .03, ke_j: 1, ie_j: 2, te_j: 3, eroded_solids: 4}],
    doe: {parameters: {E: 5, load: 1}, case_count: 2, output_root: "/test, 1"}};
  const b = {...base, deck: "b.k", status: "failed", doe: {...a.doe, parameters: {load: 2, E: 6}}};
  const groups = sweeps([base, a, {...a, doe: {...a.doe, output_root: "/other"}}, b]);
  assert.equal(groups.size, 2);
  assert.equal(complete(groups.get("/other")), false);
  assert.throws(() => summaryCsv([a, {...b, status: "checking"}]), /Incomplete/);
  const csv = summaryCsv(groups.get("/test, 1"));
  assert.match(csv, /^case,status,param_E,param_load,backend,precision,/);
  assert.match(csv, /1,success,5,1,cpu,fp64,0\.5,2,0\.03,1,2,3,4,"\/test, 1\/a.k","\/run ""A"""\r\n/);
  assert.match(csv, /2,failed,6,2,cpu,fp64,,,,,,,,b\.k,\r\n$/);
});
