import assert from "node:assert/strict";
import test from "node:test";
import { appendEvents, createJob, nextJob, validConfig } from "../src/queue.ts";

const settings = { sshHost: "" };
const ready = name => ({...createJob(name), status: "ready"});

test("queue preserves order, waits for preflight and skips failed or blocked jobs", () => {
  const jobs = [createJob("a.k"), ready("b.k"), ready("c.k")];
  const next = (mode = "all") => nextJob(jobs, mode, settings);
  assert.equal(next(), jobs[0]);
  assert.equal(next(""), undefined);
  assert.equal(next(jobs[2].id), jobs[2]);
  for (const status of ["blocked", "failed", "stopped", "success"]) {
    jobs[0].status = status;
    assert.equal(next(), jobs[1]);
    assert.equal(next(jobs[0].id), undefined);
  }
  jobs[1].status = "running";
  assert.equal(next(), undefined);
  jobs[1].status = "paused";
  assert.equal(next(jobs[2].id), undefined);
  jobs[1].status = "success";
  assert.equal(next(), jobs[2]);
});

test("disallow unavailable devices, SSH-local paths and invalid numeric overrides", () => {
  const {config} = ready("job.k");
  const check = (patch, host = "", gpu = false) =>
    validConfig({...config, ...patch}, {sshHost: host}, {cuda_available: gpu});
  assert.ok(check({}));
  assert.ok(check({backend: "gpu"}, "", true));
  assert.ok(check({backend: "ssh"}, "workstation"));
  assert.ok(!check({backend: "ssh", checkpoint: "/local/state"}, "workstation"));
  assert.ok(!check({backend: "ssh", dynain: "/local/dynain"}, "workstation"));
  for (const patch of [{backend:"ssh"}, {backend:"gpu"}, {steps:2.2}, {threads:-3}, {tend:0}, {postModal:Infinity}])
    assert.ok(!check(patch));
});

test("streaming preserves origin, latest telemetry and bounded log history", () => {
  const job = ready("job.k");
  const events = Array.from({length: 10000}, (_, step) => ({id:job.id, ipc:{step}}));
  const live = appendEvents(job, [{directory:"run"}, ...events, {ipc:{step:10000, sense_switch:"pause"}}]);
  assert.equal(job.logs.length, 0);
  assert.equal(live.status, "paused");
  assert.equal(live.directory, "run");
  assert.equal(live.events[0].step, 0);
  assert.equal(live.events.at(-1).step, 10000);
  assert.ok(live.events.length <= 4096);
  assert.equal(live.logs.length, 3000);
  const resumed = appendEvents(live, [{ipc:{step:10000, sense_switch:"resume"}}, {source:"stderr", line:"solver"}]);
  assert.equal(resumed.status, "running");
  assert.equal(resumed.logs.at(-1), "[stderr] solver");
});
