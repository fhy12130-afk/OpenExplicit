import assert from "node:assert/strict";
import test from "node:test";
import { appendEvents, createJob, deckFormat, formatLabel, metalGpus, nextJob, recheckJob, subcycleHint, validConfig } from "../src/queue.ts";

const settings = { sshHost: "" };
const ready = name => ({...createJob(name), status: "ready"});

test("multi-format intake labels decks and rejects unrelated drop paths", () => {
  const files = ["impact.K", "plate.key", "bar.DyN", "dir/Beam.InP", "C:\\模型\\Beam.msh", "beam.oe.json", "bad.k.bak"];
  const jobs = files.filter(deckFormat).map(createJob);
  assert.deepEqual(jobs.map(job => formatLabel[job.format]), ["LS-DYNA", "LS-DYNA", "LS-DYNA", "Abaqus", "Gmsh"]);
  assert.ok(jobs.every(job => job.status === "checking" && job.quality === undefined));
  assert.throws(() => createJob("beam.inp~"), /extension/);
});

test("raw Gmsh can be inspected but only configured Gmsh can run", () => {
  const mesh = ready("beam.MSH"), inp = ready("beam.inp");
  const jobs = [mesh, inp];
  assert.equal(nextJob(jobs, "all", settings), inp);
  mesh.quality = {status:"ready", result:{initial_vtu:"raw.vtu", report:{wave_speed_source:"reference_steel"}}};
  assert.equal(nextJob(jobs, mesh.id, settings), undefined);
  const binding = {...mesh.config, gmshConfig:"beam config.json"};
  const checking = {...mesh, ...recheckJob(binding)};
  assert.equal(checking.status, "checking");
  assert.equal(checking.quality, undefined);
  const configured = {...checking, status:"ready"};
  assert.equal(nextJob([configured], "all", settings), configured);
  for (const job of [configured, inp]) {
    assert.equal(nextJob([{...job, config:{...job.config, backend:"ssh"}}], "all", {sshHost:"host"}), undefined);
    assert.equal(nextJob([{...job, config:{...job.config, dynain:"stage"}}], "all", settings), undefined);
  }
});

test("quality stays with the job across telemetry and is invalidated on recheck", () => {
  const job = ready("model.inp");
  const quality = {status:"ready", result:{initial_vtu:"one.vtu", report:{inverted_count:2, top_cfl_bottlenecks:[{eid:42}]}}};
  const running = appendEvents({...job, quality, status:"running"}, [{id:job.id, ipc:{step:1}}]);
  assert.equal(running.quality, quality);
  assert.equal(running.quality.result.report.top_cfl_bottlenecks[0].eid, 42);
  const checked = {...running, ...recheckJob(job.config)};
  assert.equal(checked.quality, undefined);
  assert.equal(checked.report, undefined);
  assert.equal(checked.events.length, 1);
});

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

test("Metal scheduling requires a live device and explicit FP32 settings", () => {
  const job = ready("hex8.k");
  const gpu = {backend:"metal", index:0, name:"Apple M5", vram_total_mb:10923, unified_memory:true, max_threads_per_group:1024};
  const hw = {cuda_available:false, metal_available:true, gpus:[gpu], metal_gpus:[gpu]};
  assert.deepEqual(metalGpus(hw), [gpu]);
  assert.deepEqual(metalGpus({metal_available:true, metal_gpus:[gpu]}), [gpu]);
  assert.deepEqual(metalGpus({gpus:[{index:0}, gpu]}), [gpu]);
  job.config.backend = "metal";
  assert.equal(nextJob([job], "all", settings, hw), undefined); // CPU default is FP64.
  job.config.precision = "fp32";
  assert.equal(nextJob([job], "all", settings, hw), job);
  assert.equal(nextJob([job], "all", settings, {...hw, metal_available:false}), undefined);
  assert.ok(!validConfig(job.config, settings, {cuda_available:true, gpus:[{index:0}]}));
  assert.ok(!validConfig({...job.config, postModal:1}, settings, hw));
});

test("subcycling stays opt-in, validates CPU and CUDA Gather tiers and shows the CFL ratio at 2x", () => {
  const job = ready("graded.k");
  assert.equal(job.config.subcycle, undefined);
  for (const backend of ["cpu", "gpu", "cuda"]) {
    for (const subcycle of [0, 2, 4, 8, 16])
      assert.ok(validConfig({...job.config, backend, subcycle}, settings, {cuda_available:true}));
    for (const subcycle of [1, 3, 32, "8"])
      assert.ok(!validConfig({...job.config, backend, subcycle}, settings, {cuda_available:true}));
  }
  assert.ok(!validConfig({...job.config, backend:"cuda", subcycle:8}, settings));
  assert.ok(!validConfig({...job.config, backend:"metal", precision:"fp32", subcycle:8},
    settings, {metal_available:true, metal_gpus:[{backend:"metal"}]}));
  for (const patch of [{backend:"cuda", assembly:"atomic"}, {assembly:"atomic"}, {postModal:1}])
    assert.ok(!validConfig({...job.config, subcycle:8, ...patch}, settings, {cuda_available:true}));
  assert.equal(subcycleHint(job), undefined);
  for (const ratio of [1.99, 2, 8.5]) {
    job.quality = {status:"ready", result:{report:{cfl_ratio_median_to_min:ratio}}};
    assert.equal(subcycleHint(job), ratio >= 2 ? ratio : undefined);
  }
});
