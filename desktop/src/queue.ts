import type { Job, SolverEvent, Config, Settings, HardwareInfo, DeckFormat } from "./types";

const formats: Record<string, DeckFormat> = {k: "lsdyna", key: "lsdyna", dyn: "lsdyna", inp: "abaqus", msh: "gmsh"};
export const deckExtensions = Object.keys(formats);
export const formatLabel = {lsdyna: "LS-DYNA", abaqus: "Abaqus", gmsh: "Gmsh"};
export function deckFormat(path: string): DeckFormat | undefined {
  const ext = /\.([a-z]+)$/i.exec(path)?.[1].toLowerCase();
  return ext && Object.hasOwn(formats, ext) ? formats[ext] : undefined;
}

let sequence = 0;
export function createJob(deck: string): Job {
  const format = deckFormat(deck);
  if (!format) throw new Error("Unsupported deck extension");
  return {
    id: "job-" + Date.now() + "-" + ++sequence, deck, format, status: "checking", events: [], logs: [],
    config: {backend: "cpu", threads: 0, precision: "fp64", assembly: "gather", outputs: ["vtu", "csv", "dynain"], implicitSolver: "auto"},
  };
}

// The VTU and the material-dependent CFL numbers belong to the same read.
export function recheckJob(config: Config): Partial<Job> {
  return {config, status: "checking", report: undefined, error: undefined, quality: undefined};
}

// One immutable update per batch. Keep the origin for ETA and thin older
// telemetry uniformly, independently of the rolling console buffer.
export function appendEvents(job: Job, batch: SolverEvent[]): Job {
  const next = {...job};
  const logs: string[] = [];
  const points = [];
  for (const {directory, source, line, ipc} of batch) {
    if (directory) next.directory = directory;
    if (line !== undefined) logs.push("[" + source + "] " + line);
    if (ipc) {
      if (ipc.sense_switch === "pause") next.status = "paused";
      if (ipc.sense_switch === "resume") next.status = "running";
      logs.push("[ipc] " + JSON.stringify(ipc));
      points.push(ipc);
    }
  }
  if (logs.length) next.logs = [...job.logs, ...logs].slice(-3000);
  if (points.length) {
    next.events = [...job.events, ...points];
    while (next.events.length > 4096)
      next.events = next.events.filter((_, i, a) => i % 2 === 0 || i === a.length - 1);
  }
  return next;
}

// A probe can expose the same Metal devices in the combined and dedicated lists.
export function metalGpus(hw?: HardwareInfo) {
  if (!hw || hw.metal_available === false) return [];
  return hw.metal_gpus?.length ? hw.metal_gpus : hw.gpus?.filter(g => g.backend === "metal") ?? [];
}

export function subcycleHint(job: Job): number | undefined {
  const ratio = job.quality?.status === "ready" ? job.quality.result.report.cfl_ratio_median_to_min : undefined;
  return ratio !== undefined && Number.isFinite(ratio) && ratio >= 2 ? ratio : undefined;
}

export const subcycleRatios = [2, 4, 8, 16] as const;

export function canSubcycle(cfg: Config): boolean {
  return (cfg.backend === "cpu" || cfg.backend === "cuda" || cfg.backend === "gpu")
    && cfg.assembly === "gather" && cfg.postModal === undefined;
}

export function validConfig(cfg: Config, settings: Settings, hw?: HardwareInfo, format: DeckFormat = "lsdyna"): boolean {
  const whole = (n: number) => Number.isInteger(n) && n > 0 && n <= 2147483647;
  return (format !== "gmsh" || !!cfg.gmshConfig?.trim())
    && (format === "lsdyna" || (cfg.backend !== "ssh" && !cfg.dynain))
    && (cfg.subcycle === undefined || cfg.subcycle === 0 ||
        subcycleRatios.includes(cfg.subcycle) && canSubcycle(cfg))
    && (cfg.threads === 0 || whole(cfg.threads))
    && (cfg.steps === undefined || whole(cfg.steps))
    && (cfg.tend === undefined || Number.isFinite(cfg.tend) && cfg.tend > 0)
    && (cfg.postModal === undefined || whole(cfg.postModal))
    && ((cfg.backend !== "gpu" && cfg.backend !== "cuda") || !!hw?.cuda_available)
    && (cfg.backend !== "metal" || cfg.precision === "fp32" && cfg.postModal === undefined && metalGpus(hw).length > 0)
    && (cfg.backend !== "ssh" || !!settings.sshHost && !cfg.dynain && !cfg.checkpoint);
}

// "all" waits for preflight in import order. A manually held queue still owns
// the live job until its child exits, including while that child is paused.
export function nextJob(jobs: Job[], mode: string, settings: Settings, hw?: HardwareInfo) {
  if (!mode || jobs.some(j => j.status === "running" || j.status === "paused")) return;
  return jobs.find(j => (mode === "all" || mode === j.id)
    && (j.status === "checking" || (j.status === "ready" && validConfig(j.config, settings, hw, j.format))));
}
