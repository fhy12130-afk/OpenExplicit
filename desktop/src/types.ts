export type Lang = "zh" | "en";
export type Settings = {
  lang: Lang;
  dark: boolean;
  solver: string;
  paraview: string;
  lsprepost: string;
  lsdyna: string;
  sshHost: string;
};
interface Gpu {
  index: number;
  name: string;
  vram_total_mb: number;
}
interface CudaGpu extends Gpu {
  backend?: "cuda"; // 2.0 sidecars returned untagged CUDA entries.
  vram_free_mb: number;
  compute_cap: string;
}
export interface MetalGpu extends Gpu {
  backend: "metal";
  unified_memory: boolean;
  max_threads_per_group: number;
}
export interface HardwareInfo {
  cpu_cores: number;
  ram_total_mb: number;
  ram_available_mb: number;
  os: string;
  arch: string;
  cuda_driver_available: boolean;
  cuda_plugin_loaded: boolean;
  cuda_available: boolean;
  gpus?: (CudaGpu | MetalGpu)[];
  metal_available?: boolean;
  metal_gpus?: MetalGpu[];
}
export interface Blocker { keyword: string; file: string; line: number; reason: string }
export interface CheckReport {
  deck: string;
  counts: Record<"nodes" | "elements" | "solids" | "beams" | "shells" | "discretes" | "masses" | "parts" | "curves", number>;
  estimated_cpu_ram_mb: number;
  estimated_gpu_vram_fp32_mb: number;
  estimated_gpu_vram_fp64_mb: number;
  supported: Record<string, number>;
  compat_ignored: Record<string, number>;
  unsupported_blockers: Blocker[];
}
export interface Snippet {
  file: string; line: number; start_line: number;
  lines: {num: number; text: string; highlight: boolean}[];
}
export const formats = ["d3plot", "binout", "ascii", "vtu", "csv", "dynain"] as const;
export type Format = typeof formats[number];
export type Config = {
  backend: "cpu" | "gpu" | "metal" | "ssh";
  threads: number;
  precision: "fp32" | "fp64";
  assembly: "gather" | "atomic";
  outputs: Format[];
  tend?: number;
  steps?: number;
  implicitSolver: "auto" | "ldl" | "pcg";
  postModal?: number;
  checkpoint?: string;
  dynain?: string;
};
export type RunRequest = Config & {id: string; deck: string; solver: string; sshHost: string};
export interface RunResult { directory: string; stopped: boolean; code: number }
export interface Artifact { name: string; path: string; size: number }
export interface Bridge { directory: string; script: string; stage: string; dynain: string }
export type Sense = "pause" | "resume" | "sw1" | "sw2" | "sw3" | "stop";
export interface IpcEvent {
  event: "init" | "progress" | "sense_switch" | "done";
  step: number; time_s: number; tend_s: number; dt_s: number; pct: number;
  ke_j: number; ie_j: number; te_j: number; eroded_solids: number; ns_per_elem_cycle: number;
  sense_switch: Sense | ""; stopped: boolean;
}
export interface SolverEvent {
  id: string; ipc?: IpcEvent; source?: "stdout" | "stderr"; line?: string; directory?: string;
}
export type Status = "checking" | "ready" | "blocked" | "running" | "paused" | "stopped" | "success" | "failed";
export interface Job {
  id: string;
  deck: string;
  config: Config;
  status: Status;
  report?: CheckReport;
  error?: string;
  directory?: string;
  start?: number;
  end?: number;
  events: IpcEvent[];
  logs: string[];
}
export const busy = (j: Job) => j.status === "running" || j.status === "paused";
export const basename = (path: string) => path.split(/[\\/]/).pop() || path;
export const percent = (job: Job) => job.status === "success" ? 100 : job.events.at(-1)?.pct ?? 0;
