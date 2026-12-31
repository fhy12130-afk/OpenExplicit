// Browser-only fixtures. Never read user files, invoke the solver or claim a real run.
import type { CheckReport, HardwareInfo, IpcEvent, RunRequest, Sense, SolverEvent } from "../types";
import { deckExtensions, deckFormat } from "../queue";

export const hardware: HardwareInfo = {
  cpu_cores: 12, ram_available_mb: 21743, ram_total_mb: 32768, os: "Preview", arch: "x86_64",
  cuda_driver_available: true, cuda_plugin_loaded: true, cuda_available: true,
  metal_available: true,
  gpus: [
    {backend: "cuda", index: 0, name: "NVIDIA RTX 4070", vram_total_mb: 12288, vram_free_mb: 9810, compute_cap: "8.9"},
    {backend: "metal", index: 0, name: "Apple M5", vram_total_mb: 10923, unified_memory: true, max_threads_per_group: 1024},
  ],
};
export const samples = ["impact_assembly.k", "column_thermal.k", "unsupported.k"].map(f => "demo/" + f);
export function report(deck: string): CheckReport {
  const thermal = deck.includes("thermal");
  return {
    deck, deck_format: deckFormat(deck), counts: thermal
      ? {nodes: 8422110, elements: 8375188, solids: 8375188, shells: 0, beams: 0, discretes: 0, masses: 0, parts: 5, curves: 6}
      : {nodes: 38592, elements: 35048, solids: 33600, shells: 1200, beams: 248, discretes: 0, masses: 0, parts: 8, curves: 4},
    estimated_cpu_ram_mb: thermal ? 11532 : 51, estimated_gpu_vram_fp32_mb: thermal ? 6784 : 30,
    estimated_gpu_vram_fp64_mb: thermal ? 12518 : 55,
    supported: {"*NODE": 1, "*ELEMENT_SOLID": 1, "*CONTROL_TERMINATION": 1, "*PART": thermal ? 5 : 8, "*MAT_ELASTIC": 2, "*DATABASE_BINARY_D3PLOT": 1},
    compat_ignored: {"*TITLE": 1},
    unsupported_blockers: deck.endsWith("unsupported.k") ? [{file: deck, line: 4, keyword: "*MAT_999", reason: "Unsupported material"}] : [],
  };
}
export function snippet(file: string) {
  return {file, line: 4, start_line: 1,
    lines: ["*KEYWORD", "*TITLE", "Demo", "*MAT_999", "1", "*END"].map((text, i) => ({num: i + 1, highlight: i === 3, text}))};
}

let emit = (_event: SolverEvent) => {};
export function subscribe(callback: typeof emit) {
  emit = callback;
  return () => { emit = () => {}; };
}
let command: Sense | "" = "";
export async function sense(token: Sense) { command = token; }
function takeCommand() {
  const token = command;
  command = "";
  return token;
}
const files = new Map<string, string[]>();
export function artifacts(directory: string) {
  return (files.get(directory) ?? []).map(name => ({name, path: directory + "/" + name, size: 2048}));
}

export async function run({id, outputs, steps = 2000, tend = 0.02}: RunRequest) {
  const directory = "demo/results/" + id;
  const names = { d3plot: "d3plot", binout: "binout0000", csv: "glstat.csv", ascii: "glstat", vtu: "final.vtu", dynain: "dynain" };
  files.set(directory, []);
  emit({id, directory, line: "[Preview] Simulated data · 模拟数据", source: "stdout"});
  let paused = false, stopped = false, step = 0;
  command = "";
  do {
    const token = takeCommand();
    if (token === "pause") paused = true;
    if (token === "resume") paused = false;
    if (token === "stop") stopped = true;
    if (!paused || token) {
      const t = step / steps;
      const ke = 600 * Math.exp(-5 * t) * Math.cos(11 * t) ** 2;
      const ipc: IpcEvent = {event: token ? "sense_switch" : step === 0 ? "init" : step === steps ? "done" : "progress",
        step, time_s: tend * t, tend_s: tend, dt_s: tend / steps * (1 - 0.1 * Math.sin(t * 20)),
        pct: 100 * t, ke_j: ke, ie_j: 600 - ke, te_j: 600, eroded_solids: Math.floor(24 * t),
        ns_per_elem_cycle: 42 + 5 * Math.sin(t * 80), sense_switch: token, stopped};
      emit({id, ipc});
      if (step === steps || stopped) break;
      if (!paused) step = Math.min(steps, step + Math.ceil(steps / 200));
    }
    await new Promise(resolve => setTimeout(resolve, 75));
  } while (!stopped);
  files.set(directory, outputs.map(f => names[f]));
  return {directory, code: 0, stopped};
}

export function pick(kind: string): Promise<string[]> {
  return new Promise(resolve => {
    const input = document.createElement("input");
    input.type = "file";
    input.multiple = kind === "decks" || kind === "folder";
    if (kind === "decks") input.accept = deckExtensions.map(ext => "." + ext).join(",");
    if (kind === "deck") input.accept = ".k,.key,.dyn";
    if (kind === "gmsh") input.accept = ".json";
    if (kind === "folder") input.setAttribute("webkitdirectory", "");
    input.onchange = () => resolve(Array.from(input.files ?? [], f => f.webkitRelativePath || f.name));
    input.oncancel = () => resolve([]);
    input.click();
  });
}
