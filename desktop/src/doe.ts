import type { Job } from "./types";

export interface DeckParam {
  name: string; kind: "R" | "I"; value: number; line: number; raw: string;
}
export interface DoeAxis { name: string; values: number[] }
export interface AxisInput {
  name: string; mode: "range" | "list"; start: string; stop: string; count: string; list: string;
}
export interface DoeCase {
  deck_path: string; output_root: string; parameters: Record<string, number>; case_count: number;
}

const maxCases = 100;

function numeric(text: string): number {
  const token = text.trim().replace(/[Dd]/, "e");
  if (!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(token) || !Number.isFinite(Number(token)))
    throw new Error("请输入有限数字 · Enter finite decimal values");
  return Number(token);
}

export function axisValues(axis: AxisInput, kind: DeckParam["kind"]): number[] {
  let values: number[];
  if (axis.mode === "list") {
    const parts = axis.list.trim().split(/\s*[,，;]\s*|\s+/);
    if (parts.length > maxCases) throw new Error("最多 100 个值 · At most 100 values");
    values = parts.map(numeric);
  } else {
    const start = numeric(axis.start), stop = numeric(axis.stop), count = numeric(axis.count);
    if (!Number.isInteger(count) || count < 1 || count > maxCases)
      throw new Error("点数应为 1–100 的整数 · Count must be an integer from 1 to 100");
    values = Array.from({length: count}, (_, i) => {
      if (!i) return start;
      if (i === count - 1) return stop;
      return start + (stop - start) / (count - 1) * i;
    });
  }
  if (!values.every(Number.isFinite)) throw new Error("数值超出范围 · Numeric overflow");
  if (kind === "I" && !values.every(Number.isSafeInteger))
    throw new Error(axis.name + " 需要整数取值 · All samples must be safe integers");
  return values;
}

export function caseCount(axes: DoeAxis[]): number {
  if (axes.length < 1 || axes.length > 2 || new Set(axes.map(a => a.name.toUpperCase())).size !== axes.length)
    throw new Error("请选择一或两个不同的参数 · Choose one or two distinct parameters");
  const total = axes.reduce((n, axis) => n * axis.values.length, 1);
  if (total < 1 || total > maxCases)
    throw new Error(total + " · 每次限 1–100 组 · A sweep requires 1–100 cases");
  return total;
}

export type SweepJob = Job & {doe: DoeCase};

export function sweeps(jobs: Job[]): Map<string, SweepJob[]> {
  const groups = new Map<string, SweepJob[]>();
  for (const job of jobs) {
    if (!job.doe) continue;
    const key = job.doe.output_root;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key)!.push(job as SweepJob);
  }
  return groups;
}

export function finished(j: Job) {
  return ["success", "failed", "stopped", "blocked"].includes(j.status);
}

export function complete(group: SweepJob[]) {
  return group.length === group[0]?.doe.case_count && group.every(finished);
}

function csvRow(fields: (string | number | undefined)[]) {
  return fields.map(value => {
    const text = String(value ?? "");
    return /[",\r\n]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
  }).join(",") + "\r\n";
}

// Keep failed and blocked cases visible. Missing IPC values are left blank.
export function summaryCsv(group: SweepJob[]) {
  if (!complete(group)) throw new Error("Incomplete sweep");
  const keys = Object.keys(group[0].doe.parameters);
  let csv = csvRow(["case", "status", ...keys.map(name => "param_" + name), "backend", "precision",
    "elapsed_s", "step", "time_s", "ke_j", "ie_j", "te_j", "eroded_solids", "deck", "output_directory"]);
  group.forEach((job, i) => {
    const last = job.events.at(-1);
    csv += csvRow([i + 1, job.status, ...keys.map(name => job.doe.parameters[name]),
      job.config.backend, job.config.precision, job.start !== undefined && job.end !== undefined
        ? (job.end - job.start) / 1000 : undefined,
      last?.step, last?.time_s, last?.ke_j, last?.ie_j, last?.te_j, last?.eroded_solids, job.deck, job.directory]);
  });
  return csv;
}
