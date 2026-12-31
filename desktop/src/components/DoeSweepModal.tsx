import { invoke } from "@tauri-apps/api/core";
import { FileDown, FolderOpen, ListPlus } from "lucide-react";
import { useEffect, useRef, useState } from "react";
import { external, pick } from "../api/tauri";
import {
  axisValues, caseCount, complete, finished, summaryCsv, sweeps, type AxisInput, type DeckParam, type DoeAxis,
  type DoeCase, type SweepJob,
} from "../doe";
import { useText } from "../locale";
import type { Job } from "../types";
import { Modal } from "./Shared";

const saveSummary = (outputRoot: string, group: SweepJob[]) =>
  invoke<void>("export_doe_summary", {outputRoot, csv: summaryCsv(group)});

// Remain mounted while the solver works, independently of the selected job.
export function DoeSummaries({jobs, warn}: {jobs: Job[]; warn: (error: string) => void}) {
  const saved = useRef(new Map<string, string>());
  useEffect(() => {
    for (const [root, group] of sweeps(jobs)) {
      if (!complete(group)) continue;
      const stamp = group.map(j => j.status + "-" + j.end).join(",");
      if (saved.current.get(root) === stamp) continue;
      saved.current.set(root, stamp);
      void saveSummary(root, group).catch(e => warn("doe_summary.csv · " + root + " · " + e));
    }
  }, [jobs, warn]);
  return null;
}

function initialAxis(param: DeckParam): AxisInput {
  const value = String(param.value);
  return {name: param.name, mode: "list", list: value, start: value, stop: value, count: "3"};
}

function AxisEditor({axis, index, params, change}: {
  axis: AxisInput; index: number; params: DeckParam[]; change: (value: AxisInput) => void;
}) {
  const t = useText();
  return <div className="info stack">
    <div className="row">
      <strong>{t("参数", "Axis")} {index + 1}</strong>
      <select className="flex-1 mono" value={axis.name} aria-label={t("参数", "Axis") + (index + 1)}
        onChange={e => change(initialAxis(params[e.target.selectedIndex]))}>
        {params.map((p, i) => <option key={i} value={p.name} title={p.raw}>
          {p.name} = {p.value} · {p.kind} · L{p.line}
        </option>)}
      </select>
      <div className="segments">
        <button aria-pressed={axis.mode === "list"} onClick={() => change({...axis, mode: "list"})}>{t("列表", "List")}</button>
        <button aria-pressed={axis.mode === "range"} onClick={() => change({...axis, mode: "range"})}>{t("等距", "Range")}</button>
      </div>
    </div>
    {axis.mode === "list" ? <label className="field small">
      {t("取值，逗号或空格分隔", "Values separated by commas or spaces")}
      <input className="mono" value={axis.list} onChange={e => change({...axis, list: e.target.value})}/>
    </label> : <div className="row">
      {(["start", "stop", "count"] as const).map((key, i) =>
        <label className="field flex-1 small" key={key}>
          {[t("起点", "Start"), t("终点", "Stop"), t("点数", "Count")][i]}
          <input type="number" min={i === 2 ? 1 : undefined} max={i === 2 ? 100 : undefined} step={i === 2 ? 1 : "any"}
            value={axis[key]} onChange={e => change({...axis, [key]: e.target.value})}/>
        </label>)}
    </div>}
  </div>;
}

export default function DoeSweepModal({job, jobs, close, enqueue}: {
  job: Job; jobs: Job[]; close: () => void; enqueue: (cases: DoeCase[]) => void;
}) {
  const t = useText();
  const [params, setParams] = useState<DeckParam[]>();
  const [axes, setAxes] = useState<AxisInput[]>([]);
  const [root, setRoot] = useState(() => job.deck.replace(/\.[^.]+$/, "") + "_doe_" + Date.now());
  const [error, fail] = useState("");
  const [busy, setBusy] = useState(false);
  const [saved, setSaved] = useState("");
  useEffect(() => {
    let valid = true;
    invoke<DeckParam[]>("scan_deck_parameters", {deckPath: job.deck}).then(data => {
      if (!valid) return;
      setParams(data);
      setAxes(data.length ? [initialAxis(data[0])] : []);
    }, e => { if (valid) { fail(String(e)); setParams([]); } });
    return () => { valid = false; };
  }, [job.deck]);

  const grid: DoeAxis[] = [];
  let count = 0, validation = "";
  if (params && axes.length) {
    try {
      for (const axis of axes) {
        const matched = params.filter(p => p.name.toUpperCase() === axis.name.toUpperCase());
        if (matched.length !== 1) throw new Error(t("模型中存在同名参数", "Ambiguous parameter") + " · " + axis.name);
        grid.push({name: axis.name, values: axisValues(axis, matched[0].kind)});
      }
      count = caseCount(grid);
      if (job.config.backend === "ssh" && (!job.report || Object.keys(job.report.supported).some(key => key.startsWith("*INCLUDE")))) {
        validation = t("SSH 仅支持预检通过的独立模型。若含 *INCLUDE 请切换本地后端。",
          "SSH requires a checked, self-contained deck. Switch to a local backend for *INCLUDE.");
      }
    } catch (e) { validation = (e as Error).message; }
  }
  async function run(action: () => Promise<void>) {
    fail(""); setBusy(true); setSaved("");
    try { await action(); }
    catch (e) { fail(String(e)); }
    finally { setBusy(false); }
  }
  const groups = sweeps(jobs);
  return <Modal title={t("DOE 参数扫描", "DOE parameter sweep")} close={close} busy={busy}>
    <code className="break-all">{job.deck}</code>
    {!params ? <p>{t("扫描参数中…", "Scanning parameters…")}</p> : !params.length ? <p className="muted">
      {t("主文件中未找到可扫描的数值参数。", "No literal numeric parameters found in the main deck.")}
    </p> : <fieldset disabled={busy} className="stack">
      <div className="row between">
        <h2>{t("检测到的参数", "Detected parameters")} · {params.length}</h2>
        <label className="row"><input type="checkbox" disabled={params.length < 2} checked={axes.length === 2}
          onChange={e => setAxes(e.target.checked
            ? [axes[0], initialAxis(params.find(p => p.name !== axes[0].name) ?? params[1])] : [axes[0]])}/>
          {t("二维笛卡尔积", "2D Cartesian grid")}
        </label>
      </div>
      {axes.map((axis, i) => <AxisEditor key={i} axis={axis} index={i} params={params}
        change={value => setAxes(axes.map((a, j) => j === i ? value : a))}/>)}
      <label className="field">{t("输出目录", "Output folder")}
        <span className="row">
          <input className="mono flex-1" value={root} onChange={e => setRoot(e.target.value)}/>
          <button title={t("选择目录", "Choose folder")} onClick={() => run(async () => {
            const [path] = await pick("folder");
            if (path) setRoot(path);
          })}><FolderOpen/></button>
        </span>
      </label>
      <p className="muted small">{t("保留源模型并沿用当前配置。运行队列后，所有工况结束时自动写入 doe_summary.csv。",
        "The source is preserved. Cases inherit this job’s settings. Run the queue to write doe_summary.csv once all cases finish.")}</p>
      {validation && <p className="warning">{validation}</p>}
      <div className="row between">
        <strong aria-live="polite">{grid.length === 2 && !!count && grid.map(a => a.values.length).join(" × ") + " = "}
          {count || "—"} / 100 {t("组", "cases")}</strong>
        <button className="primary" disabled={!count || !!validation || !root.trim()} onClick={() => run(async () => {
          const cases = await invoke<DoeCase[]>("generate_doe_sweep", {deckPath: job.deck, outputRoot: root.trim(), axes: grid});
          enqueue(cases);
        })}><ListPlus/>{t("生成并加入队列", "Generate and queue")}</button>
      </div>
    </fieldset>}
    {groups.size > 0 && <h2>{t("扫描汇总", "Sweep summaries")}</h2>}
    {Array.from(groups, ([folder, group]) =>
      <div className="info stack" key={folder}>
        <code className="break-all">{folder}</code>
        <div className="row between">
          <span>{group.filter(finished).length} / {group[0].doe.case_count} {t("已结束", "finished")}</span>
          <button className="ml-auto" disabled={busy || !complete(group)} onClick={() => run(async () => {
            await saveSummary(folder, group); setSaved(folder);
          })}><FileDown/>{t("导出汇总 CSV", "Export summary CSV")}</button>
          <button title={t("打开目录", "Reveal folder")} disabled={busy} onClick={() => run(() => external("folder", folder))}><FolderOpen/></button>
        </div>
        {saved === folder && <p className="good">doe_summary.csv · {t("已导出", "Saved")}</p>}
      </div>)}
    {error && <p role="alert" className="error">{error}</p>}
  </Modal>;
}
