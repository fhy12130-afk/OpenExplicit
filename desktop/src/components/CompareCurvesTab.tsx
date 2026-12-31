import { invoke } from "@tauri-apps/api/core";
import { Download, FolderOpen, RefreshCw } from "lucide-react";
import { useEffect, useMemo, useRef, useState } from "react";
import uPlot from "uplot";
import { artifacts, pick, preview } from "../api/tauri";
import { alignCurves, colors, comparisonCsv, comparisonSvg, formatValue, type Comparison } from "../compare";
import { useText } from "../locale";
import { basename, type Artifact, type Job } from "../types";

interface CurveTable {
  time_column: string;
  id_column: string;
  columns: string[];
  groups: Record<string, [number, ...(number | null)[]][]>;
}

interface Source {
  path: string;
  revision: number;
  table: CurveTable;
  id: string;
  column: number;
}

const priority = ["glstat.csv", "nodout.csv", "spcforc.csv", "rcforc.csv", "secforc.csv"];
const rank = (f: Artifact) => {
  const i = priority.indexOf(basename(f.name).toLowerCase());
  return i < 0 ? priority.length : i;
};

function readTable(path: string): Promise<CurveTable> {
  if (!preview) return invoke("read_curve_file", {path});
  // The browser preview never reads local histories.
  const reference = path.endsWith("glstat");
  const n = reference ? 100 : 150;
  return Promise.resolve({
    time_column: "time_s", id_column: "", columns: ["kinetic_energy_j", "internal_energy_j"],
    groups: {"": Array.from({length: n + 1}, (_, i) => {
      const x = i / n;
      const energy = 600 * Math.exp(-4 * x) * Math.cos((reference ? 10 : 11) * x) ** 2;
      return [0.02 * x, energy, 600 - energy];
    })},
  });
}

function useHistory(fallback: string, revision: number) {
  const [selected, select] = useState("");
  const [source, setSource] = useState<Source>();
  const [error, fail] = useState("");
  const path = selected || fallback;
  useEffect(() => {
    let active = true;
    fail("");
    if (!path) return;
    readTable(path).then(table => {
      if (!active) return;
      setSource(old => {
        const previous = old?.path === path ? old : undefined;
        const id = previous && Object.hasOwn(table.groups, previous.id) ? previous.id : Object.keys(table.groups)[0];
        const preferred = previous && previous.table.columns[previous.column];
        const column = Math.max(0, table.columns.findIndex(name => preferred ? name === preferred :
          !/^(step|cycle|dt_s|time_step|load_factor)$/i.test(name)));
        return {path, revision, table, id, column};
      });
    }, cause => { if (active) fail(String(cause)); });
    return () => { active = false; };
  }, [path, revision]);
  return {path, select, source: !error && source?.path === path && source.revision === revision ? source : undefined, setSource, error, fail};
}

function Picker({name, history, files}: {name: string; history: ReturnType<typeof useHistory>; files: Artifact[]}) {
  const t = useText();
  const {path, select, source, setSource, error} = history;
  async function openFile() {
    try {
      const [file] = await pick("file");
      if (file) select(file);
    } catch (e) { history.fail(String(e)); }
  }
  return <section className="card p-3 space-y-3">
    <div className="row between">
      <h2>{name}</h2>
      {source && <span className="small muted">{source.table.time_column} · {source.table.groups[source.id].length} {t("点", "samples")}</span>}
    </div>
    <div className="row">
      <select aria-label={name + " · " + t("文件", "File")} className="flex-1" title={path}
        disabled={!files.length} value={path} onChange={e => select(e.target.value)}>
        {!path && <option value="">{t("选择文件…", "Select file…")}</option>}
        {path && !files.some(f => f.path === path) && <option value={path}>{basename(path)}</option>}
        {files.map(f => <option key={f.path} value={f.path}>{f.name}</option>)}
      </select>
      <button disabled={preview} onClick={openFile}><FolderOpen/>{t("浏览", "Browse")}</button>
    </div>
    {source && <div className="row">
      <label className="field flex-1"><span className="small muted">{t("Y 列", "Y column")}</span>
        <select value={source.column} onChange={e => setSource({...source, column: Number(e.target.value)})}>
          {source.table.columns.map((label, i) => <option key={i} value={i}>{label}</option>)}
        </select>
      </label>
      {source.table.id_column && <label className="field flex-1">
        <span className="small muted">{source.table.id_column}</span>
        <select value={source.id} onChange={e => setSource({...source, id: e.target.value})}>
          {Object.keys(source.table.groups).map(id => <option key={id} value={id}>{id}</option>)}
        </select>
      </label>}
    </div>}
    {error ? <p role="alert" className="error">{error}</p> : path && !source && <p>{t("读取中…", "Loading…")}</p>}
  </section>;
}

function Overlay({data, residual, dark}: {data: Comparison; residual: boolean; dark: boolean}) {
  const host = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const node = host.current!;
    const style = getComputedStyle(node);
    const axis = {
      stroke: style.getPropertyValue("--muted").trim(),
      grid: {stroke: style.getPropertyValue("--line").trim()},
      ticks: {show: false},
      values: (_: uPlot, values: number[]) => values.map(formatValue),
    };
    const value = (_: uPlot, v?: number | null) => formatValue(v);
    const lines = residual ? ["A", "B", "A − B"] : ["A", "B"];
    const samples: uPlot.AlignedData = [data.time, data.a, data.b];
    if (residual) samples.push(data.residual);
    const size = () => ({width: node.clientWidth, height: Math.min(380, Math.max(230, node.clientWidth / 3))});
    const chart = new uPlot({
      ...size(), scales: {x: {time: false}}, axes: [{...axis, size: 27}, {...axis, size: 90}],
      series: [{label: "Time", value}, ...lines.map((label, i) => ({
        label, value, stroke: colors[i], width: 2, dash: i === 1 ? [8, 5] : [],
        points: {show: data.time.length === 1},
      }))],
    }, samples, node);
    const observer = new ResizeObserver(() => { if (node.clientWidth) chart.setSize(size()); });
    observer.observe(node);
    return () => { observer.disconnect(); chart.destroy(); };
  }, [data, residual, dark]);
  return <div className="card chart"><div ref={host}/></div>;
}

function series({table, id, column}: Source): [number[], number[]] {
  const rows = table.groups[id];
  return [rows.map(r => r[0]), rows.map(r => r[column + 1] ?? NaN)];
}

function label({path, table, id, column}: Source) {
  return [basename(path), id, table.columns[column]].filter(Boolean).join(" · ");
}

export default function CompareCurvesTab({job, dark}: {job: Job; dark: boolean}) {
  const t = useText();
  const [files, list] = useState<Artifact[]>([]);
  const [revision, refresh] = useState(0);
  const [residual, toggle] = useState(false);
  const [error, fail] = useState("");
  const [saved, setSaved] = useState("");
  const [saving, setSaving] = useState(false);
  const a = useHistory(preview ? "demo/glstat.csv" : files[0]?.path ?? "", revision);
  const b = useHistory(preview ? "demo/glstat" : "", revision);
  useEffect(() => {
    if (!job.directory || preview) return;
    let active = true;
    artifacts(job.directory).then(entries => {
      if (active) list(entries.filter(f => /\.(csv|tsv)$/i.test(f.name) ||
        /^(glstat|nodout|spcforc|rcforc)$/i.test(basename(f.name))).sort((x, y) => rank(x) - rank(y)));
    }, e => { if (active) fail(String(e)); });
    return () => { active = false; };
  }, [job.directory, job.status, revision]);

  const result = useMemo(() => {
    if (!a.source || !b.source) return {};
    try { return {data: alignCurves(...series(a.source), ...series(b.source))}; }
    catch (e) { return {error: String(e)}; }
  }, [a.source, b.source]);
  const {data} = result, m = data?.metrics;
  async function save(format: "svg" | "csv") {
    if (!a.source || !b.source || !data) return;
    setSaving(true); fail(""); setSaved("");
    try {
      const labels = [label(a.source), label(b.source)] as const;
      const content = format === "csv" ? comparisonCsv(data, ...labels)
        : comparisonSvg(data, "A · " + labels[0], "B · " + labels[1], residual);
      const path = await invoke<string | null>("export_curve", {format, content});
      if (path) setSaved(path);
    } catch (e) { fail(String(e)); }
    finally { setSaving(false); }
  }
  return <div className="scroll stack pane">
    {preview && <p className="warning">{t("模拟数据 · 请在桌面端读取和导出文件", "Simulated data · Open Desktop to read and export files")}</p>}
    <div className="grid grid-cols-2 gap-3">
      <Picker name="A · OpenExplicit" history={a} files={files}/>
      <Picker name={t("B · 参考曲线", "B · Reference")} history={b} files={files}/>
    </div>
    <p className="muted small">{t("CSV / TSV 或 LS-DYNA ASCII（glstat、nodout、spcforc、rcforc）。请核对单位，B 按重叠区内的 A 时刻线性插值。",
      "CSV / TSV or LS-DYNA ASCII (glstat, nodout, spcforc, rcforc). Check units. B is linearly interpolated at A times within the overlap.")}</p>
    <div className="row flex-wrap">
      <label className="row"><input type="checkbox" checked={residual} onChange={e => toggle(e.target.checked)}/>
        {t("残差", "Residual")} · A − B</label>
      {m && <span className="small muted">{m.overlap_points} {t("个重叠点", "overlap samples")}</span>}
      <button className="ml-auto" title={t("刷新", "Refresh")} disabled={preview}
        onClick={() => { fail(""); setSaved(""); refresh(n => n + 1); }}><RefreshCw/></button>
      <button disabled={preview || !data || saving} onClick={() => save("csv")}><Download/>{t("导出对账 CSV", "Export CSV")}</button>
      <button disabled={preview || !data || saving} onClick={() => save("svg")}><Download/>{t("导出矢量 SVG", "Export SVG")}</button>
    </div>
    {saved && <p className="mono good break-all">{t("已导出", "Saved")} · {saved}</p>}
    {(error || result.error) && <p role="alert" className="error">{error || result.error}</p>}
    {m && data && <>
      <div className="stats" style={{gridTemplateColumns: "repeat(5, 1fr)"}}>
        {([[t("峰值误差 %", "Peak error %"), m.peak_error_pct], ["RMSE", m.rmse], ["NRMSE %", m.nrmse_pct],
          [t("最大绝对误差", "Max abs error"), m.max_abs_error], [t("冲量误差 %", "Impulse error %"), m.impulse_error_pct]] as const)
          .map(([key, value]) => <div key={key}><span>{key}</span>
            <b className="break-all" style={{fontSize: "14px"}} title={String(value)}>{formatValue(value)}</b></div>)}
      </div>
      <Overlay data={data} residual={residual} dark={dark}/>
      <p className="small muted mono">{t("峰值", "Peak")} A / B · {formatValue(m.peak_a)} / {formatValue(m.peak_b)}
        {"　"}{t("冲量", "Impulse")} A / B · {formatValue(m.impulse_a)} / {formatValue(m.impulse_b)}</p>
    </>}
  </div>;
}
