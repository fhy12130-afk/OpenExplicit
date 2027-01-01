import {
  AlertTriangle, CheckCircle2, ChevronRight, CircleSlash, Cpu, Database, FileSearch,
  FolderOpen, Gauge, Layers3, Network, RefreshCw, Settings2, SlidersHorizontal, X,
} from "lucide-react";
import { useState } from "react";
import { canSubcycle, metalGpus, subcycleHint, subcycleRatios, validConfig } from "../queue";
import { peekLines, pick } from "../api/tauri";
import { memory, metalLabel, useText } from "../locale";
import { basename, busy, formats, type Blocker, type Config, type HardwareInfo, type Job, type Settings, type Snippet } from "../types";
import { Modal, PathField } from "./Shared";
import MeshQualityPanel from "./MeshQualityPanel";

function GmshConfig({file, select}: {file?: string; select: (file?: string) => void}) {
  const t = useText();
  const [error, warn] = useState("");
  async function browse() {
    try {
      warn("");
      const [path] = await pick("gmsh");
      if (path) select(path);
    } catch (e) { warn(String(e)); }
  }
  return <div className="field">
    <span>{t("Gmsh 求解配置", "Gmsh solve configuration")} · JSON</span>
    <div className="row">
      <button className="flex-1" title={file} onClick={browse}><FolderOpen/>
        <span className="truncate">{file ? basename(file) : t("选择配置文件", "Choose configuration")}</span>
      </button>
      {file && <button className="icon" title={t("清除配置", "Clear configuration")} onClick={() => select()}><X/></button>}
    </div>
    {!file && <p className="warning small">{t("可直接体检原始网格。求解前请指定材料、边界和分析配置。",
      "Raw mesh inspection is available. To solve, supply materials, boundaries and analysis settings.")}</p>}
    {error && <p className="error">{error}</p>}
  </div>;
}

function Usage({label, estimate, free, total, recommended}: {
  label: string; estimate: number; free?: number; total?: number; recommended?: number;
}) {
  const t = useText();
  const over = free !== undefined && estimate > free || recommended !== undefined && estimate > recommended;
  return <div className={over ? "usage warning" : "usage"}>
    <div className="row between"><b>{label}</b>
      <span className="mono">{memory(estimate)} / {free === undefined ? "—" : memory(free)}</span>
    </div>
    <progress value={free === undefined ? 0 : Math.min(estimate, free || 1)} max={free || 1}/>
    <div className="row between small"><span>{over && <><AlertTriangle/>{t("预计超出预算", "Over budget")}</>}</span>
      <span className="muted">{recommended !== undefined ? t("建议工作集 ", "Recommended working set ") + memory(recommended)
        : total === undefined ? t("无本机容量数据", "Local capacity unavailable") : t("总容量 ", "Total ") + memory(total)}</span>
    </div>
  </div>;
}

function KeywordGroup({ignored = false, entries}: {ignored?: boolean; entries: Record<string, number>}) {
  const t = useText();
  return <details className="keyword-group">
    <summary className="row">
      {ignored ? <CircleSlash className="warning"/> : <CheckCircle2 className="good"/>}
      {ignored ? t("兼容忽略", "CompatIgnored") : t("已支持", "Supported")}
      <span className="count ml-auto">{Object.keys(entries).length}</span>
      <ChevronRight className="chevron"/>
    </summary>
    {Object.entries(entries).map(([key, n]) => <div className="row between mono keyword" key={key}><span>{key}</span><b>{n}</b></div>)}
    {!Object.keys(entries).length && <p className="muted">{t("无", "None")}</p>}
  </details>;
}

function SourceModal({blocker, close, snippet, error}: {
  blocker: Blocker; close: () => void; snippet?: Snippet; error?: string;
}) {
  const t = useText();
  return <Modal title={blocker.keyword} close={close}>
    <div className="error">{blocker.reason}</div>
    <div className="mono break-all">{blocker.file} · {blocker.line}</div>
    {error ? <p className="error">{error}</p> : snippet ?
      <pre className="source scroll">{snippet.lines.map(line =>
        <div key={line.num} className={line.highlight ? "highlight" : ""}>
          <span>{line.num}</span>{line.text}
        </div>)}</pre> : <p>{t("读取源文件…", "Reading source…")}</p>}
  </Modal>;
}

function Choice<T extends string>({label, options, value, change, lockReason}: {
  label: string; options: T[]; value: T; change: (v: T) => void; lockReason?: string;
}) {
  return <div className="field" title={lockReason}>
    <span>{label}</span>
    <div className="segments">
      {options.map(v => <button key={v} aria-pressed={value === v} disabled={!!lockReason && value !== v} onClick={() => change(v)}>{v}</button>)}
    </div>
  </div>;
}

export default function PreflightConfigTab({job, hardware, settings, update, check, refresh, configure, inspectQuality}: {
  job: Job; hardware?: HardwareInfo; settings: Settings; update: (cfg: Config) => void;
  check: () => void; refresh: () => void; configure: () => void; inspectQuality: () => void;
}) {
  const t = useText();
  const [source, setSource] = useState<{blocker: Blocker; snippet?: Snippet; error?: string}>();
  function inspect(blocker: Blocker) {
    setSource({blocker});
    const apply = (result: {snippet?: Snippet; error?: string}) =>
      setSource(old => old?.blocker === blocker ? {blocker, ...result} : old);
    peekLines(settings.solver, blocker.file, blocker.line)
      .then(snippet => apply({snippet}), e => apply({error: String(e)}));
  }
  const {report: r, config: c} = job;
  const hint = subcycleHint(job);
  const set = (patch: Partial<Config>) => {
    const next = {...c, ...patch};
    if (!canSubcycle(next)) next.subcycle = undefined;
    update(next);
  };
  const blockers = r?.unsupported_blockers ?? [];
  const cuda = hardware?.gpus?.find(g => g.backend !== "metal");
  const metal = metalGpus(hardware)[0];
  const useMetal = c.backend === "metal";
  const useCuda = c.backend === "cuda" || c.backend === "gpu";
  const showMetal = metal && (useMetal || !cuda);
  const remote = c.backend === "ssh";
  const automatic = t("按模型", "Deck");
  const optionalNumber = (text: string) => text === "" ? undefined : Number(text);
  return <div className="preflight">
    <section className="scroll stack pane">
      <div className="row"><FileSearch/><h2>{t("模型预检", "Deck preflight")}</h2>
        <button className="ghost ml-auto" disabled={busy(job) || job.status === "checking"} onClick={check}><RefreshCw/>{t("重新检查", "Recheck")}</button>
      </div>
      {!r && <div className="info">{job.status === "checking" ? t("正在读取关键字和网格…", "Reading keywords and mesh…") : t("预检未完成，请检查文件和求解器路径。", "Check the deck and solver paths to retry preflight.")}</div>}
      {r && <>
        <div className="stats">
          {([["nodes", t("节点", "Nodes")], ["elements", t("单元", "Elements")], ["parts", t("部件", "Parts")]] as const)
            .map(([key, title]) => <div key={key}><span>{title}</span><b>{r.counts[key].toLocaleString("en")}</b></div>)}
        </div>
        <div className="element-counts row muted">
          {([["solids", t("实体", "Solid")], ["shells", t("壳", "Shell")], ["beams", t("梁", "Beam")], ["discretes", t("离散", "Discrete")], ["masses", t("质量", "Mass")]] as const)
            .map(([key, title]) => <span key={key}>{title} <b>{r.counts[key].toLocaleString("en")}</b></span>)}
        </div>
        <MeshQualityPanel quality={job.quality} disabled={busy(job) || !!blockers.length}
          inspect={inspectQuality} lang={settings.lang}/>
        <div className="card">
          <div className={"row blocker-title " + (blockers.length ? "error" : "")}>
            <AlertTriangle/>{t("阻止运行", "UnsupportedBlocker")}<span className="count ml-auto">{blockers.length}</span>
          </div>
          {blockers.map((b, i) => <button key={i} className="blocker" onClick={() => inspect(b)}>
            <span><b>{b.keyword}</b> · {basename(b.file)} L{b.line}<small>{b.reason}</small></span><ChevronRight/>
          </button>)}
          <KeywordGroup entries={r.supported}/>
          <KeywordGroup ignored entries={r.compat_ignored}/>
        </div>
        <div className="row"><Gauge/><h2>{t("内存预估", "Memory estimates")}</h2>
          <span className="muted small ml-auto">{t("需求 / 本机可用", "Required / local free")}</span>
          <button className="icon" title={t("刷新硬件", "Refresh hardware")} onClick={refresh}><RefreshCw/></button>
        </div>
        <div className="card memory stack">
          <Usage label="CPU RAM" estimate={r.estimated_cpu_ram_mb} free={hardware?.ram_available_mb} total={hardware?.ram_total_mb}/>
          {showMetal ? <Usage label={"Metal · FP32 · " + t("共享内存", "shared RAM")} estimate={r.estimated_gpu_vram_fp32_mb}
            free={hardware?.ram_available_mb} recommended={metal.vram_total_mb}/> : <>
            <Usage label={"VRAM · " + c.precision.toUpperCase()} estimate={c.precision === "fp32" ? r.estimated_gpu_vram_fp32_mb : r.estimated_gpu_vram_fp64_mb}
              free={cuda?.vram_free_mb} total={cuda?.vram_total_mb}/>
            <div className="muted small">{cuda ? "#" + cuda.index + " · " + cuda.name : t("未检测到可用 GPU", "No available GPU")}</div>
          </>}
        </div>
      </>}
    </section>
    <section className="scroll stack pane config">
      <div className="row"><SlidersHorizontal/><h2>{t("求解配置", "Solver configuration")}</h2></div>
      <fieldset disabled={busy(job)} className="stack">
        {job.format === "gmsh" && <GmshConfig file={c.gmshConfig} select={gmshConfig => set({gmshConfig})}/>}
        <div className="field">
          <span>{t("计算设备", "Compute device")}</span>
          <div className="segments devices">
            <button onClick={() => set({backend: "cpu"})} aria-pressed={c.backend === "cpu"}><Cpu/>CPU</button>
            {(!metal || hardware?.cuda_available || useCuda) &&
              <button disabled={!hardware?.cuda_available} title={cuda?.name ?? t("CUDA 不可用", "CUDA unavailable")}
                onClick={() => set({backend: "cuda"})} aria-pressed={useCuda}><Layers3/>NVIDIA GPU</button>}
            {job.format === "lsdyna" && <button onClick={() => set({backend: "ssh"})} aria-pressed={remote}><Network/>SSH</button>}
            {(metal || useMetal) && <button className="metal" disabled={!metal} aria-pressed={useMetal}
              title={t("仅适用于显式 Hex8 实体。含壳、梁或接触的模型请选 CPU。", "Explicit Hex8 solids only. Choose CPU for shells, beams or contact.")}
              onClick={() => set({backend: "metal", precision: "fp32"})}>
              <Layers3/><span>Apple GPU (Metal · FP32)
                <small>{metal ? metalLabel(metal, t) : t("Metal 不可用", "Metal unavailable")}</small>
              </span>
            </button>}
          </div>
        </div>
        {remote ? <div className="info stack">
          <button className="row" onClick={configure}><Settings2/>{settings.sshHost || t("配置 SSH 主机", "Configure SSH host")}</button>
          <p>{t("仅上传独立 .k 文件，在远程 GPU 上运行并取回所选输出。请移除本地检查点与 dynain 路径。", "Uploads one self-contained .k, runs on the remote GPU and fetches selected outputs. Clear local checkpoint and dynain paths.")}</p>
        </div> : <label className="row between">
          {t("CPU 线程数", "CPU threads")}
          <select value={c.threads} onChange={e => set({threads: Number(e.target.value)})}>
            <option value={0}>{t("自动", "Auto")} {hardware && "· " + hardware.cpu_cores}</option>
            {Array.from({length: hardware?.cpu_cores || 16}, (_, i) => <option key={i} value={i + 1}>{i + 1}</option>)}
          </select>
        </label>}
        <Choice label={t("计算精度", "Precision")} options={["FP32", "FP64"]} value={c.precision.toUpperCase()}
          lockReason={useMetal ? t("Apple Metal 硬件原生支持 FP32", "Apple Metal supports FP32 natively") : undefined}
          change={v => set({precision: v === "FP32" ? "fp32" : "fp64"})}/>
        <Choice label={t("装配方式", "Assembly")} options={["Gather", "Atomic"]} value={c.assembly === "gather" ? "Gather" : "Atomic"} change={v => set({assembly: v === "Gather" ? "gather" : "atomic"})}/>
        <label className="field">
          <span className="row between">{t("显式多步长子循环", "Multi-rate subcycling")}
            {hint && <span className="count" title={t("中位稳定步长与最小值之比", "Median / minimum stable step")}>CFL {hint.toFixed(1)}×</span>}
          </span>
          <select value={c.subcycle ?? 0} disabled={!canSubcycle(c)}
            onChange={e => set({subcycle: Number(e.target.value) as Config["subcycle"]})}>
            <option value={0}>{t("关闭", "Off")}</option>
            {subcycleRatios.map(n => <option key={n} value={n}>{n}×</option>)}
          </select>
          <span className="small muted">{t("适用于 CPU 或 CUDA 上的 Gather 显式实体网格", "For explicit solid meshes with CPU or CUDA Gather")}</span>
        </label>
        <div className="field">
          <div className="row"><Database/>{remote ? t("输出并下载", "Write and fetch") : t("输出格式", "Outputs")}</div>
          <div className="formats">
            {formats.map(f => <label key={f}>
              <input type="checkbox" checked={c.outputs.includes(f)} onChange={e => set({outputs: e.target.checked ? [...c.outputs, f] : c.outputs.filter(x => x !== f)})}/>
              {["vtu", "csv", "ascii"].includes(f) ? f.toUpperCase() : f}
            </label>)}
          </div>
        </div>
        <details className="advanced">
          <summary className="row"><ChevronRight className="chevron"/>{t("高级设置", "Advanced")}</summary>
          <div className="stack">
            <div className="grid grid-cols-2 gap-3">
              <label className="field">{t("终止时间", "End time")} (s)
                <input type="number" step="any" min="0" value={c.tend ?? ""} placeholder={automatic} onChange={e => set({tend: optionalNumber(e.target.value), steps: undefined})}/>
              </label>
              <label className="field">{t("累计步数", "Target steps")}
                <input type="number" min="1" value={c.steps ?? ""} placeholder={automatic} onChange={e => set({steps: optionalNumber(e.target.value), tend: undefined})}/>
              </label>
              <label className="field">{t("隐式求解器", "Implicit solver")}
                <select value={c.implicitSolver} onChange={e => set({implicitSolver: e.target.value as Config["implicitSolver"]})}>
                  <option value="auto">Auto</option><option value="ldl">LDL</option><option value="pcg">PCG</option>
                </select>
              </label>
              <label className="field">{t("后模态阶数", "Post-modal modes")}
                <input type="number" min="1" value={c.postModal ?? ""} placeholder={t("关闭", "Off")} onChange={e => set({postModal: optionalNumber(e.target.value)})}/>
              </label>
            </div>
            <PathField label={t("从检查点恢复", "Resume checkpoint")} value={c.checkpoint ?? ""} change={v => set({checkpoint: v || undefined})}/>
            {job.format === "lsdyna" && <PathField label={t("串联前一阶段 dynain", "Chain previous dynain")} value={c.dynain ?? ""} change={v => set({dynain: v || undefined})}/>}
          </div>
        </details>
        {useMetal && c.postModal !== undefined
          ? <p className="warning">{t("Metal 不支持后模态分析。请在高级设置中清空后模态阶数或改用 CPU。", "Clear post-modal modes in Advanced settings or switch to CPU. Metal supports explicit analysis only.")}</p>
          : !validConfig(c, settings, hardware) && <p className="warning">{t("请检查计算设备、路径和正数参数。", "Check device, paths and positive numeric values.")}</p>}
      </fieldset>
    </section>
    {source && <SourceModal {...source} close={() => setSource(undefined)}/>}
  </div>;
}
