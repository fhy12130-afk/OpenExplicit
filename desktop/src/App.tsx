import { Activity, Boxes, ChartSpline, FileCheck2, FolderOpen, Play, Terminal, UploadCloud, X } from "lucide-react";
import { useCallback, useEffect, useLayoutEffect, useRef, useState } from "react";
import * as api from "./api/tauri";
import { samples } from "./api/preview";
import TopBar from "./components/TopBar";
import JobQueueSidebar from "./components/JobQueueSidebar";
import PreflightConfigTab from "./components/PreflightConfigTab";
import LiveMonitorTab from "./components/LiveMonitorTab";
import ConsoleLogTab from "./components/ConsoleLogTab";
import ArtifactsPreviewTab from "./components/ArtifactsPreviewTab";
import CompareCurvesTab from "./components/CompareCurvesTab";
import DoeSweepModal, { DoeSummaries } from "./components/DoeSweepModal";
import TemplateStudioModal from "./components/TemplateStudioModal";
import SettingsModal from "./components/SettingsModal";
import D3dumpWizardModal from "./components/D3dumpWizardModal";
import { StatusBadge } from "./components/Shared";
import { Locale, useText } from "./locale";
import { appendEvents, createJob, formatLabel, nextJob, recheckJob, validConfig } from "./queue";
import { basename, busy, type HardwareInfo, type Job, type QualityState, type Settings, type SolverEvent } from "./types";

const preferenceKey = "openexplicit.settings.v2";
function preferences(): Settings {
  const defaults: Settings = {lang: "zh", dark: true, solver: "", paraview: "", lsprepost: "", lsdyna: "", sshHost: ""};
  try { return {...defaults, ...JSON.parse(localStorage.getItem(preferenceKey) || "{}")}; }
  catch { return defaults; }
}

export default function App() {
  const [settings, setSettings] = useState(preferences);
  useLayoutEffect(() => {
    document.documentElement.classList.toggle("dark", settings.dark);
    document.documentElement.lang = settings.lang === "zh" ? "zh-CN" : "en";
    try { localStorage.setItem(preferenceKey, JSON.stringify(settings)); }
    catch { /* Preferences remain in memory when storage is unavailable. */ }
  }, [settings]);
  return <Locale.Provider value={settings.lang}>
    <Workbench settings={settings} update={patch => setSettings({...settings, ...patch})}/>
  </Locale.Provider>;
}

function Workbench({settings, update}: {settings: Settings; update: (patch: Partial<Settings>) => void}) {
  const t = useText();
  const [jobs, setJobs] = useState<Job[]>(() => api.preview ? samples.map(createJob) : []);
  const [selected, choose] = useState("");
  const [tab, show] = useState(0);
  const [modal, open] = useState<"settings" | "bridge" | "doe" | "studio" | null>(null);
  const [hardware, detect] = useState<HardwareInfo>();
  const [lastQuery, refresh] = useState(0);
  const [error, warn] = useState("");
  const [hover, drag] = useState(false);
  const [listening, ready] = useState(false);
  const [mode, play] = useState(""); // empty, "all", or a single job id
  const active = useRef("");
  const pending = useRef<SolverEvent[]>([]);
  const current = jobs.find(j => j.id === selected) ?? jobs[0];
  const change = useCallback((id: string, patch: Partial<Job>) =>
    setJobs(list => list.map(j => j.id === id ? {...j, ...patch} : j)), []);
  const enqueue = useCallback((paths: string[]) => {
    const batch = paths.map(createJob);
    if (!batch.length) return;
    refresh(n => n + 1);
    setJobs(list => [...list, ...batch]);
    choose(batch[0].id); show(0);
    return batch[0];
  }, []);
  const importPaths = useCallback(async (paths: string[]) => {
    if (!paths.length) return;
    try {
      const decks = await api.collectDecks(paths);
      if (!decks.length) warn(t("未找到支持的模型文件", "No supported decks found") + " (.k, .key, .dyn, .inp, .msh)");
      else enqueue(decks);
    } catch (e) { warn(String(e)); }
  }, [enqueue, settings.lang]);
  const add = (folder = false) => api.pick(folder ? "folder" : "decks").then(importPaths, e => warn(String(e)));
  const flush = useCallback(() => {
    if (!pending.current.length) return;
    const batch = pending.current;
    pending.current = [];
    const id = batch[0].id;
    setJobs(list => list.map(j => j.id === id ? appendEvents(j, batch) : j));
  }, []);

  useEffect(() => {
    let valid = true;
    const unsub = api.subscribe(event => {
      if (event.id === active.current) pending.current.push(event);
    });
    unsub.then(() => { if (valid) ready(true); }, e => warn(String(e)));
    const timer = setInterval(flush, 75);
    return () => { valid = false; clearInterval(timer); void unsub.then(fn => fn(), () => {}); };
  }, [flush]);

  useEffect(() => {
    const veto = api.subscribeBusy(() => warn(t("求解或提取中。请先停止作业或等待完成。", "Stop the job or wait for extraction before closing.")));
    const unsub = api.subscribeDrop(drag, importPaths);
    for (const listener of [unsub, veto]) listener.catch(e => warn(String(e)));
    return () => {
      for (const listener of [unsub, veto]) void listener.then(fn => fn(), () => {});
    };
  }, [importPaths]);

  useEffect(() => {
    let valid = true;
    api.detectHardware(settings.solver).then(hw => { if (valid) detect(hw); }, e => {
      if (valid) { detect(undefined); warn(String(e)); }
    });
    return () => { valid = false; };
  }, [settings.solver, lastQuery]);

  const checking = jobs.find(j => j.status === "checking");
  useEffect(() => {
    if (!checking) return;
    let valid = true;
    api.checkDeck(settings.solver, checking.deck, checking.config.gmshConfig).then(report => {
      if (valid) change(checking.id, {report, status: report.unsupported_blockers.length ? "blocked" : "ready"});
    }).catch(e => {
      if (valid) change(checking.id, {status: "failed", error: String(e)});
    });
    return () => { valid = false; };
  }, [checking?.id, checking?.config.gmshConfig, settings.solver, change]);

  const runnable = (j: Job) => j.status === "ready" && validConfig(j.config, settings, hardware, j.format);
  useEffect(() => {
    if (!listening || !mode || active.current || jobs.some(busy)) return;
    const next = nextJob(jobs, mode, settings, hardware);
    if (!next) { play(""); return; }
    if (next.status === "checking") return;
    const {id, deck, config} = next;
    active.current = id;
    change(id, {status: "running", start: Date.now(), end: undefined, error: undefined, logs: [], events: [], directory: undefined});
    choose(id); show(1);
    const run = async () => {
      let result: Partial<Job>;
      try {
        const {code, directory, stopped} = await api.run({...config, id, deck, solver: settings.solver, sshHost: settings.sshHost});
        result = {directory, status: stopped ? "stopped" : code === 0 ? "success" : "failed",
          error: code && !stopped ? t("求解器退出码 ", "Solver exit code ") + code : undefined};
      } catch (e) { result = {status: "failed", error: String(e)}; }
      flush();
      active.current = "";
      change(id, {...result, end: Date.now()});
      play(prev => prev === id ? "" : prev);
    };
    void run();
  }, [mode, jobs, settings, hardware, listening, flush, change]);

  const tabs = [
    [FileCheck2, t("预检与配置", "Preflight & config")],
    [Activity, t("实时监测", "Live monitor")],
    [Terminal, t("控制台", "Console")],
    [Boxes, t("结果与预览", "Artifacts & preview")],
    [ChartSpline, t("曲线对账", "Curve Compare")],
  ] as const;
  const configure = () => open("settings");
  const close = () => open(null);
  const recheck = () => change(current.id, recheckJob(current.config));
  const inspect = async (job: Job) => {
    const request: QualityState = {status: "loading"};
    change(job.id, {quality: request});
    let quality: QualityState;
    try {
      const result = await api.inspectMeshQuality(settings.solver, job.deck, job.config.gmshConfig);
      quality = {status: "ready", result};
    } catch (e) { quality = {status: "error", message: String(e)}; }
    // A recheck or changed Gmsh binding invalidates an in-flight result.
    setJobs(list => list.map(j => j.quality === request ? {...j, quality} : j));
  };
  return <div className="workbench" onDragOver={e => {
    if (api.preview) { e.preventDefault(); drag(true); }
  }} onDragLeave={e => { if (api.preview && !e.relatedTarget) drag(false); }} onDrop={e => {
    if (api.preview) {
      e.preventDefault(); drag(false);
      void importPaths(Array.from(e.dataTransfer.files, f => f.name));
    }
  }}>
    <TopBar hardware={hardware} settings={settings} update={update} add={add} configure={configure}
      studio={() => open("studio")}
      sweep={current && current.format !== "gmsh" ? () => open("doe") : undefined}
      bridge={() => open("bridge")} busy={!!mode || jobs.some(busy)}/>
    {error && <div className="banner row error" role="alert">
      <span>{error}</span><button className="icon ml-auto" title={t("关闭", "Close")} onClick={() => warn("")}><X/></button>
    </div>}
    <div className="workspace">
      <JobQueueSidebar jobs={jobs} selected={current?.id ?? ""} choose={choose} add={() => add()}
        remove={id => setJobs(list => list.filter(j => j.id !== id || busy(j)))}
        playing={mode === "all"} toggle={() => play(mode === "all" ? "" : "all")}
        canRun={listening && jobs.some(runnable)}/>
      {!current ? <main className="empty">
        <div className="hero-grid"><UploadCloud/></div>
        <h1>{t("拖入模型文件或文件夹", "Drop decks or folders")}</h1>
        <p className="mono">LS-DYNA (.k .key .dyn) · Abaqus (.inp) · Gmsh (.msh)</p>
        <p className="muted">{t("导入时自动检查关键字、网格和内存需求", "Check keywords, mesh counts and memory on import")}</p>
        <button className="primary" onClick={() => add()}><FolderOpen/>{t("选择模型", "Choose a deck")}</button>
      </main> : <main className="inspector">
        <div className="job-heading row between">
          <div className="min-w-0">
            <div className="row"><h1 className="truncate">{basename(current.deck)}</h1>
              <span className="format-badge">{formatLabel[current.format]}</span><StatusBadge job={current}/></div>
            <p className="mono muted truncate" title={current.deck}>{current.deck}</p>
          </div>
          {!busy(current) && <button className="primary" disabled={!current.report || !!current.report.unsupported_blockers.length ||
            !validConfig(current.config, settings, hardware, current.format) || jobs.some(busy) || !!mode || !listening}
            onClick={() => {if (current.status !== "ready") recheck(); play(current.id);}}>
            <Play/>{current.start ? t("重新运行", "Run again") : t("运行作业", "Run job")}
          </button>}
        </div>
        <nav className="row">{tabs.map(([Icon, label], i) =>
          <button key={i} aria-pressed={tab === i} onClick={() => show(i)}><Icon/>{label}</button>)}</nav>
        {current.error && <p className="banner error" role="alert">{current.error}</p>}
        <div className="tab-body" key={current.id}>
          {tab === 0 && <PreflightConfigTab job={current} hardware={hardware} settings={settings} configure={configure}
            update={config => change(current.id, config.gmshConfig !== current.config.gmshConfig ? recheckJob(config) : {config})}
            inspectQuality={() => inspect(current)} check={recheck} refresh={() => refresh(n => n + 1)}/>}
          {tab === 1 && <LiveMonitorTab job={current} dark={settings.dark}/>}
          {tab === 2 && <ConsoleLogTab logs={current.logs}/>}
          {tab === 3 && <ArtifactsPreviewTab job={current} settings={settings} enqueue={path => enqueue([path])}/>}
          {tab === 4 && <CompareCurvesTab job={current} dark={settings.dark}/>}
        </div>
      </main>}
    </div>
    <DoeSummaries jobs={jobs} warn={warn}/>
    {modal === "studio" && <TemplateStudioModal close={close} enqueue={path => {
      const job = enqueue([path]);
      if (job) void inspect(job);
      close();
    }}/>}
    {modal === "doe" && current && <DoeSweepModal key={current.id} job={current} jobs={jobs} close={close} enqueue={cases => {
      const batch = cases.map(doe => ({...createJob(doe.deck_path), config: current.config, doe}));
      setJobs(list => [...list, ...batch]);
      choose(batch[0].id); show(0); close();
    }}/>}
    {modal === "settings" && <SettingsModal settings={settings} hardware={hardware} close={close} save={s => {
      if (s.solver !== settings.solver) setJobs(list => list.map(j => j.start || busy(j)
        ? {...j, quality: undefined} : {...j, ...recheckJob(j.config)}));
      warn(""); update(s); refresh(n => n+1); close();
    }}/>}
    {modal === "bridge" && <D3dumpWizardModal initial={current?.format === "lsdyna" ? current.deck : ""} solver={settings.lsdyna} close={close} enqueue={path => enqueue([path])}/>}
    {hover && <div className="drop-overlay"><UploadCloud/>{t("松开以导入模型", "Release to import decks")}</div>}
  </div>;
}
