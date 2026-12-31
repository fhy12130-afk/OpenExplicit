import { ArrowRight, File, FolderOpen, RefreshCw } from "lucide-react";
import { useEffect, useState } from "react";
import * as api from "../api/tauri";
import { useText } from "../locale";
import type { Artifact, Job, Settings } from "../types";
import VtuCanvas3D from "./VtuCanvas3D";

export default function ArtifactsPreviewTab({job, settings, enqueue}: {
  job: Job; settings: Settings; enqueue: (path: string) => void;
}) {
  const t = useText();
  const [files, setFiles] = useState<Artifact[]>([]);
  const [selected, select] = useState("");
  const [update, refresh] = useState(0);
  const [error, setError] = useState("");
  const [loading, setLoading] = useState(false);
  const dir = job.directory;
  useEffect(() => {
    if (!dir) { setFiles([]); return; }
    let active = true;
    setError("");
    setLoading(true);
    api.artifacts(dir).then(entries => {
      if (!active) return;
      setFiles(entries);
      select(prev => entries.find(f => f.path === prev)?.path ??
        entries.find(f => /(^|\/)(final|last)\.vtu$/i.test(f.name))?.path ??
        entries.filter(f => /\.vtu$/i.test(f.name)).at(-1)?.path ?? entries[0]?.path ?? "");
    }, err => { if (active) setError(String(err)); }).finally(() => { if (active) setLoading(false); });
    return () => { active = false; };
  }, [dir, update, job.status]);
  const targets = {
    folder: dir,
    paraview: /\.(pvd|vtu|vtk)$/i.test(selected) ? selected :
      files.find(f => /\.pvd$/i.test(f.name))?.path ?? files.find(f => /\.(vtu|vtk)$/i.test(f.name))?.path,
    lsprepost: /(?:^|[\\/])(?:d3plot|d3eigv|binout0000|dynain|[^/]+\.k)$/i.test(selected) ? selected :
      files.find(f => /(^|\/)d3plot$/i.test(f.name))?.path ?? files.find(f => /(^|\/)(d3eigv|binout0000|dynain)$/i.test(f.name))?.path,
  };
  function open(tool: keyof typeof targets) {
    setError("");
    api.external(tool, targets[tool]!, tool === "folder" ? "" : settings[tool])
      .catch(e => setError(String(e)));
  }
  const dynain = files.find(f => /(^|[/.\\])dynain$/i.test(f.name));
  const next = /(^|[/.\\])dynain$/i.test(selected) ? selected : dynain?.path;
  return <div className="pane stack scroll">
    <div className="row flex-wrap">
      <button disabled={!dir} onClick={() => open("folder")}><FolderOpen/>{t("打开目录", "Reveal folder")}</button>
      <button disabled={!targets.paraview} title={targets.paraview} onClick={() => open("paraview")}>ParaView</button>
      <button disabled={!targets.lsprepost} title={targets.lsprepost} onClick={() => open("lsprepost")}>LS-PrePost</button>
      {job.format === "lsdyna" && <button disabled={!next} onClick={() => api.chain(job.deck, next!).then(enqueue, e => setError(String(e)))}>
        <ArrowRight/>{t("串联下一阶段", "Chain next stage")} · dynain
      </button>}
      <button className="icon ml-auto" disabled={!dir || loading} title={t("刷新", "Refresh")} onClick={() => refresh(n => n + 1)}><RefreshCw/></button>
    </div>
    {error && <p className="error">{error}</p>}
    {dir && <p className="mono muted break-all">{dir}</p>}
    {!files.length ? <p className="muted">{loading ? t("正在加载…", "Loading…") : t("尚无输出，求解时可手动刷新。", "No artifacts yet. Refresh during a run.")}</p> :
      <div className="artifacts">
        <div className="card scroll file-list">
          {files.map(f => <button key={f.path} aria-pressed={f.path === selected} title={f.path} onClick={() => select(f.path)}>
            <File/><span className="truncate">{f.name}</span>
            <small className="ml-auto muted">{f.size < 1048576 ? Math.ceil(f.size / 1024) + " KiB" : (f.size / 1048576).toFixed(1) + " MiB"}</small>
          </button>)}
        </div>
        {/\.vtu$/i.test(selected) && !api.preview
          ? <VtuCanvas3D key={selected + update} path={selected} lang={settings.lang}/>
          : <div className="preview-empty muted">{api.preview ? t("桌面端可预览真实 VTU 文件", "Open a real VTU in Desktop") : t("选择 .vtu 文件查看 1× 变形网格", "Select a .vtu to inspect 1× deformation")}</div>}
      </div>}
  </div>;
}
