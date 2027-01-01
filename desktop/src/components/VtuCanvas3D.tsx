import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { invoke } from "@tauri-apps/api/core";
import { Download, Home } from "lucide-react";
import { colorbar } from "../preview";
import {
  bounds, home, legend, MAX_FACES, noClip, plane, presets, scalar, section, worldPoints,
  type Camera, type Clip, type Preview, type View,
} from "../webgl3d";
import type { Lang } from "../types";
import WebGL3DViewport from "./WebGL3DViewport";
import "./vtu.css";

export type { Preview } from "../webgl3d";
export interface PreviewOptions {maxFaces?: number; includeVolumes: boolean}
export const defaults: PreviewOptions = {maxFaces: MAX_FACES, includeVolumes: false};

export default function VtuCanvas3D({path, lang, highlightElements, focusElement}: {
  path: string; lang: Lang; highlightElements?: number[]; focusElement?: number;
}) {
  const t = (zh: string, en: string) => lang === "zh" ? zh : en;
  const [frame, setFrame] = useState<Preview>();
  const [options, configure] = useState(defaults);
  const [error, setError] = useState("");
  const highlighted = useMemo(() => {
    const elements = new Set(highlightElements);
    if (focusElement !== undefined) elements.add(focusElement);
    return elements;
  }, [highlightElements, focusElement]);
  useEffect(() => {
    let active = true;
    setError("");
    invoke<Preview>("read_vtu_preview", {path, priorityElements: [...highlighted], ...options}).then(p => {
      if (!active) return;
      if (p.points.length) setFrame(p);
      else setError("No exterior faces · 无外表面");
    }, e => { if (active) setError(String(e)); });
    return () => { active = false; };
  }, [path, highlighted, options]);

  if (error || !frame) return <div className="preview-empty muted">{error || t("正在提取外表面…","Extracting surface…")}</div>;
  return <MeshCanvas frame={frame} lang={lang} highlighted={highlighted} focusElement={focusElement} configure={configure}/>;
}

const empty = new Set<number>();

export function MeshCanvas({frame, lang, highlighted = empty, focusElement, camera, gain = 1, configure}: {
  frame: Preview; lang: Lang; highlighted?: Set<number>; focusElement?: number;
  camera?: Camera; gain?: number; configure?: (options: PreviewOptions) => void;
}) {
  const t = (zh: string, en: string) => lang === "zh" ? zh : en;
  const eigen = !!frame.mode_reference, inspecting = highlighted.size > 0;
  const hasTensor = useMemo(() => frame.faces.some(f => !f.no_tensor), [frame]);
  const [field, setField] = useState(eigen || !hasTensor ? 2 : 0);
  const [limits, setLimits] = useState(["", ""]);
  const bar = useMemo(() => colorbar(frame.ranges[field], limits[0], limits[1]), [frame, field, limits]);
  const style = useMemo(() => ({bar, field, highlighted}), [bar,field,highlighted]);
  const [live, setLive] = useState(true);
  const [wire, setWire] = useState(true);
  const [view, setView] = useState(home);
  const [clip, setClip] = useState(noClip);
  const [gpu, setGPU] = useState(true);
  const [unsupported, setUnsupported] = useState(false);
  const [selected, select] = useState(0);
  const [exporting, setExporting] = useState(false);
  const [error, fail] = useState("");
  const exportRef = useRef<((factor: 2 | 4) => Promise<void>) | null>(null);
  const move = useCallback((patch: Partial<View>) => setView(v => ({...v,...patch})), []);
  const fallback = useCallback(() => {setUnsupported(true); setGPU(false);}, []);
  const points = useMemo(() => worldPoints(frame, gain), [frame,gain]);
  const bbox = useMemo(() => bounds(points), [points]);
  const surface = useMemo(() => ({points, faces:frame.faces}), [points,frame]);
  const slice = useMemo(() => plane(bbox,clip), [bbox,clip]);
  const cap = useMemo(() => section(points,frame.volumes,slice), [points,frame,slice]);
  const scene = {surface, cap, bbox, style, clip, slice, live, wire, selected, eigen, focusElement};
  const pick = selected <= frame.faces.length ? frame.faces[selected-1] : cap.faces[selected-frame.faces.length-1];
  const info = legend(bar,field,eigen,inspecting);
  const loading = clip.enabled && !frame.volumes && !frame.volumes_truncated && !!configure;

  useEffect(() => select(0), [frame,live,clip]);
  useEffect(() => {
    configure?.(gpu && !clip.enabled ? defaults : {maxFaces: gpu ? MAX_FACES : undefined, includeVolumes:clip.enabled});
  }, [configure,gpu,clip.enabled]);

  function changeClip(patch: Partial<Clip>) { setClip(c => ({...c,...patch})); }
  async function save(factor: 2 | 4) {
    if (!exportRef.current) return;
    fail(""); setExporting(true);
    try { await exportRef.current(factor); }
    catch (e) { fail(String(e)); }
    finally { setExporting(false); }
  }
  return <section className="vtu-view card">
    <div className="mesh-tools stack">
      <div className="row flex-wrap">
        {eigen ? <b className="badge paused">{t("归一化振型 · 视觉缩放","Normalized Eigenmode · Visual Scale")}</b>
          : <b className="badge ready">{t("1× 真实物理变形","True 1× Scale")}</b>}
        {inspecting ? <span className="row"><i className="cfl-swatch"/>{t("CFL 瓶颈单元", "CFL bottlenecks")} · {highlighted.size}</span> :
          <>{!eigen && <select value={field} onChange={e => {setField(+e.target.value); setLimits(["", ""]);}} aria-label={t("着色", "Color by")}>
            <option value={0} disabled={!hasTensor}>von Mises · Pa</option>
            <option value={1} disabled={!hasTensor}>{t("损伤 / 等效塑性应变","Damage / EPSP")}</option>
            <option value={2}>{t("位移幅值","Displacement")} · m</option>
          </select>}
          <label className="row"><input type="checkbox" checked={live} onChange={e => setLive(e.target.checked)}/>
            {t("仅存活", "Alive only")}</label></>}
        <label className="row"><input type="checkbox" checked={wire} onChange={e => setWire(e.target.checked)}/>
          {t("线框","Edges")}</label>
        <div className="segments ml-auto">
          <button aria-pressed={gpu} disabled={unsupported} onClick={() => setGPU(true)}>WebGL2</button>
          <button aria-pressed={!gpu} onClick={() => setGPU(false)}>2D</button>
        </div>
      </div>
      <div className="row flex-wrap">
        <button onClick={() => setView(home)} title={t("重置视角","Reset view")}><Home/>Home</button>
        {(Object.keys(presets) as (keyof typeof presets)[]).map(name =>
          <button key={name} onClick={() => setView(presets[name])}>{name}</button>)}
        <div className="row ml-auto">
          <span className="row"><Download/>{t("导出 PNG", "Export PNG")}</span>
          {([2,4] as const).map(factor => <button key={factor} disabled={exporting || loading}
            aria-label={t("导出 PNG ", "Export PNG ")+factor+"×"} onClick={() => save(factor)}>{factor}×</button>)}
        </div>
      </div>
      <div className="row mesh-clip">
        <label className="row"><input type="checkbox" checked={clip.enabled} onChange={e => changeClip({enabled:e.target.checked})}/>
          {t("剖切","Slice")}</label>
        {(["x","y","z"] as const).map(axis => <button key={axis} aria-pressed={clip.axis === axis && clip.enabled}
          onClick={() => changeClip({axis, enabled:true})}>{axis.toUpperCase()}</button>)}
        <input type="range" min={0} max={1} step={.001} aria-label={t("剖切位置","Clip position")}
          value={clip.ratio} onChange={e => changeClip({ratio:+e.target.value, enabled:true})}/>
        <output className="mono" title={clip.axis + " = " + slice.cut + " m"}>{scalar(clip.ratio*100)}%</output>
        <label className="row"><input type="checkbox" checked={clip.invert} onChange={e => changeClip({invert:e.target.checked, enabled:true})}/>
          {t("反向","Invert")}</label>
      </div>
      {loading && <small className="muted">{t("正在读取体单元…","Loading solid connectivity…")}</small>}
      {clip.enabled && frame.volumes_truncated && <small className="warning">
        {t("实体超过 25 万，仅剖切表面，截面未填充。","Over 250,000 solids. Surface clipping only, no filled section.")}</small>}
      {error && <small className="error" role="alert">{error}</small>}
    </div>
    <WebGL3DViewport key={gpu ? "gl" : "2d"} scene={scene} camera={camera ?? bbox} view={view} move={move}
      gpu={gpu} fallback={fallback} exportRef={exportRef} onPick={select}
      label={inspecting ? t("初始网格与 CFL 瓶颈", "Initial mesh and CFL bottlenecks")
        : eigen ? t("归一化振型", "Normalized Mode") : t("原尺度变形网格","True-scale deformed mesh")}/>
    {inspecting ? <small className="muted">{t("初始构形 · 红色单元透过外表面显示", "Initial mesh · Red cells are visible through the exterior")}</small>
      : <div className="stack vtu-scale">
        <div className="row flex-wrap small">
          <span className="muted">{t("色标范围","Color limits")}</span>
          {["Min", "Max"].map((name, i) => <input key={name} type="text" inputMode="decimal" aria-label={name}
            placeholder={name + " · " + t("自动", "Auto")} className="mono" value={limits[i]}
            onChange={e => setLimits(limits.map((v, j) => j === i ? e.target.value : v))}/>)}
          <button className="ghost" onClick={() => setLimits(["",""])}>{t("自动","Auto")}</button>
        </div>
        <span className="sr-only">{info.title} · {info.ticks.join(" ")} · {bar.label}</span>
        {bar.invalid && <small className="warning">{t("范围无效，使用完整数据范围", "Invalid limits, using full data range")}</small>}
        {field !== 2 && frame.faces.some(f => f.no_tensor) && <small className="muted">{t("灰蓝色单元无应力数据", "Slate cells have no stress tensor")}</small>}
      </div>}
    <small className="muted">{frame.point_count.toLocaleString()} {t("节点","points")} · {frame.cell_count.toLocaleString()} {t("单元","cells")}
      {frame.face_count > frame.sampled_count && " · " + t("采样面","Sampled faces") + " " + frame.sampled_count + "/" + frame.face_count}
      {clip.enabled && " · " + clip.axis+" = "+scalar(slice.cut)+" m"}</small>
    <small className="mono">{pick ? "EID " + pick.element + (inspecting ? "" : " · " + info.title + " = " +
      (field !== 2 && pick.no_tensor ? "—" : pick.values[field])) + (pick.alive ? "" : t(" · 已侵蚀"," · Eroded"))
      : t("拖动旋转 · 右键或 Shift 拖动平移 · 滚轮缩放 · 点击拾取","Drag to orbit · Right or Shift drag to pan · Wheel to zoom · Click to pick")}</small>
  </section>;
}
