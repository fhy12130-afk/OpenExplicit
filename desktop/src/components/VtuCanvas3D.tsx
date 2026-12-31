import { useEffect, useLayoutEffect, useMemo, useRef, useState } from "react";
import { invoke } from "@tauri-apps/api/core";
import { RotateCcw } from "lucide-react";
import { colorbar, position, type Vec } from "../preview";
import type { Lang } from "../types";
import "./vtu.css";

interface Face {
  no_tensor?: boolean;
  nodes: number[];
  element: number;
  alive: boolean;
  exposed: boolean;
  half_quad: boolean;
  values: Vec;
}
export interface Preview {
  mode_reference?: Vec[];
  points: Vec[];
  faces: Face[];
  ranges: [number, number][];
  cell_count: number;
  point_count: number;
  face_count: number;
  sampled_count: number;
}
const home = {yaw: -0.64, pitch: 0.5, zoom: 1};
const scalar = (value: number) => Number(value.toPrecision(5)).toString();
const stops = [[41, 82, 169], [24, 172, 195], [120, 207, 151], [251, 196, 78], [216, 72, 50]];
function color(value: number, [lo, hi]: number[]) {
  const x = hi > lo ? 4 * Math.min(1, Math.max(0, (value-lo) / (hi-lo))) : 0;
  const n = Math.min(3, Math.floor(x));
  return 'rgb(' + stops[n].map((v, i) => Math.round(v + (stops[n+1][i]-v)*(x-n))).join(",") + ')';
}

// Normalize the camera, never the displacements. The writer has applied u once.
function bounds(points: Vec[]) {
  const lo = [...points[0]], hi = [...points[0]];
  for (const p of points) for (let i=0; i<3; ++i) {
    lo[i] = Math.min(lo[i], p[i]);
    hi[i] = Math.max(hi[i], p[i]);
  }
  const center = lo.map((v,i) => (v+hi[i])/2);
  const diameter = Math.hypot(...lo.map((v,i) => hi[i]-v)) || 1;
  return {center, diameter};
}

export default function VtuCanvas3D({path, lang, highlightElements, focusElement}: {
  path: string; lang: Lang; highlightElements?: number[]; focusElement?: number;
}) {
  const t = (zh: string, en: string) => lang === "zh" ? zh : en;
  const [frame, setFrame] = useState<Preview>();
  const [error, setError] = useState("");
  const highlighted = useMemo(() => {
    const elements = new Set(highlightElements);
    if (focusElement !== undefined) elements.add(focusElement);
    return elements;
  }, [highlightElements, focusElement]);
  useEffect(() => {
    let active = true;
    setFrame(undefined); setError("");
    invoke<Preview>("read_vtu_preview", {path, priorityElements: [...highlighted]}).then(p => {
      if (!active) return;
      if (p.points.length) setFrame(p);
      else setError("No exterior faces · 无外表面");
    }, e => { if (active) setError(String(e)); });
    return () => { active = false; };
  }, [path, highlighted]);

  if (!frame) return <div className="preview-empty muted">{error || t("正在提取外表面…","Extracting surface…")}</div>;
  return <MeshCanvas frame={frame} lang={lang} highlighted={highlighted} focusElement={focusElement}/>;
}

const empty = new Set<number>();

export function MeshCanvas({frame, lang, highlighted = empty, focusElement, camera, gain = 1}: {
  frame: Preview; lang: Lang; highlighted?: Set<number>; focusElement?: number;
  camera?: {center: Vec; diameter: number}; gain?: number;
}) {
  const t = (zh: string, en: string) => lang === "zh" ? zh : en;
  const eigen = !!frame.mode_reference;
  const hasTensor = frame.faces.some(f => !f.no_tensor);
  const [field, setField] = useState(eigen || !hasTensor ? 2 : 0);
  const [limits, setLimits] = useState(["", ""]);
  const bar = useMemo(() => colorbar(frame.ranges[field], limits[0], limits[1]), [frame, field, limits]);
  const [lo, hi] = bar.display;
  const [live, setLive] = useState(true);
  const [view, setView] = useState(home);
  const [pick, setPick] = useState<Face>();
  const canvas = useRef<HTMLCanvasElement>(null);
  const repaint = useRef<() => void>(() => {});
  const drag = useRef<{x: number; y: number; moved: boolean} | null>(null);
  const layers = useRef<{face: Face; path: Path2D}[]>([]);
  const bbox = useMemo(() => camera ?? bounds(frame.mode_reference ?? frame.points), [camera, frame]);
  const inspecting = highlighted.size > 0;

  useEffect(() => setPick(undefined), [frame]);

  useEffect(() => {
    const node = canvas.current;
    if (!node) return;
    const resize = new ResizeObserver(() => repaint.current());
    resize.observe(node);
    return () => resize.disconnect();
  }, []);

  useLayoutEffect(() => {
    const node = canvas.current;
    const g = node?.getContext("2d");
    if (!node || !g) return;
    const paint = () => {
      const w = node.clientWidth, h = node.clientHeight;
      const ratio = window.devicePixelRatio || 1;
      const width = Math.round(w*ratio), height = Math.round(h*ratio);
      if (node.width !== width) node.width = width;
      if (node.height !== height) node.height = height;
      g.setTransform(ratio, 0, 0, ratio, 0, 0);
      g.clearRect(0, 0, w, h);
      const a = Math.sin(view.yaw), b = Math.cos(view.yaw);
      const c = Math.sin(view.pitch), d = Math.cos(view.pitch);
      const rotate = (x: number, y: number, z: number): Vec =>
        [b*x - a*y, -c*(a*x+b*y) - d*z, -d*(a*x+b*y) + c*z];
      const s = Math.min(w,h)*0.88*view.zoom/bbox.diameter;
      const [cx,cy,cz] = bbox.center;
      const ps = frame.points.map((point,i) => {
        const [x,y,z] = position(point, frame.mode_reference?.[i], gain);
        const [u,v,depth] = rotate(x-cx,y-cy,z-cz);
        return {x:w/2+u*s, y:h/2+v*s, depth};
      });
      // Paint priority geometry last so a buried or very thin bottleneck is
      // visible even behind the opaque exterior. Coordinates stay unchanged.
      const focusNodes = new Set<number>();
      const faces = frame.faces.filter(f => live ? f.alive : !f.exposed)
        .map(face => ({face, red: highlighted.has(face.element),
          z: face.nodes.reduce((k,i) => k+ps[i].depth,0)/face.nodes.length}))
        .sort((a,b) => Number(a.red) - Number(b.red) || a.z - b.z);
      layers.current = faces.map(({face, red}) => {
        if (face.element === focusElement) face.nodes.forEach(i => focusNodes.add(i));
        const poly = new Path2D();
        const first = ps[face.nodes[0]];
        if (face.nodes.length === 1) poly.arc(first.x, first.y, 3, 0, Math.PI*2);
        else {
          poly.moveTo(first.x, first.y);
          for (let j=1; j<face.nodes.length; j++) {
            const p = ps[face.nodes[j]];
            poly.lineTo(p.x, p.y);
          }
          if (face.nodes.length > 2 && !face.half_quad) poly.closePath();
        }
        const shade = red ? "#ef4444" : inspecting ? "#7494b3"
          : !face.alive ? "#89919e" : field !== 2 && face.no_tensor ? "#748399"
          : color(face.values[field], bar.display);
        g.fillStyle = shade;
        g.strokeStyle = red ? "#ef4444" : face.element === pick?.element ? "#fffbce" : face.nodes.length <= 2 ? shade : "#0d233d99";
        g.lineWidth = red ? 2.6 : face.element === pick?.element ? 2.8 : face.nodes.length <= 2 ? 2 : 0.75;
        if (face.nodes.length !== 2) g.fill(poly);
        g.stroke(poly);
        return {face, path:poly};
      });
      g.lineWidth = 1.6;
      g.font = "11px monospace";
      g.textAlign = "center";
      if (focusNodes.size) {
        let x = 0, y = 0;
        for (const i of focusNodes) { x += ps[i].x / focusNodes.size; y += ps[i].y / focusNodes.size; }
        g.strokeStyle = "#ef4444";
        g.beginPath(); g.arc(x, y, 12, 0, Math.PI * 2); g.stroke();
        const label = "EID " + focusElement;
        const width = g.measureText(label).width + 16;
        const cx = Math.max(width / 2, Math.min(w - width / 2, x));
        const cy = y > 42 ? y - 30 : y + 30;
        g.fillStyle = "#991b1b";
        g.fillRect(cx - width / 2, cy - 10, width, 20);
        g.fillStyle = "#fff";
        g.fillText(label, cx, cy + 4);
      }
      ["X","Y","Z"].forEach((label,i) => {
        const [x,y] = rotate(+(i===0),+(i===1),+(i===2));
        g.strokeStyle = g.fillStyle = ["#e46b59","#2caa83","#6298f4"][i];
        g.beginPath(); g.moveTo(46,h-45); g.lineTo(46+x*28,h-45+y*28); g.stroke();
        g.fillText(label,46+x*36,h-41+y*36);
      });
    };
    repaint.current = paint;
    paint();
  }, [frame, field, live, bbox, view, pick, highlighted, focusElement, inspecting, bar, gain]);

  return <section className="vtu-view card">
    <div className="row flex-wrap">
      {eigen ? <b className="badge paused">{t("归一化振型 · 视觉缩放","Normalized Eigenmode · Visual Scale")}</b>
        : <b className="badge ready">{t("1× 真实物理变形","True 1× Scale")}</b>}
      {inspecting ? <span className="row"><i className="cfl-swatch"/>{t("CFL 瓶颈单元", "CFL bottlenecks")} · {highlighted.size}</span> :
      <>{eigen ? <span className="mono">|Φ|</span> : <select value={field} onChange={e => {setField(+e.target.value); setLimits(["", ""]);}} aria-label={t("着色", "Color by")}>
        <option value={0} disabled={!hasTensor}>von Mises · Pa</option>
        <option value={1} disabled={!hasTensor}>{t("损伤 / 等效塑性应变","Damage / EPSP")}</option>
        <option value={2}>{t("位移幅值","Displacement")} · m</option>
      </select>}
      <label className="row"><input type="checkbox" checked={live} onChange={e => {setLive(e.target.checked); setPick(undefined);}}/>
        {t("仅存活单元", "Alive only")}</label></>}
      <button className="icon ml-auto" onClick={() => setView(home)} title={t("重置视角","Reset view")}><RotateCcw/></button>
    </div>
    <canvas ref={canvas} aria-label={inspecting ? t("初始网格与 CFL 瓶颈", "Initial mesh and CFL bottlenecks")
      : eigen ? t("归一化振型", "Normalized Mode") : t("原尺度变形网格","True-scale deformed mesh")}
      onPointerDown={e => {
        drag.current = {x:e.clientX, y:e.clientY, moved:false};
        e.currentTarget.setPointerCapture(e.pointerId);
      }} onPointerMove={e => {
        const p = drag.current;
        if (!p) return;
        const dx = e.clientX-p.x, dy = e.clientY-p.y;
        if (dx || dy) p.moved = true;
        p.x = e.clientX; p.y = e.clientY;
        setView(v => ({...v, yaw:v.yaw-dx*0.009, pitch:v.pitch+dy*0.009}));
      }} onLostPointerCapture={() => {drag.current = null;}}
      onPointerUp={e => {
        if (drag.current && !drag.current.moved) {
          const g = e.currentTarget.getContext("2d")!;
          g.save(); g.resetTransform(); g.lineWidth = 5;
          const {offsetX:x,offsetY:y} = e.nativeEvent;
          const hit = [...layers.current].reverse().find(l => g.isPointInPath(l.path,x,y) || g.isPointInStroke(l.path,x,y));
          g.restore(); setPick(hit?.face);
        }
        drag.current = null;
      }} onWheel={e => setView(v => ({...v, zoom:Math.max(.1, Math.min(30, v.zoom*Math.exp(-e.deltaY*0.0015)))}))}/>
    {inspecting ? <small className="muted">{t("初始构形 · 红色单元透过外表面显示", "Initial mesh · Red cells are visible through the exterior")}</small>
      : <div className="stack vtu-scale"><div className="vtu-legend mono"><span>{scalar(lo)}</span><i style={lo === hi ? {background: color(lo,[lo, hi])} : undefined}/><span>{scalar(hi)}</span></div>
        <div className="row flex-wrap small">
          <span className="muted">{t("色标范围","Color limits")}</span>
          {["Min", "Max"].map((name, i) => <input key={name} type="text" inputMode="decimal" aria-label={name}
            placeholder={name + " · " + t("自动", "Auto")} className="mono" value={limits[i]}
            onChange={e => setLimits(limits.map((v, j) => j === i ? e.target.value : v))}/>)}
          <button className="ghost" onClick={() => setLimits(["",""])}>{t("自动","Auto")}</button>
        </div>
        {bar.invalid && <small className="warning">{t("范围无效，使用完整数据范围", "Invalid limits, using full data range")}</small>}
        {bar.label && <small className="mono warning">{bar.label}</small>}
        {field !== 2 && frame.faces.some(f => f.no_tensor) && <small className="muted">{t("灰蓝色单元无应力数据", "Slate cells have no stress tensor")}</small>}
      </div>}
    <small className="muted">{frame.point_count.toLocaleString()} {t("节点","points")} · {frame.cell_count.toLocaleString()} {t("单元","cells")}
      {frame.face_count > frame.sampled_count && " · " + t("采样面","Sampled faces") + " " + frame.sampled_count + "/" + frame.face_count}</small>
    <small className="mono">{pick ? 'EID ' + pick.element + (inspecting ? '' : ' · ' + (field !== 2 && pick.no_tensor ? "—" : scalar(pick.values[field]))) + (pick.alive ? "" : t(" · 已侵蚀"," · Eroded"))
      : t("拖动旋转 · 滚轮缩放 · 点击查看单元","Drag to orbit · Scroll to zoom · Click to inspect")}</small>
  </section>;
}
