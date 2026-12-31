import { useEffect, useMemo, useRef, useState } from "react";
import { invoke } from "@tauri-apps/api/core";
import { RotateCcw } from "lucide-react";
import type { Lang } from "../types";
import "./vtu.css";

type Vec = [number, number, number];
interface Face {
  nodes: number[];
  element: number;
  alive: boolean;
  exposed: boolean;
  half_quad: boolean;
  values: Vec;
}
interface Preview {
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
  const [field, setField] = useState(0);
  const [live, setLive] = useState(true);
  const [view, setView] = useState(home);
  const [pick, setPick] = useState<Face>();
  const canvas = useRef<HTMLCanvasElement>(null);
  const drag = useRef<{x: number; y: number; moved: boolean} | null>(null);
  const layers = useRef<{face: Face; path: Path2D}[]>([]);
  const bbox = useMemo(() => frame && frame.points.length ? bounds(frame.points) : null, [frame]);
  const highlighted = useMemo(() => {
    const elements = new Set(highlightElements);
    if (focusElement !== undefined) elements.add(focusElement);
    return elements;
  }, [highlightElements, focusElement]);
  const inspecting = highlighted.size > 0;

  useEffect(() => {
    let active = true;
    setFrame(undefined); setPick(undefined); setError(""); setView(home);
    invoke<Preview>("read_vtu_preview", {path, priorityElements: [...highlighted]}).then(p => {
      if (!active) return;
      if (p.points.length) setFrame(p);
      else setError("No exterior faces · 无外表面");
    }, e => { if (active) setError(String(e)); });
    return () => { active = false; };
  }, [path, highlighted]);

  useEffect(() => {
    const node = canvas.current;
    const g = node?.getContext("2d");
    if (!node || !g || !bbox || !frame) return;
    const paint = () => {
      const w = node.clientWidth, h = node.clientHeight;
      const ratio = window.devicePixelRatio || 1;
      node.width = Math.round(w*ratio);
      node.height = Math.round(h*ratio);
      g.setTransform(ratio, 0, 0, ratio, 0, 0);
      const a = Math.sin(view.yaw), b = Math.cos(view.yaw);
      const c = Math.sin(view.pitch), d = Math.cos(view.pitch);
      const rotate = (x: number, y: number, z: number): Vec =>
        [b*x - a*y, -c*(a*x+b*y) - d*z, -d*(a*x+b*y) + c*z];
      const s = Math.min(w,h)*0.88*view.zoom/bbox.diameter;
      const [cx,cy,cz] = bbox.center;
      const ps = frame.points.map(([x,y,z]) => {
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
          : face.alive ? color(face.values[field],frame.ranges[field]) : "#89919e";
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
    const resize = new ResizeObserver(paint);
    resize.observe(node);
    const req = requestAnimationFrame(paint);
    return () => { resize.disconnect(); cancelAnimationFrame(req); };
  }, [frame, field, live, bbox, view, pick, highlighted, focusElement, inspecting]);

  if (!frame) return <div className="preview-empty muted">{error || t("正在提取外表面…","Extracting surface…")}</div>;
  const [lo, hi] = frame.ranges[field];
  return <section className="vtu-view card">
    <div className="row flex-wrap">
      <b>1×</b>
      {inspecting ? <span className="row"><i className="cfl-swatch"/>{t("CFL 瓶颈单元", "CFL bottlenecks")} · {highlighted.size}</span> :
      <><select value={field} onChange={e => setField(+e.target.value)} aria-label={t("着色", "Color by")}>
        <option value={0}>von Mises · Pa</option>
        <option value={1}>{t("损伤 / 等效塑性应变","Damage / EPSP")}</option>
        <option value={2}>{t("位移幅值","Displacement")} · m</option>
      </select>
      <label className="row"><input type="checkbox" checked={live} onChange={e => {setLive(e.target.checked); setPick(undefined);}}/>
        {t("仅存活单元", "Alive only")}</label></>}
      <button className="icon ml-auto" onClick={() => setView(home)} title={t("重置视角","Reset view")}><RotateCcw/></button>
    </div>
    <canvas ref={canvas} aria-label={inspecting ? t("初始网格与 CFL 瓶颈", "Initial mesh and CFL bottlenecks")
      : t("原尺度变形网格","True-scale deformed mesh")}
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
      : <div className="vtu-legend mono"><span>{scalar(lo)}</span><i style={lo === hi ? {background: color(lo,[lo, hi])} : undefined}/><span>{scalar(hi)}</span></div>}
    <small className="muted">{frame.point_count.toLocaleString()} {t("节点","points")} · {frame.cell_count.toLocaleString()} {t("单元","cells")}
      {frame.face_count > frame.sampled_count && " · " + t("采样面","Sampled faces") + " " + frame.sampled_count + "/" + frame.face_count}</small>
    <small className="mono">{pick ? 'EID ' + pick.element + (inspecting ? '' : ' · ' + scalar(pick.values[field])) + (pick.alive ? "" : t(" · 已侵蚀"," · Eroded"))
      : t("拖动旋转 · 滚轮缩放 · 点击查看单元","Drag to orbit · Scroll to zoom · Click to inspect")}</small>
  </section>;
}
