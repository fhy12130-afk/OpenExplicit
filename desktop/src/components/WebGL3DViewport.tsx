import { useLayoutEffect, useMemo, useRef, useState, type RefObject } from "react";
import { invoke, isTauri } from "@tauri-apps/api/core";
import { createRenderer, type RenderState } from "../webglRenderer";
import { drawAnnotations, drawCanvas, drawLegend, legendHeight, type Scene } from "../canvas3d";
import { packGeometry, pickCPU, projection, type Camera, type Layer, type Projection, type View } from "../webgl3d";

type Exporter = (factor: 2 | 4) => Promise<void>;
type Renderer = ReturnType<typeof createRenderer>;
interface Props {
  scene: Scene; camera: Camera; view: View; gpu: boolean; label: string;
  exportRef: RefObject<Exporter | null>;
  fallback: () => void; onPick: (id: number) => void; move: (patch: Partial<View>) => void;
}

function resize(canvas: HTMLCanvasElement, w: number, h: number, scale: number) {
  const width = Math.round(w*scale), height = Math.round(h*scale);
  if (canvas.width !== width) canvas.width = width;
  if (canvas.height !== height) canvas.height = height;
}

// Re-render into fresh buffers at the requested resolution. Copy before
// returning to the event loop, while the transparent GL buffer is valid.
async function exportPng(s: Scene, p: Projection, state: RenderState | undefined, factor: 2 | 4) {
  const out = document.createElement("canvas");
  resize(out, p.w, p.h + legendHeight(s), factor);
  const g = out.getContext("2d");
  if (!g) throw new Error("PNG canvas unavailable");
  g.scale(factor,factor);
  if (state) {
    const offscreen = document.createElement("canvas");
    resize(offscreen,p.w,p.h,factor);
    const renderer = createRenderer(offscreen);
    try {
      renderer.draw(state);
      g.drawImage(offscreen,0,0,p.w,p.h);
    } finally {
      renderer.dispose();
      offscreen.getContext("webgl2")?.getExtension("WEBGL_lose_context")?.loseContext();
    }
  } else {
    g.save();
    g.beginPath(); g.rect(0,0,p.w,p.h); g.clip();
    drawCanvas(g,s,p);
    g.restore();
  }
  drawAnnotations(g,s,p);
  g.translate(0,p.h);
  drawLegend(g,s,p.w,"#152333");
  const blob = await new Promise<Blob>((resolve,reject) =>
    out.toBlob(b => b ? resolve(b) : reject(new Error("PNG encoding failed")), "image/png"));
  if (isTauri()) {
    await invoke("save_png_export", new Uint8Array(await blob.arrayBuffer()));
  } else {
    const link = document.createElement("a");
    link.href = URL.createObjectURL(blob);
    link.download = "OpenExplicit-" + factor + "x.png";
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 1000);
  }
}

export default function WebGL3DViewport({scene, camera, view, gpu, fallback, exportRef, label, onPick, move}: Props) {
  const canvas = useRef<HTMLCanvasElement>(null);
  const hud = useRef<HTMLCanvasElement>(null);
  const renderer = useRef<Renderer | null>(null);
  const layers = useRef<Layer[]>([]);
  const drag = useRef<{x: number; y: number; moved: boolean; pan: boolean; id: number} | null>(null);
  const [size, setSize] = useState({w: 0, h: 0, ratio: 1, ink: ""});
  const {w,h,ratio,ink} = size;
  const {surface, cap, bbox, style, slice, wire, live, selected} = scene;
  const footer = legendHeight(scene);

  useLayoutEffect(() => {
    const node = canvas.current!;
    const measure = () => setSize({
      w: node.clientWidth, h: node.clientHeight, ratio: window.devicePixelRatio || 1,
      ink: getComputedStyle(node).color,
    });
    measure();
    const resizeObserver = typeof ResizeObserver !== "undefined" ? new ResizeObserver(measure) : null;
    resizeObserver?.observe(node);
    const theme = typeof MutationObserver !== "undefined" ? new MutationObserver(measure) : null;
    theme?.observe(document.documentElement,{attributes: true, attributeFilter: ["class"]});
    window.addEventListener("resize",measure);
    node.addEventListener("webglcontextlost",fallback);
    if (gpu) {
      try { renderer.current = createRenderer(node); }
      catch { fallback(); }
    }
    return () => {
      resizeObserver?.disconnect(); theme?.disconnect();
      window.removeEventListener("resize",measure);
      node.removeEventListener("webglcontextlost",fallback);
      renderer.current?.dispose(); renderer.current = null;
    };
  }, [gpu,fallback]);

  const ready = w > 0 && h > 0;
  const p = useMemo(() => projection(camera, view, w,h,bbox), [camera,view,w,h,bbox]);
  const packed = useMemo(() => gpu && ready ? packGeometry(surface,style,0,bbox.center) : undefined,
    [gpu,ready,surface,style,bbox]);
  const section = useMemo(() => gpu && ready ? packGeometry(cap,style,surface.faces.length,bbox.center) : undefined,
    [gpu,ready,cap,style,surface,bbox]);
  const state = packed && section ? {surface: packed, cap: section, projection: p, slice, wire, live, selected} : undefined;

  useLayoutEffect(() => {
    if (!ready) return;
    const node = canvas.current!, overlay = hud.current!;
    resize(node,w,h,ratio);
    if (state) {
      try { renderer.current?.draw(state); }
      catch { fallback(); return; }
    } else {
      const g = node.getContext("2d");
      if (!g) return;
      g.setTransform(ratio,0,0,ratio,0,0);
      layers.current = drawCanvas(g,scene,p);
    }
    resize(overlay,w,h+footer,ratio);
    const g = overlay.getContext("2d");
    if (g) {
      g.setTransform(ratio,0,0,ratio,0,0);
      g.clearRect(0,0,w,h+footer);
      drawAnnotations(g,scene,p);
      g.translate(0,h);
      drawLegend(g,scene,w,ink);
    }
    exportRef.current = factor => exportPng(scene,p,state,factor);
    return () => { exportRef.current = null; };
  });

  useLayoutEffect(() => {
    const node = canvas.current!;
    const wheel = (e: WheelEvent) => {
      e.preventDefault();
      move({zoom: Math.max(.1,Math.min(50,view.zoom*Math.exp(-e.deltaY*.0015)))});
    };
    node.addEventListener("wheel",wheel,{passive:false});
    return () => node.removeEventListener("wheel",wheel);
  },[view.zoom,move]);

  return <div className="mesh-stage" style={{paddingBottom: footer}}>
    <canvas className="mesh-surface" ref={canvas} aria-label={label} onContextMenu={e => e.preventDefault()}
      onPointerDown={e => {
        if (e.button !== 0 && e.button !== 2) return;
        drag.current = {x:e.clientX,y:e.clientY,moved:false,pan:e.button === 2 || e.shiftKey,id:e.pointerId};
        e.currentTarget.setPointerCapture(e.pointerId);
      }}
      onPointerMove={e => {
        const d = drag.current;
        if (!d || d.id !== e.pointerId) return;
        const dx = e.clientX-d.x, dy = e.clientY-d.y;
        if (!d.moved && Math.hypot(dx,dy) < 2) return;
        d.moved = true; d.x = e.clientX; d.y = e.clientY;
        move(d.pan ? {panX:view.panX+dx,panY:view.panY+dy}
          : {yaw:view.yaw-dx*.009,pitch:view.pitch+dy*.009});
      }}
      onLostPointerCapture={() => {drag.current = null;}}
      onPointerUp={e => {
        const d = drag.current;
        drag.current = null;
        if (!d || d.pan || d.moved || d.id !== e.pointerId) return;
        const rect = e.currentTarget.getBoundingClientRect();
        const x = e.clientX - rect.left, y = e.clientY - rect.top;
        if (state && renderer.current) {
          try { onPick(renderer.current.pick(state,x,y)); return; }
          catch { fallback(); }
        }
        onPick(pickCPU(layers.current,x,y));
      }}/>
    <canvas className="mesh-hud" ref={hud} aria-hidden="true"/>
  </div>;
}
