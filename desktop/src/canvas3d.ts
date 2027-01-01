import {
  canvasLayers, clipPrimitive, isClipped, legend, shade, stops, visible,
  type BBox, type Clip, type Geometry, type Plane, type Projection, type Style,
} from "./webgl3d.ts";

export interface Scene {
  surface: Geometry; cap: Geometry; slice: Plane; bbox: BBox; clip: Clip;
  style: Style; live: boolean; wire: boolean; selected: number;
  eigen: boolean; focusElement?: number;
}

export function drawCanvas(g: CanvasRenderingContext2D, s: Scene, p: Projection) {
  const layers = canvasLayers([s.surface, s.cap], p, s.slice, s.live, s.style.highlighted);
  g.clearRect(0,0,p.w,p.h);
  for (const {points, id, face, priority} of layers) {
    const [a] = points;
    const n = face.nodes.length;
    const selected = id === s.selected && !priority;
    g.fillStyle = 'rgb(' + shade(face, s.style).join(",") + ')';
    g.beginPath();
    if (n === 1) g.arc(a[0],a[1],3.5,0,2*Math.PI);
    else {
      g.moveTo(a[0],a[1]);
      for (const [x,y] of points.slice(1)) g.lineTo(x,y);
      if (n > 2 && !face.half_quad) g.closePath();
    }
    if (n !== 2) g.fill();
    if (selected || n <= 2 || s.wire) {
      g.strokeStyle = selected ? "#fffbce" : n <= 2 ? g.fillStyle : priority ? "#991b1b" : "#0d233d99";
      g.lineWidth = selected ? 2.6 : n <= 2 ? 2 : .75;
      // Clip the two original sides separately, so splitting a quad never
      // creates a visible diagonal even when the section crosses that edge.
      if (face.half_quad && s.clip.enabled) {
        g.beginPath();
        for (let i=0; i<2; i++) {
          const side = clipPrimitive(face.nodes.slice(i,i+2).map(k => s.surface.points[k]), s.slice);
          if (side.length === 2) {
            const [start,end] = side.map(p.project);
            g.moveTo(start[0],start[1]); g.lineTo(end[0],end[1]);
          }
        }
      }
      g.stroke();
    }
  }
  return layers;
}

export function drawAnnotations(g: CanvasRenderingContext2D, s: Scene, p: Projection) {
  g.save();
  g.lineWidth = 1.6;
  g.font = "bold 11px monospace";
  g.textAlign = "center";
  if (s.focusElement !== undefined) {
    const nodes = new Set<number>();
    for (const face of s.surface.faces) {
      if (face.element === s.focusElement && visible(face,s.live)) {
        for (const i of face.nodes) if (!isClipped(s.surface.points[i],s.bbox,s.clip)) nodes.add(i);
      }
    }
    if (nodes.size) {
      let x = 0, y = 0;
      for (const i of nodes) {
        const [u,v] = p.project(s.surface.points[i]);
        x += u/nodes.size; y += v/nodes.size;
      }
      g.strokeStyle = "#ef4444";
      g.beginPath(); g.arc(x,y,12,0,Math.PI*2); g.stroke();
      const label = "EID " + s.focusElement;
      const width = g.measureText(label).width + 16;
      const cx = Math.max(width/2, Math.min(p.w-width/2,x)), cy = y > 42 ? y-30 : y+30;
      g.fillStyle = "#991b1b"; g.fillRect(cx-width/2,cy-10,width,20);
      g.fillStyle = "#fff"; g.fillText(label,cx,cy+4);
    }
  }
  ["X","Y","Z"].forEach((label,i) => {
    const x = p.right[i], y = -p.up[i];
    g.strokeStyle = g.fillStyle = ["#d55a4d","#209675","#4388ec"][i];
    g.beginPath(); g.moveTo(45,p.h-45); g.lineTo(45+x*28,p.h-45+y*28); g.stroke();
    g.fillText(label,45+x*36,p.h-41+y*36);
  });
  g.restore();
}

// Allocate the legend its own strip so that it never obscures a picked cell.
// Draw at the destination pixel density, including on transparent PNGs.
export function legendHeight({style}: Scene) {
  return style.highlighted.size ? 32 : style.bar.label ? 104 : 66;
}

export function drawLegend(g: CanvasRenderingContext2D, s: Scene, width: number, ink: string) {
  const {bar, field, highlighted} = s.style;
  const info = legend(bar,field,s.eigen,!!highlighted.size);
  const w = width-24;
  g.save();
  g.translate(12,0);
  g.font = "600 12px sans-serif";
  g.fillStyle = ink;
  g.fillText(info.title,0,18,w*.57);
  g.textAlign = "right";
  g.fillText(info.scale,w,18,w*.4);
  if (!highlighted.size) {
    const gradient = g.createLinearGradient(0,0,w,0);
    const flat = bar.display[0] === bar.display[1];
    stops.forEach((rgb,i) => gradient.addColorStop(i/4,'rgb('+(flat ? stops[0] : rgb).join(",")+')'));
    g.fillStyle = gradient;
    g.fillRect(0,27,w,8);
    g.fillStyle = ink;
    g.font = "11px monospace";
    info.ticks.forEach((label,i) => {
      if (width < 450 && i%2) return;
      const x = w*i/4;
      g.fillRect(x,35,1,4);
      g.textAlign = i === 0 ? "left" : i === 4 ? "right" : "center";
      g.fillText(label,x,53,w/(width < 450 ? 3 : 6));
    });
    if (info.disclosure) {
      g.textAlign = "left";
      g.font = "600 12px monospace";
      if (g.measureText(info.disclosure).width <= w) g.fillText(info.disclosure,0,79);
      else info.disclosure.split(" · ").forEach((line,i) => g.fillText(line,0,73+i*18,w));
    }
  }
  g.restore();
}
