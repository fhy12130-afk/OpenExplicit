// Geometry and camera operations shared by the WebGL2 and Canvas renderers.
// No WebView, WebGL context or browser globals are required here.
import { colorbar, position, type Vec } from "./preview.ts";

export interface Cell {
  nodes: number[];
  element: number;
  alive: boolean;
  no_tensor?: boolean;
  values: Vec;
}
export interface Face extends Cell {
  exposed?: boolean;
  half_quad?: boolean;
}
export interface Geometry { points: Vec[]; faces: Face[] }
export interface Preview extends Geometry {
  mode_reference?: Vec[];
  volumes?: Cell[];
  volumes_truncated?: boolean;
  ranges: [number, number][];
  cell_count: number;
  point_count: number;
  face_count: number;
  sampled_count: number;
}
export type Clip = {enabled: boolean; axis: "x" | "y" | "z"; ratio: number; invert: boolean};
export const noClip: Clip = {enabled: false, axis: "x", ratio: .5, invert: false};
export const MAX_FACES = 150_000;
export type Camera = {center: Vec; diameter: number};
export type BBox = Camera & {min: Vec; max: Vec};
export const home = {yaw: -Math.PI / 4, pitch: Math.atan(1 / Math.SQRT2), zoom: 1, panX: 0, panY: 0};
export const presets = {
  ISO: home, XY: {...home, yaw: 0, pitch: Math.PI / 2},
  XZ: {...home, yaw: 0, pitch: 0}, YZ: {...home, yaw: -Math.PI / 2, pitch: 0},
};
export type View = typeof home;
export type Bar = ReturnType<typeof colorbar>;
export const scalar = (value: number) => Number(value.toPrecision(5)).toString();
export const stops: Vec[] = [[41,82,169], [24,172,195], [120,207,151], [251,196,78], [216,72,50]];

export function worldPoints(frame: Preview, gain: number): Vec[] {
  const ref = frame.mode_reference;
  return ref ? frame.points.map((p, i) => position(p, ref[i], gain))
    : frame.points.map(p => position(p, undefined, 1));
}

export function bounds(points: Vec[]): BBox {
  const min: Vec = [Infinity, Infinity, Infinity], max: Vec = [-Infinity, -Infinity, -Infinity];
  for (const p of points) for (let i = 0; i < 3; i++) {
    min[i] = Math.min(min[i], p[i]);
    max[i] = Math.max(max[i], p[i]);
  }
  const center = min.map((v, i) => (v + max[i]) / 2) as Vec;
  const diameter = Math.hypot(...max.map((v, i) => v - min[i])) || 1;
  return {min, max, center, diameter};
}

export function plane(bbox: BBox, clip: Clip) {
  const axis = {x: 0, y: 1, z: 2}[clip.axis];
  const ratio = Math.max(0, Math.min(1, clip.ratio));
  const cut = ratio === 1 ? bbox.max[axis] : bbox.min[axis] + (bbox.max[axis] - bbox.min[axis]) * ratio;
  const sign = !clip.enabled ? 0 : clip.invert ? -1 : 1;
  return {axis, cut, sign};
}

export type Plane = ReturnType<typeof plane>;
const distance = (p: Vec, {axis, cut, sign}: Plane) => sign * (p[axis] - cut);
export function isClipped(point: Vec, bbox: BBox, clip: Clip) {
  return clip.enabled && distance(point, plane(bbox, clip)) > 0;
}

function intersection(a: Vec, b: Vec, {axis, cut}: Plane): Vec {
  const t = (cut - a[axis]) / (b[axis] - a[axis]);
  const p: Vec = [a[0] + t * (b[0]-a[0]), a[1] + t * (b[1]-a[1]), a[2] + t * (b[2]-a[2])];
  p[axis] = cut; // the boundary belongs to both half spaces
  return p;
}

// Clip each crossing edge, including beams. A centroid test would drop
// partially visible elements or make their discarded portion pickable.
export function clipPrimitive(points: Vec[], slice: Plane): Vec[] {
  if (!slice.sign) return points;
  const out: Vec[] = [];
  let prev = points.length > 2 ? points[points.length-1] : points[0];
  for (const p of points) {
    const a = distance(prev, slice), b = distance(p, slice);
    if (a * b < 0) out.push(intersection(prev, p, slice));
    if (b <= 0) out.push(p);
    prev = p;
  }
  return out;
}

const volumeEdges: Record<number, number[][]> = {
  4: [[0,1],[1,2],[2,0],[0,3],[1,3],[2,3]],
  6: [[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[0,3],[1,4],[2,5]],
  8: [[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,4],[1,5],[2,6],[3,7]],
};

// Intersect the actual VTK solid edges. On a shared facet coincident with
// the plane take the cell on the retained side, never average across cells.
export function section(points: Vec[], cells: Cell[] | undefined, slice: Plane): Geometry {
  const cap: Geometry = {points: [], faces: []};
  if (!slice.sign || !cells) return cap;
  const u = (slice.axis+1)%3, v = (slice.axis+2)%3;
  for (const cell of cells) {
    let kept = false, other = false;
    for (const i of cell.nodes) {
      if (distance(points[i], slice) < 0) kept = true;
      else other = true;
    }
    if (!kept || !other) continue;
    const ring: Vec[] = [];
    for (const [i,j] of volumeEdges[cell.nodes.length]) {
      const a = points[cell.nodes[i]], b = points[cell.nodes[j]];
      const d = distance(a, slice), e = distance(b, slice);
      if (!d && !ring.includes(a)) ring.push(a);
      if (!e && !ring.includes(b)) ring.push(b);
      if (d * e < 0) ring.push(intersection(a, b, slice));
    }
    if (ring.length < 3) continue;
    const x = ring.reduce((sum,p) => sum + p[u], 0) / ring.length;
    const y = ring.reduce((sum,p) => sum + p[v], 0) / ring.length;
    ring.sort((a,b) => Math.atan2(a[v]-y, a[u]-x) - Math.atan2(b[v]-y, b[u]-x));
    const start = cap.points.length;
    cap.points.push(...ring);
    cap.faces.push({...cell, nodes: ring.map((_,i) => start + i)});
  }
  return cap;
}

export function projection(camera: Camera, view: View, w: number, h: number, bbox: BBox) {
  const a = Math.sin(view.yaw), b = Math.cos(view.yaw);
  const c = Math.sin(view.pitch), d = Math.cos(view.pitch);
  const right: Vec = [b, -a, 0], up: Vec = [c*a, c*b, d], near: Vec = [-d*a, -d*b, c];
  const scale = Math.min(w, h) * .88 * view.zoom / camera.diameter;
  const [x,y,z] = camera.center;
  const depth = bbox.diameter + Math.hypot(bbox.center[0]-x, bbox.center[1]-y, bbox.center[2]-z);
  const offsetX = w/2 + view.panX, offsetY = h/2 + view.panY;
  const project = ([px, py, pz]: Vec): Vec => {
    const dot = (axis: Vec) => (px-x)*axis[0] + (py-y)*axis[1] + (pz-z)*axis[2];
    return [offsetX + scale*dot(right), offsetY - scale*dot(up), dot(near)/depth];
  };
  return {right, up, near, center: camera.center, scale, depth, offsetX, offsetY, project, w, h};
}
export type Projection = ReturnType<typeof projection>;

export function legend(bar: Bar, field: number, eigen: boolean, inspecting = false) {
  const [lo,hi] = bar.display;
  return {
    title: inspecting ? "CFL bottlenecks · EID" : eigen ? "Normalized |Φ|"
      : ["von Mises · Pa", "Damage / EPSP · 1", "Displacement |u| · m"][field],
    scale: eigen ? "Normalized Mode" : "1× True Scale",
    ticks: Array.from({length: 5}, (_,i) => scalar(lo + (hi-lo)*i/4)),
    disclosure: bar.label,
  };
}

export function ramp(value: number, [lo, hi]: number[]): Vec {
  const x = hi > lo ? 4 * Math.min(1, Math.max(0, (value-lo)/(hi-lo))) : 0;
  const k = Math.min(3, Math.floor(x));
  return stops[k].map((s,i) => Math.round(s + (stops[k+1][i]-s)*(x-k))) as Vec;
}
export interface Style { field: number; bar: Bar; highlighted: Set<number> }
export function shade(face: Face, {field, bar, highlighted}: Style): Vec {
  if (highlighted.has(face.element)) return [239, 45, 48];
  if (highlighted.size) return [116, 148, 179];
  if (!face.alive) return [137, 145, 158];
  if (field !== 2 && face.no_tensor) return [116, 131, 153];
  return ramp(face.values[field], bar.display);
}
export function visible(face: Face, live: boolean) {
  return live ? face.alive : !face.exposed;
}

export function normal(p: Vec, q: Vec, r: Vec): Vec {
  const x = q[0]-p[0], y = q[1]-p[1], z = q[2]-p[2];
  const a = r[0]-p[0], b = r[1]-p[1], c = r[2]-p[2];
  const nx = y*c-z*b, ny = z*a-x*c, nz = x*b-y*a;
  const length = Math.hypot(nx,ny,nz) || 1;
  return [nx/length, ny/length, nz/length];
}

// Pick tokens are dense 24-bit indices. Never put a potentially 32-bit
// solver EID in a float. Zero is the transparent FBO background.
export const decodePick = (rgba: ArrayLike<number>) => rgba[0] + 256*rgba[1] + 65536*rgba[2];
export const STRIDE = 11; // xyz, unit normal, RGB, pick token, flags (alive, exposed, priority)
export function packGeometry({points, faces}: Geometry, style: Style, base = 0, origin: Vec = [0,0,0]) {
  if (base + faces.length > 0xffffff) throw new RangeError("Too many pick IDs");
  let triangles = 0, lines = 0, masses = 0, edges = 0;
  for (const f of faces) {
    const n = f.nodes.length;
    if (n === 1) masses++;
    else if (n === 2) lines += 2;
    else { triangles += 3*(n-2); edges += 2*(n - Number(!!f.half_quad)); }
  }
  const vertices = new Float32Array((triangles+lines+masses)*STRIDE);
  const wire = new Uint32Array(edges);
  let t = 0, l = triangles, m = triangles+lines, e = 0;
  const zero: Vec = [0,0,0];
  for (let i=0; i<faces.length; i++) {
    const f = faces[i], ids = f.nodes, n = ids.length;
    const rgb = shade(f, style);
    const flags = +f.alive | (f.exposed ? 2 : 0) | (style.highlighted.has(f.element) ? 4 : 0);
    const write = (index: number, p: Vec, norm: Vec) => {
      let j = index * STRIDE;
      for (let k=0; k<3; k++) vertices[j++] = p[k] - origin[k];
      for (let k=0; k<3; k++) vertices[j++] = norm[k];
      for (let k=0; k<3; k++) vertices[j++] = rgb[k]/255;
      vertices[j++] = base + i + 1;
      vertices[j] = flags;
    };
    const p = points[ids[0]];
    if (n === 1) write(m++, p, zero);
    else if (n === 2) { write(l++, p, zero); write(l++, points[ids[1]], zero); }
    else for (let k=1; k<n-1; k++) {
      const q = points[ids[k]], r = points[ids[k+1]], norm = normal(p,q,r);
      if (k === 1) { wire[e++] = t; wire[e++] = t+1; }
      wire[e++] = t+1; wire[e++] = t+2;
      if (k === n-2 && !f.half_quad) { wire[e++] = t+2; wire[e++] = t; }
      write(t++, p, norm); write(t++, q, norm); write(t++, r, norm);
    }
  }
  return {vertices, wire, triangles, lines, masses, origin};
}
export type Packed = ReturnType<typeof packGeometry>;

export interface Layer {
  points: Vec[];
  id: number;
  face: Face;
  depth: number;
  priority: boolean;
}

// The fallback draws and picks the same clipped paths in painter's order.
export function canvasLayers(meshes: Geometry[], projection: Projection, slice: Plane, live: boolean,
                             highlighted: Set<number>) {
  const layers: Layer[] = [];
  let id = 0;
  for (const mesh of meshes) for (const face of mesh.faces) {
    id++;
    if (!visible(face, live)) continue;
    const polygon = clipPrimitive(face.nodes.map(i => mesh.points[i]), slice);
    if (polygon.length < Math.min(3, face.nodes.length)) continue;
    const points = polygon.map(projection.project);
    const depth = points.reduce((sum,p) => sum+p[2],0) / points.length;
    layers.push({points, id, face, depth, priority: highlighted.has(face.element)});
  }
  return layers.sort((a,b) => +a.priority - +b.priority || a.depth - b.depth);
}

export function pickCPU(layers: Layer[], x: number, y: number) {
  for (let i=layers.length-1; i>=0; i--) {
    const {points, id} = layers[i];
    const [a,b] = points;
    if (points.length === 1) {
      if (Math.hypot(x-a[0], y-a[1]) <= 3.5) return id;
    } else if (points.length === 2) {
      const u = b[0]-a[0], v = b[1]-a[1];
      const t = ((x-a[0])*u + (y-a[1])*v) / (u*u+v*v || 1);
      if (t >= 0 && t <= 1 && Math.hypot(x-a[0]-t*u, y-a[1]-t*v) <= 2) return id;
    } else {
      let inside = false;
      for (let j=0, k=points.length-1; j<points.length; k=j++) {
        const [px,py] = points[j], [qx,qy] = points[k];
        // An exact hit on the retained cut edge is inside, even on the
        // right or bottom side where the crossing test alone excludes it.
        if ((x-px)*(qy-py) === (y-py)*(qx-px) &&
            (x-px)*(x-qx) <= 0 && (y-py)*(y-qy) <= 0) return id;
        if ((py > y) !== (qy > y) && x < px + (qx-px)*(y-py)/(qy-py)) inside = !inside;
      }
      if (inside) return id;
    }
  }
  return 0;
}
