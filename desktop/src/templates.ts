// SI decks for OpenExplicit. Keep this module independent of React and Tauri:
// the native integration tests generate the exact same inputs as the editor.
export type Values = Record<string, string | number>;
type Label = [string, string];
export interface TemplateField {
  key: string;
  label: Label;
  default: string | number;
  options?: {value: string; label: Label}[];
  min?: number;
  max?: number;
  step?: number;
  when?: (values: Values) => boolean;
}
export interface TemplateDef {slug: string; title: Label; fields: TemplateField[]}
export interface GeneratedDeck {
  slug: string;
  extension: "k" | "inp";
  deck: string;
  nodes: number;
  elements: number;
  backends: string[];
  errors: string[];
}

function numeric(key: string, zh: string, en: string, value: number, min: number, max: number,
                 when?: TemplateField["when"], step?: number): TemplateField {
  return {key, label: [zh, en], default: value, min, max, step, when};
}
function choice(key: string, zh: string, en: string, ...options: [string, string, string][]): TemplateField {
  return {key, label: [zh, en], default: options[0][0],
    options: options.map(([value, zh, en]) => ({value, label: [zh, en]}))};
}
function count(key: string, zh: string, en: string, value: number, min: number, max: number) {
  return numeric(key, zh, en, value, min, max, undefined, 1);
}
const format = choice("format", "输入格式", "Format", ["k", "LS-DYNA · .k", "LS-DYNA · .k"],
  ["inp", "Abaqus · .inp", "Abaqus · .inp"]);
const blast = (v: Values) => v.load === "blast";
const arch = (v: Values) => v.model === "arch";

export const templates: TemplateDef[] = [
  {slug: "rc-column", title: ["RC 柱爆炸 / 轴压", "RC Column Blast / Pushdown"], fields: [
    choice("material", "混凝土本构", "Concrete model", ["cscm", "CSCM · MAT_159", "CSCM · MAT_159"],
      ["kc", "K&C · MAT_072R3", "K&C · MAT_072R3"]),
    choice("load", "工况", "Loading", ["blast", "ConWep 爆炸", "ConWep blast"],
      ["pushdown", "顶面轴压", "Axial pushdown"]),
    numeric("H", "柱高 H (m)", "Height H (m)", 3, .01, 100),
    numeric("b", "宽 b (m)", "Width b (m)", .4, .01, 10),
    numeric("h", "深 h (m)", "Depth h (m)", .4, .01, 10),
    numeric("fc", "抗压强度 f′c (MPa)", "Strength f′c (MPa)", 40.43, 12, 90),
    numeric("W", "TNT 当量 W (kg)", "TNT mass W (kg)", 5, .001, 1e5, blast),
    numeric("R", "表面爆距 R (m)", "Standoff R (m)", 2, .01, 1e3, blast),
    numeric("stroke", "轴压行程 (m)", "Shortening (m)", .003, 1e-7, 10, v => !blast(v)),
    count("n", "截面每边剖分", "Cells per side", 3, 1, 64),
    count("nz", "轴向剖分", "Axial cells", 20, 1, 400),
    numeric("end", "终止时间 (s)", "End time (s)", .003, 1e-8, 10),
  ]},
  {slug: "cantilever", title: ["悬臂梁 / 箱梁", "Cantilever / Box Girder"], fields: [
    format,
    choice("analysis", "分析类型", "Analysis", ["static", "隐式静力", "Implicit static"],
      ["modal", "模态提取", "Modal extraction"], ["explicit", "显式动力", "Explicit dynamics"]),
    choice("section", "截面", "Section", ["solid", "实心矩形", "Solid rectangle"], ["box", "箱形", "Box"]),
    numeric("L", "跨度 L (m)", "Span L (m)", 1, .01, 300),
    numeric("b", "宽 b (m)", "Width b (m)", .1, .001, 30),
    numeric("h", "高 h (m)", "Height h (m)", .1, .001, 30),
    numeric("wall", "壁厚 (m)", "Wall thickness (m)", .02, 1e-5, 10, v => v.section === "box"),
    numeric("E", "弹性模量 E (Pa)", "Modulus E (Pa)", 2e11, 1, 1e13),
    numeric("nu", "泊松比 ν", "Poisson ratio ν", .3, -.999, .4999),
    numeric("F", "端部力 Fz (N)", "Tip force Fz (N)", -18000, -1e12, 1e12, v => v.analysis !== "modal"),
    numeric("end", "终止时间 (s)", "End time (s)", .005, 1e-8, 10, v => v.analysis === "explicit"),
  ]},
  {slug: "taylor", title: ["Taylor 铜杆高速撞击", "Taylor Rod Impact"], fields: [
    numeric("L", "杆长 L₀ (m)", "Rod length L₀ (m)", .0324, 1e-4, 10),
    numeric("R", "半径 R₀ (m)", "Radius R₀ (m)", .0032, 1e-5, 1),
    numeric("v", "撞击速度 v₀ (m/s)", "Impact speed v₀ (m/s)", 190, .01, 1e4),
    numeric("end", "终止时间 (s)", "End time (s)", .00008, 1e-9, 1),
    count("nr", "径向剖分", "Radial cells", 4, 2, 64),
    count("nz", "轴向剖分", "Axial cells", 44, 1, 500),
  ]},
  {slug: "lrb", title: ["铅芯橡胶隔震支座", "Lead-Rubber Isolator"], fields: [
    numeric("W", "支座宽 W (m)", "Bearing width W (m)", .2, .01, 10),
    numeric("Hr", "橡胶总厚 (m)", "Rubber depth (m)", .05, .001, 2),
    numeric("core", "铅芯宽 (m)", "Lead width (m)", .04, .001, 5),
    numeric("pressure", "轴压 (MPa)", "Axial pressure (MPa)", .1, 0, 100),
    choice("drive", "水平加载", "Shear control", ["stroke", "往复行程", "Cyclic displacement"],
      ["force", "往复剪力", "Cyclic force"]),
    numeric("stroke", "行程幅值 (m)", "Stroke amplitude (m)", .01, 1e-7, 10, v => v.drive === "stroke"),
    numeric("force", "剪力幅值 (N)", "Force amplitude (N)", 1000, .001, 1e9, v => v.drive === "force"),
  ]},
  {slug: "fire-column", title: ["火灾热-结构耦合柱", "Fire-Exposed Thermal Column"], fields: [
    numeric("L", "柱长 L (m)", "Length L (m)", 2, .01, 100),
    numeric("T0", "初始温度 (K)", "Initial temperature (K)", 293.15, 1, 5000),
    numeric("fire", "受火气温 (K)", "Fire gas temperature (K)", 1073.15, 1, 5000),
    numeric("k", "导热系数 (W/m·K)", "Conductivity (W/m·K)", 45, .001, 1e5),
    numeric("alpha", "热膨胀系数 (K⁻¹)", "Expansion (K⁻¹)", 1.2e-5, 0, .001),
    numeric("end", "受火时长 (s)", "Fire duration (s)", 600, .01, 86400),
  ]},
  {slug: "riks", title: ["浅拱 / 软化柱弧长追踪", "Riks Snap-Through / Softening"], fields: [
    format,
    choice("model", "模型", "Model", ["arch", "Mises 浅拱", "Mises truss"],
      ["column", "J2 软化柱受拉", "J2 column in tension"]),
    numeric("L", "半跨 L (m)", "Half-span L (m)", 1, .001, 100, arch),
    numeric("H", "矢高 H (m)", "Rise H (m)", .03, 1e-5, 100, arch),
    numeric("length", "柱长 (m)", "Column length (m)", 1, .001, 100, v => !arch(v)),
    numeric("E", "弹性模量 E (Pa)", "Modulus E (Pa)", 500, .01, 1e13, arch),
    numeric("columnE", "弹性模量 E (Pa)", "Modulus E (Pa)", 10, .01, 1e13, v => !arch(v)),
    numeric("area", "截面积 (m²)", "Area (m²)", 1, 1e-8, 100),
    count("steps", "最大弧长步数", "Max arc increments", 1024, 1, 100000),
  ]},
];

function definition(slug: string) {
  const def = templates.find(t => t.slug === slug);
  if (!def) throw new Error("未知模板 · Unknown template");
  return def;
}
export function defaultValues(slug: string): Values {
  return Object.fromEntries(definition(slug).fields.map(f => [f.key, f.default]));
}

type Numbers = Record<string, number>;
function validate(def: TemplateDef, v: Values, n: Numbers) {
  const errors: string[] = [];
  for (const field of def.fields) {
    if (field.when && !field.when(v)) continue;
    const {key, options, label, min, max, step} = field, value = v[key];
    if (options) {
      if (!options.some(opt => opt.value === value))
        errors.push(`${label[0]}选项无效 · Invalid ${label[1]} option`);
      continue;
    }
    const token = String(value).trim();
    const num = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(token) ? Number(token) : NaN;
    if (!Number.isFinite(num) || min === undefined || max === undefined || num < min || num > max
      || (step === 1 && !Number.isInteger(num))) {
      errors.push(`${label[0]}须为 ${min} 至 ${max} 的${step === 1 ? "整数" : "数值"} · ${label[1]} must be ${step === 1 ? "an integer" : "a number"} in [${min}, ${max}]`);
    } else n[key] = num;
  }
  if (errors.length) return errors;
  if ((def.slug === "rc-column" && n.n ** 2 * n.nz > 100000)
    || (def.slug === "taylor" && rodCells(n.nr) * n.nz > 100000))
    errors.push("网格过大，最多 100000 个单元 · Mesh exceeds 100,000 elements");
  if (def.slug === "rc-column" && !blast(v) && n.stroke >= n.H)
    errors.push("轴压行程须小于柱高 · Shortening must be less than the column height");
  if (v.section === "box" && 2 * n.wall >= Math.min(n.b, n.h))
    errors.push("壁厚须小于短边的一半 · Wall thickness must be less than half the smaller dimension");
  if (def.slug === "lrb" && n.core >= n.W)
    errors.push("铅芯宽度须小于支座宽度 · Lead core must be narrower than the bearing");
  if (def.slug === "fire-column" && n.fire <= n.T0)
    errors.push("受火气温须高于初始温度 · Fire temperature must exceed initial temperature");
  if (arch(v) && n.H >= n.L)
    errors.push("浅拱矢高须小于半跨 · The rise must be less than the half-span");
  return errors;
}

type Point = [number, number];
interface Section {points: Point[]; quads: number[][]}
interface Mesh {points: number[][]; cells: number[][]}
const sequence = (n: number, start = 0) => Array.from({length: n}, (_, i) => start + i);
const divisions = (n: number, length: number) => sequence(n + 1).map(i => length * (i / n));

// Build only referenced nodes, including for a hollow box section.
function rectangle(xs: number[], ys: number[], hollow = false): Section {
  const points: Point[] = [], quads: number[][] = [], ids = new Map<number, number>();
  function node(i: number, j: number) {
    const key = j * xs.length + i;
    if (!ids.has(key)) ids.set(key, points.push([xs[i], ys[j]]) - 1);
    return ids.get(key)!;
  }
  for (let j = 0; j + 1 < ys.length; ++j) {
    for (let i = 0; i + 1 < xs.length; ++i) {
      if (hollow && i && j && i < xs.length - 2 && j < ys.length - 2) continue;
      quads.push([node(i,j), node(i+1,j), node(i+1,j+1), node(i,j+1)]);
    }
  }
  return {points, quads};
}

// Quarter section with a regular square core and rings blended out to a
// circular boundary. This avoids coincident nodes on the axis of the rod.
function rodCells(nr: number) {
  const m = Math.floor(nr / 2);
  return m * m + 2 * m * (nr - m);
}
function quarterRod(radius: number, nr: number) {
  const m = Math.floor(nr / 2), side = .4 * radius;
  const grid = divisions(m, side), section = rectangle(grid, grid);
  const {points, quads} = section;
  const edge = points.map((_, i) => i).filter(i => points[i].includes(side))
    .sort((i, j) => (points[i][1] - points[i][0]) - (points[j][1] - points[j][0]));
  let inner = edge;
  for (let k = 1; k <= nr - m; ++k) {
    const u = k / (nr - m);
    const outer = edge.map((id, i) => {
      const angle = Math.PI * i / (4 * m);
      const x = i === 2 * m ? 0 : points[id][0] * (1 - u) + radius * Math.cos(angle) * u;
      const y = points[id][1] * (1 - u) + radius * Math.sin(angle) * u;
      return points.push([x, y]) - 1;
    });
    for (let i = 0; i < 2 * m; ++i) quads.push([inner[i], outer[i], outer[i+1], inner[i+1]]);
    inner = outer;
  }
  return section;
}

// Section indices are zero based. Connectivity and node sets are one based.
function extrude(section: Section, zs: number[], part = (_i: number, _k: number) => 1) {
  const count = section.points.length;
  const points = zs.flatMap(z => section.points.map(([x, y]) => [x, y, z]));
  const cells: number[][] = [];
  const layer = (k: number) => sequence(count, 1 + k * count);
  for (let k = 0; k + 1 < zs.length; ++k) {
    section.quads.forEach((quad, i) => {
      const bottom = quad.map(n => n + 1 + k * count);
      cells.push([part(i,k), ...bottom, ...bottom.map(n => n + count)]);
    });
  }
  return {points, cells, layer, bottom: layer(0), top: layer(zs.length - 1)};
}

// Comma delimited rows avoid fixed-width overflow on small scientific values.
const number = (v: number) => Number(v.toPrecision(14));
function rows(data: number[][]) {
  return data.map(row => row.join(",")).join("\n");
}
function geometry(mesh: Mesh, abaqus = false) {
  const nodes = mesh.points.map((xyz, i) => [i + 1, ...xyz.map(number)]);
  const cells = mesh.cells.map((cell, i) => [i + 1, ...(abaqus ? cell.slice(1) : cell)]);
  return `*NODE
${rows(nodes)}
${abaqus ? "*ELEMENT, TYPE=C3D8, ELSET=Solid" : "*ELEMENT_SOLID"}
${rows(cells)}`;
}
function set(id: number, nodes: number[], abaqus = false) {
  const lines = [abaqus ? "*NSET, NSET=S" + id : "*SET_NODE_LIST\n" + id];
  for (let i = 0; i < nodes.length; i += 8) lines.push(nodes.slice(i, i+8).join(","));
  return lines.join("\n");
}
const keyword = (title: string, body: string) => `*KEYWORD\n*TITLE\n${title} (SI)\n${body}\n*END\n`;
const heading = (title: string, body: string) => `*HEADING\n${title} (SI)\n${body}\n*END STEP\n`;
const plots = (dt: number) => `*DATABASE_BINARY_D3PLOT\n${number(dt)}`;
const explicit = ["CPU", "CUDA", "Metal"];
const implicit = ["CPU", "CUDA"];
function result(deck: string, mesh: Mesh, backends: string[]) {
  return {deck, nodes: mesh.points.length, elements: mesh.cells.length, backends};
}

function column({H,b,h,fc,W,R,stroke,n,nz,end}: Numbers, v: Values) {
  const mesh = extrude(rectangle(divisions(n,b), divisions(n,h)), divisions(nz,H));
  // The first row of each layer borders y=0. Its outward normal is -Y.
  const faces = mesh.cells.filter((_,i) => i % (n*n) < n).map(c => [c[1],c[2],c[6],c[5]]);
  const concrete = v.material === "cscm" ? `*MAT_159
1,2400,0,0,1,1.15,0,0
0
${number(fc * 1e6)},0,4` : `*MAT_072R3
1,2400,0.2
0,${number(-fc * 1e6)}`;
  const load = blast(v) ? `*SET_SEGMENT
10
${rows(faces)}
*LOAD_BLAST_ENHANCED
1,${W},${b/2},${-R},${H/2},0,2,2
0,0,0,0,0,0,0
*LOAD_BLAST_SEGMENT_SET
1,10,0,1` : `${set(2, mesh.top)}
*DEFINE_CURVE
1
0,0
${end},${-stroke}
*BOUNDARY_PRESCRIBED_MOTION_SET
2,3,2,1,1`;
  return result(keyword(`Concrete column - ${v.load}`, `$ Solid concrete only. No discrete reinforcement.
*CONTROL_TERMINATION
${end}
*CONTROL_TIMESTEP
0,0.5
*SECTION_SOLID
1,2
${concrete}
*PART
Concrete
1,1,1
${geometry(mesh)}
${set(1,mesh.bottom)}
*BOUNDARY_SPC_SET
1,0,1,1,1
${load}
${plots(end / 20)}`), mesh, explicit);
}

function beam({L,b,h,wall,E,nu,F,end}: Numbers, v: Values) {
  const box = v.section === "box", modal = v.analysis === "modal", dynamic = v.analysis === "explicit";
  const grid = (d: number) => box ? [0,wall,d/2,d-wall,d] : [0,d/2,d];
  const mesh = extrude(rectangle(grid(b), grid(h), box), divisions(10,L));
  // A cyclic permutation aligns the span with X without reversing Jacobians.
  mesh.points = mesh.points.map(([x,y,z]) => [z,x,y]);
  const tip = mesh.top.find(id => {
    const [,y,z] = mesh.points[id-1];
    return y === b/2 && z === (box ? h : h/2);
  });
  const title = `Steel cantilever - ${v.section} - ${v.analysis}`;
  const time = dynamic ? end : 1, backends = dynamic ? explicit : modal ? ["CPU"] : implicit;
  if (v.format === "inp") {
    const procedure = modal ? "*FREQUENCY\n10" : dynamic ? `*DYNAMIC, EXPLICIT\n,${end}` : "*STATIC\n0.25,1,1e-6,0.25";
    return result(heading(title, `${geometry(mesh,true)}
${set(1,mesh.bottom,true)}
*MATERIAL, NAME=Steel
*DENSITY
7850
*ELASTIC
${E},${nu}
*SOLID SECTION, ELSET=Solid, MATERIAL=Steel
,
*BOUNDARY
S1,1,3${dynamic ? `\n*AMPLITUDE, NAME=Ramp\n0,0,${time},1` : ""}
*STEP
${procedure}${modal ? "" : `\n*CLOAD${dynamic ? ", AMPLITUDE=Ramp" : ""}\n${tip},3,${F}`}`), mesh, backends);
  }
  const controls = modal ? `*CONTROL_IMPLICIT_GENERAL
1,1,1
*CONTROL_IMPLICIT_EIGENVALUE
10` : dynamic ? "*CONTROL_TIMESTEP\n0,0.8" : `*CONTROL_IMPLICIT_GENERAL
1,0.25,2
*CONTROL_IMPLICIT_AUTO
1,11,2,1e-6,0.25
*CONTROL_IMPLICIT_SOLUTION
12,40,15,1e-3,1e-2,1e-2`;
  return result(keyword(title, `*CONTROL_TERMINATION
${time}
${controls}
*SECTION_SOLID
1,2
*MAT_ELASTIC
1,7850,${E},${nu}
*PART
Steel
1,1,1
${geometry(mesh)}
${set(1,mesh.bottom)}
*BOUNDARY_SPC_SET
1,0,1,1,1
*DATABASE_HISTORY_NODE
${tip}${modal ? "" : `
*DEFINE_CURVE
1
0,0
${time},1
*LOAD_NODE_POINT
${tip},3,1,${F}
${plots(time / 20)}`}`), mesh, backends);
}

function taylor({L,R,v,end,nr,nz}: Numbers) {
  const mesh = extrude(quarterRod(R, nr), divisions(nz,L));
  const plane = (axis: number) => mesh.points.flatMap((p, i) => p[axis] === 0 ? [i+1] : []);
  return result(keyword("Taylor impact - OFHC copper quarter rod", `$ Symmetry at x=y=0. Frictionless wall at z=0 starts at rest.
*CONTROL_TERMINATION
${end}
*CONTROL_TIMESTEP
0,0.35
*SECTION_SOLID
1,1
*MAT_015
1,8960,4.77e10,0,0,0,0,0
9e7,2.92e8,0.31,0.025,1.09,1356,293,1
383,0,0,0,0,0,0,0
0,0,0,0,0
*EOS_GRUNEISEN
4,3940,1.489,0,0,2.02,0.47,0
1
*PART
OFHC Cu
1,1,1,4
${geometry(mesh)}
${set(1,plane(0))}
${set(2,plane(1))}
${set(3,mesh.bottom)}
*BOUNDARY_SPC_SET
1,0,1,0,0
2,0,0,1,0
3,0,0,0,1
*INITIAL_VELOCITY
0,3,0,0,0
0,0,${-v},0,0,0
0,0,0,0,0,0
${plots(end / 16)}`), mesh, ["CPU","CUDA"]);
}

function bearing({W,Hr,core,pressure,stroke,force}: Numbers, v: Values) {
  const axis = [-W/2, -core/2, core/2, W/2], shim = .01;
  const mesh = extrude(rectangle(axis,axis), [0, Hr/2, Hr/2 + shim, Hr + shim],
    (i,k) => i === 4 ? 2 : k === 1 ? 3 : 1);
  const cap = mesh.cells.slice(-9).map(c => c.slice(5));
  const cyclic = v.drive === "stroke" ? `*BOUNDARY_PRESCRIBED_MOTION_SET
2,1,2,11,${stroke/2}
3,1,2,11,${stroke/2}
4,1,2,11,${stroke}` : `*LOAD_NODE_SET
4,1,11,${force / mesh.top.length}`;
  return result(keyword("Lead-rubber bearing - pressure and cyclic shear", `$ Two rubber layers, one 10 mm steel shim, a continuous square lead plug.
*CONTROL_TERMINATION
0.05
*CONTROL_IMPLICIT_GENERAL
1,0.00025,2
*CONTROL_IMPLICIT_AUTO
1,11,2,1e-8,0.00025
*CONTROL_IMPLICIT_SOLUTION
12,60,30,1e-4,1e-4,1e-5
*SECTION_SOLID
1,2
*MAT_027
1,1100,0.495,350000,150000
0,0,0,0,0,0
*MAT_024
2,11340,1.6e10,0.44,1e7,1e6
0,0,0,0,0
0,0,0,0,0,0,0,0
0,0,0,0,0,0,0,0
*MAT_ELASTIC
3,7850,2e11,0.3
*PART
Rubber
1,1,1
*PART
Lead
2,1,2
*PART
Shim
3,1,3
${geometry(mesh)}
${sequence(4).map(i => set(i+1,mesh.layer(i))).join("\n")}
*SET_SEGMENT
5
${rows(cap)}
*BOUNDARY_SPC_SET
1,0,1,1,1
4,0,0,1,0
*DEFINE_CURVE
10
0,0
0.01,${number(pressure * 1e6)}
0.05,${number(pressure * 1e6)}
*LOAD_SEGMENT_SET
5,10,1,0
*DEFINE_CURVE
11
0,0
0.01,0
0.02,1
0.04,-1
0.05,0
${cyclic}
${plots(.001)}`), mesh, implicit);
}

function fireColumn({L,T0,fire,k,alpha,end}: Numbers) {
  const cross = divisions(2,.1);
  const mesh = extrude(rectangle(cross,cross), divisions(10,L));
  const sides: number[][] = [];
  // Attach convection and radiation to external side faces only.
  mesh.cells.forEach(([,a,b,c,d,e,f,g,h],i) => {
    sides.push(i % 2 ? [b,c,g,f] : [d,a,e,h], i % 4 < 2 ? [a,b,f,e] : [c,d,h,g]);
  });
  const dt = number(end / 60);
  return result(keyword("Steel column - four-sided fire and free axial expansion", `$ Constant hot gas, convection 25 W/(m^2 K), emissivity 0.7.
*CONTROL_SOLUTION
2
*CONTROL_THERMAL_SOLVER
1,1,1,1e-10,0,1,0.9
*CONTROL_THERMAL_TIMESTEP
0,1,${dt}
*CONTROL_TERMINATION
${end}
*CONTROL_IMPLICIT_GENERAL
1,${dt},2
*SECTION_SOLID
1,2
*MAT_ELASTIC
1,7850,2e11,0.3
*MAT_THERMAL_ISOTROPIC
9,7850
600,${k}
*MAT_ADD_THERMAL_EXPANSION
1,0,${alpha}
*PART
Steel
1,1,1,0,0,0,0,9
${geometry(mesh)}
${set(1,mesh.bottom)}
${set(2,sequence(mesh.points.length,1))}
*SET_SEGMENT
3
${rows(sides)}
*INITIAL_TEMPERATURE_SET
2,${T0}
*DEFINE_CURVE
10
0,${fire}
${end},${fire}
*BOUNDARY_CONVECTION_SET
3,0,25,10,1
*BOUNDARY_RADIATION_SET
3,0,0,0.7,10,1
*BOUNDARY_SPC_SET
1,0,0,0,1
*BOUNDARY_SPC_NODE
1,0,1,1,0
2,0,0,1,0
${plots(end / 20)}`), mesh, implicit);
}

function riks({L,H,length,E: barE,columnE,area,steps}: Numbers, v: Values) {
  const truss = arch(v), abaqus = v.format === "inp";
  const title = truss ? "Shallow Mises truss" : "Softening J2 column in tension";
  const width = Math.sqrt(area), E = truss ? barE : columnE;
  const mesh = truss ? {points: [[-L,0,0],[0,H,0],[L,0,0]], cells: [[1,1,2],[1,2,3]]} :
    extrude(rectangle([0,width],[0,width]), [0,length]);
  // Scale the M19 arc budget with geometry and the peak force. Both readers
  // use sqrt(||du||² + ||f_ref||² dLambda²) with a unit load weight.
  const yieldStress = .001 * E, peak = area * yieldStress;
  const force = number(truss ? -(4/9) * E * area * (H/L)**3 : peak / 4);
  const budget = truss ? 2.1 * H + Math.abs(force) : .025 * length + peak;
  const total = number(budget), max = number(total / 690), start = number(.8 * max), min = number(1e-5 * max);
  const nodes = truss ? "*NODE\n" + rows(mesh.points.map((p,i) => [i+1,...p])) : geometry(mesh,abaqus);
  if (abaqus) {
    const elements = truss ? `*ELEMENT, TYPE=T3D2, ELSET=Solid
1,1,2
2,2,3` : `${set(1,[1,2,3,4],true)}
${set(2,[5,6,7,8],true)}
${set(3,[1,4,5,8],true)}
${set(4,[1,2,5,6],true)}`;
    const material = truss ? "" : `\n*PLASTIC
${yieldStress},0
${number(yieldStress * .3)},0.03`;
    return result(heading(title, `${nodes}
${elements}
*MATERIAL, NAME=Bar
*DENSITY
1
*ELASTIC
${E},0.3${material}
*SOLID SECTION, ELSET=Solid, MATERIAL=Bar
${truss ? area : ","}
*BOUNDARY
${truss ? "1,1,3\n2,1\n2,3\n3,1,3" : "S1,3\nS3,1\nS4,2"}
*STEP, NLGEOM=YES, INC=${steps}
*STATIC, RIKS
${start},${total},${min},${max}
*CLOAD
${truss ? "2,2" : "S2,3"},${force}`), mesh, ["CPU"]);
  }
  const model = truss ? `*ELEMENT_BEAM
1,1,1,2
2,1,2,3
*SECTION_BEAM
1,3
${area}
*MAT_ELASTIC
1,1,${E},0.3
*BOUNDARY_SPC_NODE
1,0,1,1,1
2,0,1,0,1
3,0,1,1,1` : `*SECTION_SOLID
1,2
*MAT_024
1,1,${E},0.3,${yieldStress},0
0,0,0,0,0
0,0.03
${yieldStress},${number(yieldStress * .3)}
${set(1,[1,2,3,4])}
${set(2,[5,6,7,8])}
${set(3,[1,4,5,8])}
${set(4,[1,2,5,6])}
*BOUNDARY_SPC_SET
1,0,0,0,1
3,0,1,0,0
4,0,0,1,0`;
  return result(keyword(title, `*CONTROL_TERMINATION
${total}
*CONTROL_IMPLICIT_GENERAL
1,${start},2
*CONTROL_IMPLICIT_AUTO
1,11,2,${min},${max}
*CONTROL_IMPLICIT_SOLUTION
9,40,15,1e-6,1e-8,1e-9
0,0,0,0,0,0,0,0
${start},1,0,1,0,0,${steps}
${nodes}
${model}
*PART
Bar
1,1,1
*DEFINE_CURVE
1
0,0
${total},1
*LOAD_NODE_${truss ? "POINT" : "SET"}
2,${truss ? 2 : 3},1,${force}
*DATABASE_HISTORY_NODE
${truss ? 2 : 7}
${plots(total / 20)}`), mesh, ["CPU"]);
}

export function generateTemplate(slug: string, values: Values = {}): GeneratedDeck {
  const def = definition(slug), v = {...defaultValues(slug), ...values}, n: Numbers = {};
  const errors = validate(def, v, n);
  const extension = def.fields.includes(format) && v.format === "inp" ? "inp" : "k";
  const info = {slug, extension, errors} as const;
  if (errors.length) return {...info, deck: "", nodes: 0, elements: 0, backends: []};
  const generators: Record<string, (n: Numbers, v: Values) => ReturnType<typeof result>> = {
    "rc-column": column, cantilever: beam, taylor, lrb: bearing, "fire-column": fireColumn, riks,
  };
  return {...info, ...generators[slug](n, v)};
}

// Exercise the full cross-product of discrete options at default dimensions.
export function templateVariants(): GeneratedDeck[] {
  return templates.flatMap(({slug,fields}) => {
    let variants: Values[] = [{}];
    for (const {key, options} of fields) {
      if (options) variants = options.flatMap(opt => variants.map(v => ({...v, [key]: opt.value})));
    }
    return variants.map(v => generateTemplate(slug,v));
  });
}
