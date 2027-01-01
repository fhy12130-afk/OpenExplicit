import assert from "node:assert/strict";
import test from "node:test";
import {defaultValues, generateTemplate, templates, templateVariants} from "../src/templates.ts";

function card(deck, name, index = 0) {
  const rows = deck.split(/^(?=\*)/m).filter(s => s.startsWith("*" + name + "\n"));
  assert.ok(rows[index], "missing " + name);
  return rows[index].trim().split("\n").slice(1).map(s => s.split(",").map(Number));
}

test("all studio options have complete, connected input and exact preview counts", () => {
  assert.equal(templates.length, 6);
  const decks = templateVariants();
  assert.equal(new Set(decks.map(o => o.deck)).size, 24);
  for (const {deck, nodes, elements, extension, errors} of decks) {
    assert.deepEqual(errors, []);
    assert.doesNotMatch(deck, /undefined|NaN|Infinity|\*INCLUDE/);
    const inp = extension === "inp";
    assert.match(deck, inp ? /^\*HEADING\n[\s\S]+\*END STEP\n$/ : /^\*KEYWORD\n[\s\S]+\*END\n$/);
    const points = card(deck, "NODE");
    const cells = card(deck, deck.match(/^\*(ELEMENT[^\n]+)/m)[1]);
    assert.equal(points.length, nodes);
    assert.equal(cells.length, elements);
    const refs = new Set(cells.flatMap(row => row.slice(inp ? 1 : 2)));
    assert.equal(refs.size, nodes);
    for (const [id, ...p] of points) assert.ok(refs.has(id) && p.length === 3 && p.every(Number.isFinite));
    for (const group of deck.split("*SET_NODE_LIST\n").slice(1)) {
      for (const line of group.split("*")[0].trim().split("\n").slice(1)) {
        const ids = line.split(",").map(Number);
        assert.ok(ids.length <= 8 && ids.every(id => refs.has(id)));
      }
    }
  }
});

test("invalid inputs are rejected in both languages before building geometry", () => {
  for (const [slug, changes] of [
    ["rc-column", {H: "-1"}], ["rc-column", {n: "2.2"}], ["rc-column", {load: "pushdown", stroke: 3}],
    ["rc-column", {n: 64, nz: 400}], ["rc-column", {material: "invalid"}],
    ["cantilever", {nu: .5}], ["cantilever", {nu: -1}], ["cantilever", {section: "box", wall: .05}],
    ["cantilever", {F: "  "}], ["cantilever", {format: "exe"}], ["taylor", {nr: 64, nz: 500}],
    ["taylor", {R: Infinity}], ["lrb", {core: .2}], ["fire-column", {fire: 200}],
    ["fire-column", {T0: "290\n*END"}], ["riks", {H: 2}], ["riks", {steps: "1e300"}],
  ]) {
    const o = generateTemplate(slug,changes);
    assert.match(o.errors[0], /[\u4e00-\u9fff].* · [A-Za-z]/);
    assert.equal(o.deck, "");
    assert.equal(o.nodes + o.elements, 0);
  }
  assert.throws(() => defaultValues("unknown"), /Unknown template/);
  const values = defaultValues("rc-column");
  values.n = 400;
  assert.ok(generateTemplate("rc-column").deck);
});

test("solid concrete column uses the loaded Y face, SI strengths and a distinct pushdown path", () => {
  const o = generateTemplate("rc-column", {W: "2e0", R: "3.5", fc: 35, H: 4, b: .5, n: 2, nz: 5});
  assert.deepEqual(o.backends, ["CPU", "CUDA", "Metal"]);
  assert.equal(o.elements, 20);
  assert.equal(o.nodes, 54);
  assert.deepEqual(card(o.deck, "MAT_159")[2], [35e6,0,4]);
  assert.deepEqual(card(o.deck, "LOAD_BLAST_ENHANCED")[0], [1,2,.25,-3.5,2,0,2,2]);
  assert.doesNotMatch(o.deck, /BEAM|CONSTRAINED|SHELL/);
  const coords = card(o.deck, "NODE");
  const faces = card(o.deck, "SET_SEGMENT").slice(1);
  assert.equal(faces.length, 10);
  for (const face of faces) {
    const [a,b,c] = face.map(id => coords[id-1]);
    assert.ok(face.every(id => coords[id-1][2] === 0));
    assert.ok(b[1] > a[1] && c[3] > b[3]); // outward -Y
  }
  const {deck} = generateTemplate("rc-column", {load:"pushdown", material:"kc", fc:42, stroke:.004, W:""});
  assert.deepEqual(card(deck,"MAT_072R3")[1], [0,-42e6]);
  assert.doesNotMatch(deck, /BLAST/);
  assert.equal(card(deck,"DEFINE_CURVE").at(-1)[1], -.004);
  assert.match(deck, /\*BOUNDARY_PRESCRIBED_MOTION_SET/);
});

test("cantilever end loads, box walls and modal controls work in both readers", () => {
  for (const format of ["k","inp"]) {
    const {deck, elements} = generateTemplate("cantilever", {format, section:"box", F:-531, L:1.2});
    const nodes = card(deck, "NODE");
    assert.equal(elements, 120);
    assert.ok(nodes.every(([, ,y,z]) => y !== .05 || z !== .05));
    const [tip,dof,...load] = card(deck, format === "k" ? "LOAD_NODE_POINT" : "CLOAD")[0];
    assert.deepEqual(nodes[tip-1].slice(1), [1.2,.05,.1]);
    assert.equal(dof, 3);
    assert.equal(load.at(-1), -531);
    const modes = generateTemplate("cantilever", {format, analysis:"modal", F:""});
    assert.match(modes.deck, /\*(FREQUENCY|CONTROL_IMPLICIT_EIGENVALUE)\n10/);
    assert.doesNotMatch(modes.deck, /\*(CLOAD|LOAD_NODE)/);
    assert.deepEqual(modes.backends, ["CPU"]);
    const dynamic = generateTemplate("cantilever", {format, analysis:"explicit", end:.002});
    assert.match(dynamic.deck, /\*(DYNAMIC, EXPLICIT\n,|CONTROL_TERMINATION\n)0\.002/);
    assert.ok(dynamic.backends.includes("Metal"));
  }
});

test("Taylor rod has a circular boundary, two symmetry sets and an initially stationary wall face", () => {
  const {deck, backends} = generateTemplate("taylor", {nr:5, nz:8, v:123, R:.007, L:.056});
  const points = card(deck,"NODE");
  assert.match(deck, /\*MAT_015\n/);
  assert.match(deck, /\*EOS_GRUNEISEN\n/);
  assert.ok(!backends.includes("Metal"));
  const radius = ([,x,y]) => Math.hypot(x,y);
  assert.ok(points.every(p => radius(p) <= .007 + 1e-14));
  assert.equal(points.filter(p => Math.abs(radius(p)-.007) < 1e-14).length, 5 * 9);
  for (let i = 0; i < 3; i++) {
    const ids = card(deck, "SET_NODE_LIST", i).slice(1).flat();
    assert.deepEqual(ids, points.filter(p => p[i+1] === 0).map(p => p[0]));
  }
  const velocity = card(deck,"INITIAL_VELOCITY");
  assert.equal(velocity[0][1], 3);
  assert.equal(velocity[1][2], -123);
});

test("bearing connects a continuous lead core and shim, with cyclic force or stroke", () => {
  const o = generateTemplate("lrb", {pressure: .35, stroke: .012});
  assert.match(o.deck, /\*MAT_027\n/);
  assert.match(o.deck, /\*MAT_024\n/);
  assert.equal(card(o.deck,"ELEMENT_SOLID").filter(r => r[1] === 2).length, 3);
  assert.equal(card(o.deck,"DEFINE_CURVE")[2][1], 350000);
  assert.deepEqual(card(o.deck,"BOUNDARY_PRESCRIBED_MOTION_SET").map(r => r[4]), [.006,.006,.012]);
  const {deck} = generateTemplate("lrb", {drive:"force", force:1600});
  assert.doesNotMatch(deck, /PRESCRIBED_MOTION/);
  assert.deepEqual(card(deck,"LOAD_NODE_SET")[0], [4,1,11,100]);
});

test("thermal column couples side-face heating and isotropic expansion", () => {
  const {deck,nodes} = generateTemplate("fire-column", {T0:300, fire:900, k:27, alpha:2e-5, end:1800});
  assert.deepEqual(card(deck,"CONTROL_SOLUTION"), [[2]]);
  assert.deepEqual(card(deck,"INITIAL_TEMPERATURE_SET"), [[2,300]]);
  assert.deepEqual(card(deck,"MAT_THERMAL_ISOTROPIC")[1], [600,27]);
  assert.deepEqual(card(deck,"MAT_ADD_THERMAL_EXPANSION"), [[1,0,2e-5]]);
  assert.equal(card(deck,"SET_NODE_LIST",1).slice(1).flat().length, nodes);
  assert.equal(card(deck,"SET_SEGMENT").length - 1, 80);
  assert.deepEqual(card(deck,"DEFINE_CURVE").at(-1), [1800,900]);
});

test("Riks continuation uses matching arc radii, load paths and step limits", () => {
  for (const model of ["arch","column"]) {
    const options = {model, steps:317, area:.25};
    const k = generateTemplate("riks",options).deck;
    const inp = generateTemplate("riks",{...options,format:"inp"}).deck;
    const solution = card(k,"CONTROL_IMPLICIT_SOLUTION");
    const [initial,total,,max] = card(inp,"STATIC, RIKS")[0];
    assert.equal(solution[0][0], 9);
    assert.equal(solution[2][6], 317);
    assert.match(inp, /INC=317\n/);
    assert.equal(solution[2][0], initial);
    assert.equal(card(k,"CONTROL_TERMINATION")[0][0], total);
    assert.equal(card(k,"CONTROL_IMPLICIT_AUTO")[0].at(-1), max);
    const load = card(k,model === "arch" ? "LOAD_NODE_POINT" : "LOAD_NODE_SET")[0].at(-1);
    assert.equal(load,card(inp,"CLOAD")[0].at(-1));
    assert.ok(model === "arch" ? load < 0 : load > 0);
  }
});
