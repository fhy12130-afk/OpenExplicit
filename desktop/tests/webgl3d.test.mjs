import assert from "node:assert/strict";
import test from "node:test";
import {colorbar} from "../src/preview.ts";
import {
  bounds, canvasLayers, clipPrimitive, decodePick, home, isClipped, legend, noClip, normal, packGeometry, pickCPU,
  plane, presets, projection, ramp, section, shade, stops, STRIDE, visible, worldPoints,
} from "../src/webgl3d.ts";
import {drawAnnotations, drawCanvas, drawLegend, legendHeight} from "../src/canvas3d.ts";
import {createRenderer} from "../src/webglRenderer.ts";

const cube = [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]];
const box = bounds(cube);
const slice = {...noClip, enabled:true};
const cell = (nodes, element=42) => ({nodes,element,alive:true,values:[128,.25,.125]});
const style = {field:0,bar:colorbar([0,256],"",""),highlighted:new Set()};
const solid = cell([0,1,2,3,4,5,6,7]);

test("only a normalized mode accepts gain, and a floating GPU origin preserves true small motion", () => {
  const frame = {points:[[2,100000.001,4],[1,100000,2]], faces:[cell([0,1])]};
  assert.deepEqual(worldPoints(frame,0),frame.points);
  assert.deepEqual(worldPoints(frame,-1e9),frame.points);
  const modal = {...frame,mode_reference:[[1,100000,4],[1,100000,2]]};
  assert.deepEqual(worldPoints(modal,0),modal.mode_reference);
  assert.equal(worldPoints(modal,-2)[0][0],-1);
  const {vertices} = packGeometry(frame, style, 0, bounds(frame.points).center);
  assert.ok(Math.abs(vertices[1]-vertices[STRIDE+1]-.001) < 1e-9);
});

test("triangles, quads, split quads, beams and masses have dense stable pick tokens and edge indices", () => {
  const faces = [
    cell([7],0xffffffff), cell([0,1]), cell([0,1,2,3]), {...cell([0,1,2],88),half_quad:true,exposed:true},
    {...cell([2,1,0]),alive:false},
  ];
  const s = {...style,highlighted:new Set([88])};
  const {vertices:v,wire,triangles,lines,masses} = packGeometry({points:cube,faces},s);
  assert.ok(v instanceof Float32Array && wire instanceof Uint32Array);
  assert.deepEqual([triangles,lines,masses,v.length],[12,2,1,15*STRIDE]);
  assert.deepEqual([...wire],[0,1,1,2,4,5,5,3,6,7,7,8,9,10,10,11,11,9]);
  assert.deepEqual([...v.slice(3,6)],[0,0,1]);
  assert.equal(v[9*STRIDE+5],-1);
  assert.deepEqual([0,6,9,12,14].map(i => v[i*STRIDE+9]),[3,4,5,2,1]);
  assert.deepEqual([0,6,9,12,14].map(i => v[i*STRIDE+10]),[1,7,0,1,1]);
  assert.deepEqual([...v.slice(12*STRIDE+3,12*STRIDE+6)],[0,0,0]);
  assert.deepEqual(shade(faces[3],s),[239,45,48]);
  assert.deepEqual(normal(cube[0],cube[0],cube[2]),[0,0,0]);
  assert.equal(faces[decodePick([1,0,0,255])-1].element,0xffffffff);
  assert.equal(decodePick([0,0,0,0]),0);
  assert.equal(decodePick([67,98,129,255]),0x816243);
  assert.throws(() => packGeometry({points:cube,faces},s,0xffffff),RangeError);
});

test("strict world half-space on every axis, both orientations and the exact boundary", () => {
  const bbox = bounds([[-3,1,-10],[9,7,0]]);
  for (const [axis,i,cut] of [["x",0,0],["y",1,2.5],["z",2,-7.5]]) {
    for (const invert of [true,false]) {
      const clip = {enabled:true,axis,ratio:.25,invert};
      const on = [0,0,0]; on[i] = cut;
      assert.equal(plane(bbox,clip).cut,cut);
      assert.equal(isClipped(on,bbox,clip),false);
      assert.equal(isClipped(bbox.min,bbox,clip),invert);
      assert.equal(isClipped(bbox.max,bbox,clip),!invert);
      assert.equal(isClipped(bbox.max,bbox,noClip),false);
      const beam = clipPrimitive([bbox.min,bbox.max],plane(bbox,clip));
      assert.equal(beam.length,2);
      assert.equal(beam[invert ? 0 : 1][i],cut);
      assert.ok(beam.every(point => !isClipped(point,bbox,clip)));
    }
  }
  assert.equal(clipPrimitive(cube,plane(bbox,noClip)),cube);
  assert.equal(plane(bbox,{...slice,ratio:-1}).cut,-3);
  assert.equal(plane(bbox,{...slice,ratio:2}).cut,9);
  assert.equal(clipPrimitive([cube[0],cube[1],cube[3]],plane(box,slice)).length,4);
});

test("filled cuts use the retained solid, support Tet4, Wedge6 and Hex8 and keep their actual fields", () => {
  const horizontal = plane(box,{...slice,axis:"z"});
  const cap = section(cube,[cell([0,1,3,4]),cell([0,1,3,4,5,7]),solid],horizontal);
  assert.deepEqual(cap.faces.map(f => f.nodes.length),[3,3,4]);
  assert.ok(cap.points.every(p => p[2] === .5));
  assert.deepEqual(cap.faces[2].values,solid.values);
  const packed = packGeometry(cap,style,108);
  assert.equal(packed.triangles,12);
  assert.equal(packed.vertices[9],109);
  const both = [...cube,...cube.map(([x,y,z]) => [x,y,z+1])];
  const cells = [solid,cell(solid.nodes.map(i => i+8),99)];
  for (const invert of [false,true]) {
    const cut = section(both,cells,plane(bounds(both),{...slice,axis:"z",invert}));
    assert.deepEqual(cut.faces.map(f => f.element),[invert ? 99 : 42]);
  }
  assert.equal(section(cube,[solid],plane(box,noClip)).faces.length,0);
  assert.equal(section(cube,[cell([0,1,3,4])],{...horizontal,cut:1}).faces.length,0);
});

test("CPU picking follows clipped pixels, hidden erosion interfaces, depth and priority", () => {
  const p = projection(box,presets.XY,400,300,box);
  const layers = (faces,live=true,priority=new Set()) =>
    canvasLayers([{points:cube,faces}],p,plane(box,slice),live,priority);
  const face = cell([0,1,2,3]), front = cell([4,5,6,7],99);
  const pair = [face,front];
  const pick = (layers,point) => pickCPU(layers,...p.project(point));
  assert.equal(pick(layers(pair),[.25,.5,1]),2);
  assert.equal(pick(layers(pair),[.75,.5,1]),0);
  assert.equal(pick(layers(pair),[.5,.5,1]),2);
  assert.equal(pick(layers(pair),[.500001,.5,1]),0);
  assert.equal(pick(layers(pair,true,new Set([42])),[.25,.5,1]),1);
  const erosion = [{...face,exposed:true},{...front,alive:false}];
  assert.equal(pick(layers(erosion),[.25,.5,1]),1);
  assert.equal(pick(layers(erosion,false),[.25,.5,1]),2);
  assert.equal(visible(erosion[0],false),false);
  const beam = layers([cell([0,1])]);
  assert.equal(pick(beam,[.25,0,0]),1);
  assert.equal(pick(beam,[.75,0,0]),0);
  assert.equal(pick(layers([cell([0,4])]),cube[0]),1);
  assert.equal(pick(layers([cell([0])]),cube[0]),1);
  assert.equal(pick(layers([cell([1])]),cube[1]),0);
  assert.equal(pick(layers([cell([0])]),cube[2]),0);
});

test("camera presets are orthonormal, zoom and pan do not affect depth or world positions", () => {
  for (const preset of Object.values(presets)) {
    const a = projection(box,preset,400,200,box);
    const b = projection(box,{...preset,panX:13,panY:-5, zoom:3},400,200,box);
    assert.deepEqual(b.project(box.center),[213,95,0]);
    assert.equal(b.project(cube[0])[2],a.project(cube[0])[2]);
    for (const v of [a.right,a.up,a.near]) assert.ok(Math.abs(Math.hypot(...v)-1)<1e-12);
    assert.ok(Math.abs(a.right.reduce((s,v,i) => s+v*a.up[i],0)) < 1e-12);
  }
  assert.equal(presets.ISO,home);
  assert.equal(bounds([[0,0,0]]).diameter,1);
});

test("screen and PNG vector legends disclose exact unfiltered limits, units, ticks and scale at any width", () => {
  const bar = colorbar([1e-13,33342699.30302945],"2","10");
  const s = {style:{...style,bar},eigen:false};
  const info = legend(bar,0,false);
  assert.equal(info.scale,"1× True Scale");
  assert.equal(info.title,"von Mises · Pa");
  assert.equal(info.disclosure,"Clamped [2, 10] · True data [1e-13, 33342699.30302945]");
  assert.deepEqual(info.ticks,["2","4","6","8","10"]);
  assert.equal(legend(bar,2,false).title,"Displacement |u| · m");
  assert.equal(legend(bar,2,true).scale,"Normalized Mode");
  assert.equal(legend(bar,2,true).title,"Normalized |Φ|");
  assert.ok(legendHeight(s) > legendHeight({style}));
  for (const width of [350,1000]) {
    const strings = [], colors = [];
    const context = {
      save(){},restore(){},translate(){},fillRect(){},fillText(text){strings.push(text);},
      measureText(text){return {width:text.length*8};},
      createLinearGradient(){return {addColorStop(i,color){colors.push(color);}};},
    };
    drawLegend(context,s,width,"black");
    assert.equal(colors.length,5);
    assert.ok(strings.join(" · ").endsWith(bar.label));
    assert.deepEqual(strings.slice(0,2),[info.title,info.scale]);
  }
  assert.equal(legend(colorbar([2,8],"9","1"),0,false).disclosure,"");
  assert.deepEqual(ramp(-1,bar.display),stops[0]);
  assert.deepEqual(ramp(100,bar.display),stops[4]);
  assert.deepEqual(ramp(0,[0,0]),stops[0]);
  assert.deepEqual(shade({...solid,no_tensor:true},style),[116,131,153]);
  assert.deepEqual(shade({...solid,alive:false},style),[137,145,158]);
});

test("WebGL2 handles unavailable contexts, reuses buffers and reads the offscreen ID at device scale", () => {
  assert.throws(() => createRenderer({getContext:()=>null}),/unavailable/);
  const calls = [];
  const gl = new Proxy({
    drawingBufferWidth:800, drawingBufferHeight:600, getProgramParameter:()=>true,
    isContextLost:()=>false, checkFramebufferStatus:()=>"FRAMEBUFFER_COMPLETE",
    readPixels(x,y,w,h,format,type,out) {
      assert.deepEqual([x,y,w,h],[240,519,1,1]); out.set([3,1,0,255]);
    },
  }, {get(target,key) {
    return target[key] ?? (key === key.toUpperCase() ? key : (...args) => {calls.push([key,...args]); return {};});
  }});
  const renderer = createRenderer({width:800,height:600,getContext:()=>gl});
  const mesh = {points:cube,faces:[cell([0,1,2]),cell([0,1]),cell([2])]};
  const state = {surface:packGeometry(mesh,style), cap:packGeometry({points:[],faces:[]},style),
    projection:projection(box,home,400,300,box),slice:plane(box,slice),wire:true,selected:0,live:true};
  renderer.draw(state);
  assert.equal(renderer.pick(state,120,40),259);
  assert.ok(calls.some(([op,key]) => op==="enable" && key==="DEPTH_TEST"));
  assert.equal(calls.filter(([op]) => op==="bufferData").length,2);
  assert.equal(calls.filter(([op]) => op==="drawElements").length,1);
  assert.equal(calls.filter(([op]) => op==="drawArrays").length,6);
  assert.equal(calls.filter(([op]) => op==="framebufferRenderbuffer").length,2);
  renderer.dispose();
});

test("2D fallback paints clipped beams, split quads and focus labels without hidden geometry", () => {
  const labels = [], fills = [], strokes = [];
  const g = {
    clearRect(){},beginPath(){},moveTo(){},lineTo(){},arc(){},closePath(){},fillRect(){},
    fill(){fills.push(this.fillStyle);},stroke(){strokes.push(this.strokeStyle);},
    save(){},restore(){},translate(){},measureText(){return {width:50};},fillText(t){labels.push(t);},
  };
  const surface = {points:cube, faces:[
    {...cell([0,1,2],1),half_quad:true}, cell([3],2), cell([0,1],3),
    cell([4,5,6,7],4), {...cell([3],5),alive:false},
  ]};
  const p = projection(box,home,400,300,box);
  const s = {surface,bbox:box,clip:slice,slice:plane(box,slice),style:{...style,highlighted:new Set([4])},
    cap:{points:[],faces:[]},live:true,wire:true,selected:1,focusElement:4};
  const layers = drawCanvas(g,s,p);
  assert.ok(layers.every(l => l.face.alive));
  assert.equal(fills.length,3);
  assert.equal(strokes.length,4);
  assert.equal(fills.at(-1),"rgb(239,45,48)");
  drawAnnotations(g,s,p);
  assert.deepEqual(labels,["EID 4","X","Y","Z"]);
  drawLegend(g,s,p.w,"black");
  assert.deepEqual(labels.slice(-2),["CFL bottlenecks · EID","1× True Scale"]);
  const count = strokes.length;
  drawCanvas(g,{...s,selected:0,wire:false},p);
  assert.equal(strokes.length-count,2);
});

test("renderer reports a link failure to the component for automatic Canvas fallback", () => {
  const gl = {
    createProgram(){return {};},createShader(){return {};},shaderSource(){},compileShader(){},attachShader(){},
    deleteShader(){},linkProgram(){},getProgramParameter(){return false;},getProgramInfoLog(){return "";},deleteProgram(){},
  };
  assert.throws(() => createRenderer({getContext:()=>gl}),/shader compilation failed/);
});
