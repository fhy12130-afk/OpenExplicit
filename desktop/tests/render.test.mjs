import assert from "node:assert/strict";
import test from "node:test";
import {createElement as h} from "react";
import {renderToStaticMarkup} from "react-dom/server";
import {createServer} from "vite";

// Use the production TSX modules with a non-listening Vite transform pipeline.
// These tests deliberately require neither a WebView nor a Tauri host.
test("rendered workbench exposes DOE and curve comparison, distinguishes physical and modal previews", async () => {
  const vite = await createServer({
    server: {middlewareMode: true, hmr: false, ws: false, watch: null},
    optimizeDeps: {noDiscovery: true},
  });
  try {
    const {default: App} = await vite.ssrLoadModule("/src/App.tsx");
    const html = renderToStaticMarkup(h(App));
    assert.match(html, /曲线对账/);
    assert.match(html, /DOE 扫描/);
    assert.match(html, /模板工作室/);
    assert.match(html, /OpenExplicit<span class="mono">3\.0<\/span>/);
    const {default: Studio} = await vite.ssrLoadModule("/src/components/TemplateStudioModal.tsx");
    const {Locale} = await vite.ssrLoadModule("/src/locale.ts");
    const studio = renderToStaticMarkup(h(Locale.Provider, {value: "en"}, h(Studio)));
    assert.match(studio, /Template Studio/);
    assert.match(studio, /TNT mass/);
    assert.doesNotMatch(studio, /Shortening/);
    assert.match(studio, /\*LOAD_BLAST_ENHANCED/);
    assert.match(studio, /Metal FP32/);
    assert.match(studio, /Download deck/);
    const {MeshCanvas} = await vite.ssrLoadModule("/src/components/VtuCanvas3D.tsx");
    const frame = {points: [[0,0,0]], faces: [{alive: true, values: [0,0,0]}],
      ranges: [[0,1],[0,1],[0,1]], point_count: 1, cell_count: 1, face_count: 1, sampled_count: 1};
    const physical = renderToStaticMarkup(h(MeshCanvas, {lang: "en", frame}));
    assert.match(physical, /True 1× Scale/);
    assert.match(physical, /von Mises/);
    for (const tool of ["WebGL2","2D","Home","ISO","XY","XZ","YZ","Clip position","Invert","Export PNG 2×","Export PNG 4×"]) {
      assert.ok(physical.includes(tool),tool);
    }
    assert.match(physical, /aria-label="Min"/);
    assert.match(physical, /aria-label="Max"/);
    const mode = renderToStaticMarkup(h(MeshCanvas, {lang: "en", frame: {...frame, mode_reference: frame.points}}));
    assert.match(mode, /Normalized Eigenmode · Visual Scale/);
    assert.doesNotMatch(mode, /1×|von Mises/);
  } finally {
    await vite.close();
  }
});
