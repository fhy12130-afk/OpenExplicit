import { decodePick, STRIDE, type Packed, type Projection, type Plane } from "./webgl3d.ts";

const vertex = `#version 300 es
layout(location=0) in vec3 position;
layout(location=1) in vec3 normal;
layout(location=2) in vec3 rgb;
layout(location=3) in float token;
layout(location=4) in float flags;
uniform vec3 center, rightAxis, upAxis, nearAxis;
uniform vec4 screen;
uniform float depthScale, pointSize;
uniform int axis;
uniform float signClip, cut;
flat out int id, bits;
out vec3 color;
out float clipDistance;
void main() {
  bits = int(flags);
  id = int(token);
  vec3 p = position - center;
  vec2 xy = vec2(dot(p,rightAxis), dot(p,upAxis)) * screen.xy + screen.zw;
  float z = -dot(p,nearAxis) * depthScale;
  // Reserve the front of the depth range for pinned CFL cells. Keep depth
  // ordering within that set and use precisely the same rule when picking.
  bool priority = (bits & 4) != 0;
  gl_Position = vec4(xy, priority ? -0.8 + 0.1*z : 0.65*z, 1.0);
  gl_PointSize = pointSize;
  clipDistance = signClip * (position[axis] - cut);
  // Two-sided diffuse lighting; beams and masses have no surface normal.
  vec3 light = normalize(nearAxis + 0.35*upAxis - 0.25*rightAxis);
  float diffuse = priority || length(normal)==0.0 ? 1.0 : 0.62 + 0.38*abs(dot(normal,light));
  color = rgb * diffuse;
}`;

const fragment = `#version 300 es
precision highp float;
precision highp int;
uniform bool live, picking, wire, point;
uniform int selected;
flat in int id, bits;
in vec3 color;
in float clipDistance;
out vec4 outColor;
void main() {
  if (clipDistance > 0.0 || (live ? (bits & 1)==0 : (bits & 2)!=0)) discard;
  if (point && distance(gl_PointCoord, vec2(0.5)) > 0.5) discard;
  if (picking) {
    outColor = vec4(float(id & 255), float((id >> 8) & 255), float((id >> 16) & 255), 255.0) / 255.0;
  } else {
    vec3 shade = wire ? ((bits & 4) != 0 ? vec3(0.6,0.0,0.0) : vec3(0.10,0.19,0.28)) : color;
    if (selected == id && (bits & 4) == 0) shade = mix(shade,vec3(1.0,0.98,0.71),0.52);
    outColor = vec4(shade, 1.0);
  }
}`;

function compile(gl: WebGL2RenderingContext) {
  const program = gl.createProgram()!;
  for (const [type, source] of [[gl.VERTEX_SHADER, vertex], [gl.FRAGMENT_SHADER, fragment]] as const) {
    const shader = gl.createShader(type)!;
    gl.shaderSource(shader, source);
    gl.compileShader(shader);
    gl.attachShader(program, shader);
    gl.deleteShader(shader);
  }
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
    const reason = gl.getProgramInfoLog(program);
    gl.deleteProgram(program);
    throw new Error(reason || "WebGL2 shader compilation failed");
  }
  return program;
}

export interface RenderState {
  surface: Packed; cap: Packed; projection: Projection; slice: Plane;
  live: boolean; wire: boolean; selected: number;
}

export function createRenderer(canvas: HTMLCanvasElement) {
  const context = canvas.getContext("webgl2", {alpha: true, antialias: true, depth: true});
  if (!context) throw new Error("WebGL2 unavailable");
  const gl = context;
  const program = compile(gl);
  gl.useProgram(program);
  gl.enable(gl.DEPTH_TEST);
  gl.depthFunc(gl.LEQUAL);
  gl.disable(gl.DITHER); // exact 24-bit pick colors
  gl.clearColor(0,0,0,0);
  const location = (name: string) => gl.getUniformLocation(program, name);
  const uniforms = {
    center: location("center"), right: location("rightAxis"), up: location("upAxis"), near: location("nearAxis"),
    depth: location("depthScale"), screen: location("screen"), size: location("pointSize"),
    axis: location("axis"), sign: location("signClip"), cut: location("cut"),
    live: location("live"), picking: location("picking"), selected: location("selected"),
    point: location("point"), wire: location("wire"),
  };

  // Keep the surface resident when only the camera or section changes.
  function batch() {
    const vao = gl.createVertexArray(), vbo = gl.createBuffer(), ebo = gl.createBuffer();
    gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, vbo);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, ebo);
    [0,3,6,9,10].forEach((offset,index) => {
      gl.enableVertexAttribArray(index);
      gl.vertexAttribPointer(index, index < 3 ? 3 : 1, gl.FLOAT, false, STRIDE*4, offset*4);
    });
    let last: Packed | undefined;
    return {
      draw(mesh: Packed, overlay: boolean) {
        if (!mesh.vertices.length) return;
        gl.bindVertexArray(vao);
        if (last !== mesh) {
          gl.bindBuffer(gl.ARRAY_BUFFER, vbo);
          gl.bufferData(gl.ARRAY_BUFFER, mesh.vertices, gl.DYNAMIC_DRAW);
          gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, mesh.wire, gl.DYNAMIC_DRAW);
          last = mesh;
        }
        const {triangles, lines, masses} = mesh;
        gl.uniform1i(uniforms.point, 0);
        gl.uniform1i(uniforms.wire, 0);
        if (triangles) {
          if (overlay) { gl.enable(gl.POLYGON_OFFSET_FILL); gl.polygonOffset(1,1); }
          gl.drawArrays(gl.TRIANGLES, 0, triangles);
          if (overlay) {
            gl.disable(gl.POLYGON_OFFSET_FILL);
            gl.uniform1i(uniforms.wire, 1);
            gl.drawElements(gl.LINES, mesh.wire.length, gl.UNSIGNED_INT, 0);
            gl.uniform1i(uniforms.wire, 0);
          }
        }
        if (lines) gl.drawArrays(gl.LINES, triangles, lines);
        if (masses) {
          gl.uniform1i(uniforms.point, 1);
          gl.drawArrays(gl.POINTS, triangles+lines, masses);
        }
      },
      dispose() {
        gl.deleteVertexArray(vao);
        gl.deleteBuffer(vbo);
        gl.deleteBuffer(ebo);
      },
    };
  }
  const surface = batch(), cap = batch();
  const fbo = gl.createFramebuffer(), color = gl.createRenderbuffer(), depth = gl.createRenderbuffer();
  let fw = 0, fh = 0;
  function draw(state: RenderState, picking = false) {
    const {projection: p, slice} = state;
    const w = gl.drawingBufferWidth, h = gl.drawingBufferHeight;
    if (gl.isContextLost() || w !== canvas.width || h !== canvas.height) throw new Error("WebGL2 buffer unavailable");
    gl.bindFramebuffer(gl.FRAMEBUFFER, picking ? fbo : null);
    if (picking && (fw !== w || fh !== h)) {
      for (const [buffer, format, attachment] of [[color, gl.RGBA8, gl.COLOR_ATTACHMENT0],
        [depth, gl.DEPTH_COMPONENT24, gl.DEPTH_ATTACHMENT]] as const) {
        gl.bindRenderbuffer(gl.RENDERBUFFER, buffer);
        gl.renderbufferStorage(gl.RENDERBUFFER, format, w, h);
        gl.framebufferRenderbuffer(gl.FRAMEBUFFER, attachment, gl.RENDERBUFFER, buffer);
      }
      if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE) throw new Error("Picking FBO unavailable");
      fw = w; fh = h;
    }
    gl.viewport(0,0,w,h);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    // Both batches use a common floating origin to preserve small deformations
    // at large engineering datums. The physical transform remains exactly 1x.
    const origin = state.surface.origin;
    gl.uniform3fv(uniforms.center, p.center.map((v,i) => v-origin[i]));
    gl.uniform3fv(uniforms.right, p.right);
    gl.uniform3fv(uniforms.up, p.up);
    gl.uniform3fv(uniforms.near, p.near);
    gl.uniform4f(uniforms.screen, 2*p.scale/p.w, 2*p.scale/p.h, 2*p.offsetX/p.w-1, 1-2*p.offsetY/p.h);
    gl.uniform1f(uniforms.depth, 1/p.depth);
    gl.uniform1f(uniforms.size, 7*w/p.w);
    gl.uniform1i(uniforms.axis, slice.axis);
    gl.uniform1f(uniforms.sign, slice.sign);
    gl.uniform1f(uniforms.cut, slice.cut-origin[slice.axis]);
    gl.uniform1i(uniforms.live, +state.live);
    gl.uniform1i(uniforms.picking, +picking);
    gl.uniform1i(uniforms.selected, state.selected);
    surface.draw(state.surface, state.wire && !picking);
    cap.draw(state.cap, state.wire && !picking);
  }
  return {
    draw,
    pick(state: RenderState, x: number, y: number) {
      draw(state, true);
      const pixel = new Uint8Array(4);
      gl.readPixels(Math.floor(x * fw/state.projection.w), fh-1-Math.floor(y * fh/state.projection.h),
        1,1,gl.RGBA,gl.UNSIGNED_BYTE,pixel);
      gl.bindFramebuffer(gl.FRAMEBUFFER, null);
      return decodePick(pixel);
    },
    dispose() {
      surface.dispose(); cap.dispose();
      gl.deleteFramebuffer(fbo);
      gl.deleteRenderbuffer(color);
      gl.deleteRenderbuffer(depth);
      gl.deleteProgram(program);
    },
  };
}
