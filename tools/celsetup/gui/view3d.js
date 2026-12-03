// A small 3D view of the geometry (WP GT, Sia 2026-12-03): the container, the
// material at the start and any bodies, revolved about the axis for a wedge
// (axisymmetric) case or extruded for a plane case. Drag to rotate, wheel to
// zoom, double-click to reset. Plain canvas, no library: faces are shaded by
// their angle to a light and drawn back to front.
"use strict";

const V3 = { yaw: 0.55, pitch: 0.38, zoom: 1, drag: null, faces: null, key: "" };

// 2D outlines (x, y) of the case -> 3D faces
function v3Build(geom, user, template) {
  const parts = [];        // {pts, closed, kind}
  const wedge = !!(geom && geom.wedge);
  const mirror = geom && geom.mirror === 2;
  if (geom && geom.fill) parts.push({ pts: geom.fill, closed: true, kind: "fill" });
  // STL bodies: the wall of a silo or hopper, or a body in the material (a footing)
  const bodies = template === "box";
  if (geom) for (const s of geom.solids || []) parts.push({ pts: s, closed: true, kind: bodies ? "body" : "solid" });
  // the domain outline, unless STL walls already form the container
  if (geom && geom.wall && (bodies || !(geom.solids || []).length)) parts.push({ pts: geom.wall, closed: false, kind: "wall" });
  else if (user) {
    const [[x0, y0], [x1, y1]] = user.box;
    parts.push({ pts: [[x0, y1], [x0, y0], [x1, y0], [x1, y1]], closed: false, kind: "wall" });
  }
  if (!parts.length) return null;
  let lo = [Infinity, Infinity], hi = [-Infinity, -Infinity];
  for (const p of parts) for (const [x, y] of p.pts) {
    lo = [Math.min(lo[0], x), Math.min(lo[1], y)]; hi = [Math.max(hi[0], x), Math.max(hi[1], y)];
  }
  const faces = [];
  const segs = (p) => {
    const n = p.pts.length, out = [];
    for (let i = 0; i < n - (p.closed ? 0 : 1); i++) out.push([p.pts[i], p.pts[(i + 1) % n]]);
    return out;
  };
  if (wedge) {
    // three quarters of the way round: the cut shows the material inside
    const N = 36, SWEEP = 1.5 * Math.PI;
    for (const p of parts) for (const [a, b] of segs(p)) {
      if (Math.abs(a[0]) < 1e-9 && Math.abs(b[0]) < 1e-9) continue;     // on the axis
      for (let j = 0; j < N; j++) {
        const t0 = (SWEEP * j) / N, t1 = (SWEEP * (j + 1)) / N;
        const R = (q, t) => [q[0] * Math.cos(t), q[1], q[0] * Math.sin(t)];
        faces.push({ v: [R(a, t0), R(b, t0), R(b, t1), R(a, t1)], kind: p.kind });
      }
    }
    for (const p of parts) if (p.closed) {
      for (const t of [0, SWEEP]) for (const tri of fan(p.pts)) {
        faces.push({ v: tri.map(([x, y]) => [x * Math.cos(t), y, x * Math.sin(t)]), kind: p.kind });
      }
    }
    const r = Math.max(Math.abs(lo[0]), Math.abs(hi[0]));
    lo = [-r, lo[1]]; hi = [r, hi[1]];
  } else {
    const sides = [parts];
    if (mirror) {
      sides.push(parts.map((p) => ({ ...p, pts: p.pts.map(([x, y]) => [-x, y]) })));
      lo = [Math.min(lo[0], -hi[0]), lo[1]]; hi = [Math.max(hi[0], -lo[0]), hi[1]];
    }
    const D = 0.45 * Math.max(hi[0] - lo[0], hi[1] - lo[1]), z0 = -D / 2, z1 = D / 2;
    for (const ps of sides) for (const p of ps) {
      for (const [a, b] of segs(p)) {
        faces.push({ v: [[a[0], a[1], z0], [b[0], b[1], z0], [b[0], b[1], z1], [a[0], a[1], z1]], kind: p.kind });
      }
      if (p.closed) for (const z of [z0, z1]) for (const tri of fan(p.pts)) {
        faces.push({ v: tri.map(([x, y]) => [x, y, z]), kind: p.kind });
      }
    }
  }
  const c = [(lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, 0];
  const size = Math.max(hi[0] - lo[0], hi[1] - lo[1], 1e-9);
  return { faces, c, size };
}

// a closed outline as triangles from its centre (the outlines here are star-shaped
// about it), so each piece sorts by its own depth
function fan(pts) {
  const c = pts.reduce((a, p) => [a[0] + p[0] / pts.length, a[1] + p[1] / pts.length], [0, 0]);
  return pts.map((p, i) => [c, p, pts[(i + 1) % pts.length]]);
}

const V3COL = {
  light: { fill: [205, 150, 70], solid: [120, 120, 128], body: [110, 112, 120], wall: [150, 140, 142], wallA: 0.28, solidA: 0.32, edge: "rgba(80,60,60,.25)", bg: "#ffffff" },
  dark: { fill: [214, 165, 85], solid: [150, 150, 160], body: [150, 152, 162], wall: [160, 150, 152], wallA: 0.22, solidA: 0.3, edge: "rgba(255,230,230,.14)", bg: "#1b1617" },
};

function v3Draw() {
  const c = document.getElementById("canvas3d");
  if (!c || c.offsetParent === null) return;
  const key = JSON.stringify([S.template, S.geom && [S.geom.fill, S.geom.solids, S.geom.wall, S.geom.wedge, S.geom.mirror],
    S.user && S.user.box]);
  if (key !== V3.key) { V3.key = key; V3.model = v3Build(S.geom, S.user, S.template); }
  const dpr = window.devicePixelRatio || 1, w = c.clientWidth, h = c.clientHeight;
  if (c.width !== w * dpr || c.height !== h * dpr) { c.width = w * dpr; c.height = h * dpr; }
  const g = c.getContext("2d");
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.clearRect(0, 0, w, h);
  const M = V3.model;
  if (!M) return;
  const pal = matchMedia("(prefers-color-scheme: dark)").matches ? V3COL.dark : V3COL.light;
  const cy = Math.cos(V3.yaw), sy = Math.sin(V3.yaw), cp = Math.cos(V3.pitch), sp = Math.sin(V3.pitch);
  const rot = ([x, y, z]) => {
    x -= M.c[0]; y -= M.c[1]; z -= M.c[2];
    const x1 = cy * x + sy * z, z1 = -sy * x + cy * z;
    return [x1, cp * y + sp * z1, -sp * y + cp * z1];
  };
  const dist = 2.6 * M.size, scale = 0.8 * Math.min(w, h) / M.size * V3.zoom;
  const proj = ([x, y, z]) => {
    const k = dist / (dist + z);
    return [w / 2 + x * k * scale, h / 2 - y * k * scale];
  };
  const L = [0.35, 0.75, -0.55], ln = Math.hypot(...L);
  const drawn = M.faces.map((f) => {
    const r = f.v.map(rot);
    let n = [0, 0, 0];
    for (let i = 0; i < r.length; i++) {          // Newell normal
      const a = r[i], b = r[(i + 1) % r.length];
      n = [n[0] + (a[1] - b[1]) * (a[2] + b[2]), n[1] + (a[2] - b[2]) * (a[0] + b[0]), n[2] + (a[0] - b[0]) * (a[1] + b[1])];
    }
    const nn = Math.hypot(...n) || 1;
    const shade = Math.abs((n[0] * L[0] + n[1] * L[1] + n[2] * L[2]) / (nn * ln));
    const depth = r.reduce((s, p) => s + p[2], 0) / r.length;
    return { p: r.map(proj), depth, shade, kind: f.kind };
  });
  // the container's far side, then the material, then its near side (see-through)
  const box = (f) => f.kind === "wall" || f.kind === "solid";
  const order = (a, b) => b.depth - a.depth;
  const back = drawn.filter((f) => box(f) && f.depth >= 0).sort(order);
  const mid = drawn.filter((f) => !box(f)).sort(order);
  const front = drawn.filter((f) => box(f) && f.depth < 0).sort(order);
  drawn.length = 0; drawn.push(...back, ...mid, ...front);
  g.lineWidth = 0.6;
  for (const f of drawn) {
    const col = pal[f.kind], k = 0.55 + 0.45 * f.shade;
    g.beginPath();
    g.moveTo(f.p[0][0], f.p[0][1]);
    for (let i = 1; i < f.p.length; i++) g.lineTo(f.p[i][0], f.p[i][1]);
    g.closePath();
    const a = f.kind === "wall" ? pal.wallA : f.kind === "solid" ? pal.solidA : 1;
    g.fillStyle = `rgba(${Math.round(col[0] * k)},${Math.round(col[1] * k)},${Math.round(col[2] * k)},${a})`;
    g.fill();
    if (f.kind !== "fill") { g.strokeStyle = pal.edge; g.stroke(); }
    else { g.strokeStyle = g.fillStyle; g.stroke(); }     // no hairline gaps between pieces
  }
}

function v3Init() {
  const c = document.getElementById("canvas3d");
  if (!c) return;
  c.addEventListener("mousedown", (ev) => { V3.drag = [ev.clientX, ev.clientY]; c.style.cursor = "grabbing"; });
  window.addEventListener("mouseup", () => { V3.drag = null; c.style.cursor = "grab"; });
  window.addEventListener("mousemove", (ev) => {
    if (!V3.drag) return;
    V3.yaw += (ev.clientX - V3.drag[0]) * 0.01;
    V3.pitch = Math.max(-1.5, Math.min(1.5, V3.pitch + (ev.clientY - V3.drag[1]) * 0.01));
    V3.drag = [ev.clientX, ev.clientY];
    v3Draw();
  });
  c.addEventListener("wheel", (ev) => {
    ev.preventDefault();
    V3.zoom = Math.max(0.2, Math.min(12, V3.zoom * Math.exp(-ev.deltaY * 0.0015)));
    v3Draw();
  }, { passive: false });
  c.addEventListener("dblclick", () => { V3.yaw = 0.55; V3.pitch = 0.38; V3.zoom = 1; v3Draw(); });
  new ResizeObserver(() => v3Draw()).observe(c);
}
