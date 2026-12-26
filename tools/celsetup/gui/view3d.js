// Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
// A small 3D view of the case (WP GT, Sia 2026-12-03): the meshed domain (a
// wedge or a one-cell plane slab, cells coloured by the material at the start)
// inside the whole device, ghosted (revolved all round for an axisymmetric
// case, mirrored for a half-meshed plane case). Drag to rotate, wheel to
// zoom, right or shift drag to move, double-click to reset. Plain canvas, no library: faces are shaded by
// their angle to a light and drawn back to front.
"use strict";

const V3 = { yaw: 0.55, pitch: 0.38, zoom: 1, pan: [0, 0], drag: null, faces: null, key: "" };

// The computed domain as it is meshed (a wedge at its real angle, a plane mesh
// at its real thickness, cells coloured by the material at the start) inside
// the whole device, ghosted: revolved all the way round for a wedge case,
// mirrored for a half-meshed plane case. Before the mesh is ready, the
// material outline stands in for the cells.
function v3Build(geom, user, template, mesh) {
  const wedge = !!((mesh && mesh.wedge) || (user && user.wedge) || (geom && geom.wedge));
  const mirror = geom && geom.mirror === 2;
  const ghost = [], domain = [];       // outlines {pts, closed, kind}
  const bodies = template === "box";   // STL in a box: bodies in the material, not walls
  if (geom) for (const s of geom.solids || []) (bodies ? domain : ghost).push({ pts: s, closed: true, kind: bodies ? "body" : "solid" });
  if (geom && geom.wall && (bodies || !(geom.solids || []).length)) ghost.push({ pts: v3Simplify(geom.wall), closed: false, kind: "wall" });
  else if (user && !(geom && (geom.solids || []).length)) {
    const [[x0, y0], [x1, y1]] = user.box;
    ghost.push({ pts: [[x0, y1], [x0, y0], [x1, y0], [x1, y1]], closed: false, kind: "wall" });
  }
  // the cells: the mesh preview, else the user's mesh, else the material outline
  let cells = null;
  if (mesh && mesh.polys) cells = { polys: mesh.polys, alpha: mesh.alpha, thick: mesh.thick };
  else if (user && user.polys) {
    const f = geom && geom.fill;
    const inFill = (q) => {
      if (!f) return 0;
      const c = q.reduce((a, p) => [a[0] + p[0] / q.length, a[1] + p[1] / q.length], [0, 0]);
      return c[0] >= f[0][0] && c[0] <= f[2][0] && c[1] >= f[0][1] && c[1] <= f[2][1] ? 1 : 0;
    };
    cells = { polys: user.polys, alpha: user.polys.map(inFill), thick: user.thick };
  } else if (geom && geom.fill) cells = { polys: [geom.fill], alpha: [1], thick: null, outline: true };
  const all = [...ghost, ...domain].flatMap((p) => p.pts).concat(cells ? cells.polys.flat() : []);
  if (!all.length) return null;
  let lo = [Infinity, Infinity], hi = [-Infinity, -Infinity];
  for (const [x, y] of all) { lo = [Math.min(lo[0], x), Math.min(lo[1], y)]; hi = [Math.max(hi[0], x), Math.max(hi[1], y)]; }
  const size0 = Math.max(hi[0] - lo[0], hi[1] - lo[1], 1e-9);
  const faces = [];
  const segs = (p) => {
    const n = p.pts.length, out = [];
    for (let i = 0; i < n - (p.closed ? 0 : 1); i++) out.push([p.pts[i], p.pts[(i + 1) % n]]);
    return out;
  };
  // the cells' outer edges: an edge of one cell only
  const rim = (polys) => {
    const key = (a) => `${a[0].toFixed(7)},${a[1].toFixed(7)}`, seen = new Map();
    for (const q of polys) for (let i = 0; i < q.length; i++) {
      const a = q[i], b = q[(i + 1) % q.length], k = [key(a), key(b)].sort().join("|");
      seen.set(k, seen.has(k) ? null : [a, b]);
    }
    return [...seen.values()].filter(Boolean);
  };
  if (wedge) {
    const N = 48, R = (q, t) => [q[0] * Math.cos(t), q[1], q[0] * Math.sin(t)];
    for (const p of ghost) {
      for (const [a, b] of segs(p)) {
        if (Math.abs(a[0]) < 1e-9 && Math.abs(b[0]) < 1e-9) continue;     // on the axis
        for (let j = 0; j < N; j++) {
          const t0 = (2 * Math.PI * j) / N, t1 = (2 * Math.PI * (j + 1)) / N;
          faces.push({ v: [R(a, t0), R(b, t0), R(b, t1), R(a, t1)], kind: p.kind });
        }
      }
      // outline: the profile every 45 degrees and a ring at each corner
      for (let j = 0; j < 8; j++) for (const [a, b] of segs(p)) faces.push({ v: [R(a, j * Math.PI / 4), R(b, j * Math.PI / 4)], kind: "line" });
      for (const q of corners(p)) if (q[0] > 1e-9) for (let j = 0; j < N; j++) {
        faces.push({ v: [R(q, (2 * Math.PI * j) / N), R(q, (2 * Math.PI * (j + 1)) / N)], kind: "line" });
      }
    }
    if (cells) {
      const half = 0.5 * ((cells.thick || (geom && geom.wedgeAngle) || 5) * Math.PI) / 180;
      cells.polys.forEach((q, i) => {
        const pieces = cells.outline ? fan(q) : [q];
        for (const t of [-half, half]) for (const piece of pieces) {
          faces.push({ v: piece.map((p) => R(p, t)), kind: "cell", a: cells.alpha[i], edge: !cells.outline });
        }
      });
      for (const [a, b] of rim(cells.polys)) {
        if (Math.abs(a[0]) < 1e-9 && Math.abs(b[0]) < 1e-9) continue;
        faces.push({ v: [R(a, -half), R(b, -half), R(b, half), R(a, half)], kind: "cell", a: 0.5, rim: true });
      }
    }
    for (const p of domain) for (const [a, b] of segs(p)) {
      for (let j = 0; j < N; j++) {
        const t0 = (2 * Math.PI * j) / N, t1 = (2 * Math.PI * (j + 1)) / N;
        faces.push({ v: [R(a, t0), R(b, t0), R(b, t1), R(a, t1)], kind: p.kind });
      }
    }
    const r = Math.max(Math.abs(lo[0]), Math.abs(hi[0]));
    lo = [-r, lo[1]]; hi = [r, hi[1]];
  } else {
    const flip = (p) => ({ ...p, pts: p.pts.map(([x, y]) => [-x, y]) });
    const sides = (ps) => (mirror ? [...ps, ...ps.map(flip)] : ps);
    if (mirror) { lo = [Math.min(lo[0], -hi[0]), lo[1]]; hi = [Math.max(hi[0], -lo[0]), hi[1]]; }
    const D = 0.45 * Math.max(hi[0] - lo[0], hi[1] - lo[1]);
    const slab = (p, z0, z1, caps) => {
      for (const [a, b] of segs(p)) faces.push({ v: [[a[0], a[1], z0], [b[0], b[1], z0], [b[0], b[1], z1], [a[0], a[1], z1]], kind: p.kind });
      if (caps && p.closed) for (const z of [z0, z1]) for (const tri of fan(p.pts)) faces.push({ v: tri.map(([x, y]) => [x, y, z]), kind: p.kind });
    };
    // the device: its walls without end caps (a shell's section is not star-shaped),
    // outlined at both ends and along each corner
    for (const p of sides(ghost)) {
      slab(p, -D / 2, D / 2, false);
      for (const z of [-D / 2, D / 2]) for (const [a, b] of segs(p)) faces.push({ v: [[a[0], a[1], z], [b[0], b[1], z]], kind: "line" });
      for (const q of corners(p)) faces.push({ v: [[q[0], q[1], -D / 2], [q[0], q[1], D / 2]], kind: "line" });
    }
    for (const p of domain) slab(p, -D / 2, D / 2, true);
    if (cells) {
      // the real one-cell thickness, but never thinner than 1 % of the view
      const t = Math.max(cells.thick || 0, 0.01 * size0) / 2;
      cells.polys.forEach((q, i) => {
        const pieces = cells.outline ? fan(q) : [q];
        for (const z of [-t, t]) for (const piece of pieces) {
          faces.push({ v: piece.map(([x, y]) => [x, y, z]), kind: "cell", a: cells.alpha[i], edge: !cells.outline });
        }
      });
      for (const [a, b] of rim(cells.polys)) faces.push({ v: [[a[0], a[1], -t], [b[0], b[1], -t], [b[0], b[1], t], [a[0], a[1], t]], kind: "cell", a: 0.5, rim: true });
    }
  }
  const c = [(lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, 0];
  const size = Math.max(hi[0] - lo[0], hi[1] - lo[1], 1e-9);
  let cell = 0;                         // typical cell size, for the cell lines
  if (cells && !cells.outline && cells.polys.length) {
    const area = (q) => Math.abs(q.reduce((s, p, i) => { const n = q[(i + 1) % q.length]; return s + p[0] * n[1] - n[0] * p[1]; }, 0)) / 2;
    const A = cells.polys.map(area).sort((a, b) => a - b);
    cell = Math.sqrt(A[Math.floor(A.length / 2)]);
  }
  return { faces, c, size, wedge, cell };
}

// the corners of an outline (where it turns by more than 20 degrees) and its ends
function corners(p) {
  const q = p.pts, n = q.length, out = [];
  for (let i = 0; i < n; i++) {
    if (!p.closed && (i === 0 || i === n - 1)) { out.push(q[i]); continue; }
    const a = q[(i - 1 + n) % n], b = q[i], c = q[(i + 1) % n];
    const u = [b[0] - a[0], b[1] - a[1]], v = [c[0] - b[0], c[1] - b[1]];
    const cos = (u[0] * v[0] + u[1] * v[1]) / ((Math.hypot(...u) * Math.hypot(...v)) || 1e-300);
    if (cos < Math.cos(Math.PI / 9)) out.push(b);
  }
  return out;
}

// a wall line with its straight runs merged (the drawing needs the corners only)
function v3Simplify(pts) {
  if (pts.length < 4) return pts;
  let lo = [Infinity, Infinity], hi = [-Infinity, -Infinity];
  for (const [x, y] of pts) { lo = [Math.min(lo[0], x), Math.min(lo[1], y)]; hi = [Math.max(hi[0], x), Math.max(hi[1], y)]; }
  const tol = 2e-3 * Math.max(hi[0] - lo[0], hi[1] - lo[1]);
  const out = [pts[0]];
  for (let i = 1; i < pts.length - 1; i++) {
    const a = out[out.length - 1], b = pts[i + 1], p = pts[i];
    const L = Math.hypot(b[0] - a[0], b[1] - a[1]) || 1e-300;
    const d = Math.abs((b[0] - a[0]) * (a[1] - p[1]) - (a[0] - p[0]) * (b[1] - a[1])) / L;
    if (d > tol) out.push(p);
  }
  out.push(pts[pts.length - 1]);
  return out;
}

// a closed outline as triangles from its centre (the outlines here are star-shaped
// about it), so each piece sorts by its own depth
function fan(pts) {
  const c = pts.reduce((a, p) => [a[0] + p[0] / pts.length, a[1] + p[1] / pts.length], [0, 0]);
  return pts.map((p, i) => [c, p, pts[(i + 1) % pts.length]]);
}

const V3COL = {
  light: { fill: [205, 150, 70], void: [232, 226, 226], solid: [120, 120, 128], body: [110, 112, 120], wall: [150, 140, 142], wallA: 0.16, solidA: 0.14, edge: "rgba(80,60,60,.18)", cellEdge: "rgba(70,45,30,.45)", line: "rgba(110,80,84,.55)", bg: "#ffffff" },
  dark: { fill: [214, 165, 85], void: [70, 62, 64], solid: [150, 150, 160], body: [150, 152, 162], wall: [160, 150, 152], wallA: 0.14, solidA: 0.13, edge: "rgba(255,230,230,.12)", cellEdge: "rgba(20,10,5,.5)", line: "rgba(230,200,204,.45)", bg: "#1b1617" },
};

function v3Draw() {
  const c = document.getElementById("canvas3d");
  if (!c || c.offsetParent === null) return;
  const key = JSON.stringify([S.template, S.geom && [S.geom.fill, S.geom.solids, S.geom.wall, S.geom.wedge, S.geom.mirror],
    S.user && S.user.box]);
  if (key !== V3.key || V3.mesh !== S.mesh || V3.user !== S.user) {
    V3.key = key; V3.mesh = S.mesh; V3.user = S.user;
    V3.model = v3Build(S.geom, S.user, S.template, S.mesh);
  }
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
    return [w / 2 + V3.pan[0] + x * k * scale, h / 2 + V3.pan[1] - y * k * scale];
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
    return { p: r.map(proj), depth, shade, kind: f.kind, a: f.a, edge: f.edge, rim: f.rim };
  });
  // the device's far side, then the meshed domain, then its near side (see-through)
  const box = (f) => f.kind === "wall" || f.kind === "solid" || f.kind === "line";
  const order = (a, b) => b.depth - a.depth;
  const back = drawn.filter((f) => box(f) && f.depth >= 0).sort(order);
  const mid = drawn.filter((f) => !box(f)).sort(order);
  const front = drawn.filter((f) => box(f) && f.depth < 0).sort(order);
  drawn.length = 0; drawn.push(...back, ...mid, ...front);
  g.lineWidth = 0.6;
  // cell lines only when the cells are big enough on screen to tell them apart
  const cellLines = M.cell * scale > 2.5;
  for (const f of drawn) {
    if (f.kind === "line") {
      g.beginPath(); g.moveTo(f.p[0][0], f.p[0][1]); g.lineTo(f.p[1][0], f.p[1][1]);
      g.strokeStyle = pal.line; g.lineWidth = 0.8; g.stroke(); g.lineWidth = 0.6;
      continue;
    }
    const k = 0.55 + 0.45 * f.shade;
    let col = pal[f.kind];
    if (f.kind === "cell") {
      const a = Math.max(0, Math.min(1, f.a));
      col = pal.void.map((v, i) => v + a * (pal.fill[i] - v));
    }
    g.beginPath();
    g.moveTo(f.p[0][0], f.p[0][1]);
    for (let i = 1; i < f.p.length; i++) g.lineTo(f.p[i][0], f.p[i][1]);
    g.closePath();
    const a = f.kind === "wall" ? pal.wallA : f.kind === "solid" ? pal.solidA : 1;
    g.fillStyle = `rgba(${Math.round(col[0] * k)},${Math.round(col[1] * k)},${Math.round(col[2] * k)},${a})`;
    g.fill();
    if (f.kind === "cell") {
      g.strokeStyle = f.edge && cellLines ? pal.cellEdge : g.fillStyle;   // no hairline gaps
      g.lineWidth = f.edge && cellLines ? 0.4 : 0.6;
      g.stroke();
      g.lineWidth = 0.6;
    } else if (f.kind === "body") { g.strokeStyle = pal.edge; g.stroke(); }
  }
}

function v3Init() {
  const c = document.getElementById("canvas3d");
  if (!c) return;
  // left drag rotates; right or shift drag moves the view
  c.addEventListener("contextmenu", (ev) => ev.preventDefault());
  c.addEventListener("mousedown", (ev) => {
    V3.drag = [ev.clientX, ev.clientY]; V3.panning = ev.button === 2 || ev.shiftKey; c.style.cursor = "grabbing";
  });
  window.addEventListener("mouseup", () => { V3.drag = null; c.style.cursor = "grab"; });
  window.addEventListener("mousemove", (ev) => {
    if (!V3.drag) return;
    if (V3.panning) {
      V3.pan = [V3.pan[0] + ev.clientX - V3.drag[0], V3.pan[1] + ev.clientY - V3.drag[1]];
      V3.drag = [ev.clientX, ev.clientY];
      v3Draw();
      return;
    }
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
  c.addEventListener("dblclick", () => { V3.yaw = 0.55; V3.pitch = 0.38; V3.zoom = 1; V3.pan = [0, 0]; v3Draw(); });
  new ResizeObserver(() => v3Draw()).observe(c);
}
