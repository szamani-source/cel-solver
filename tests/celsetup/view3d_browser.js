// WP GT (Sia 2026-12-03): every tutorial and example opens in the GUI, and the
// small 3D view on the other tabs has the size of its geometry: across, the
// container's diameter or width (an axisymmetric case revolved, a half-meshed
// plane case mirrored), and its pixels are drawn.
//   node view3d_browser.js URL ROOT FILE...    (prints PASS/FAIL lines)
const { chromium } = require("playwright");
const [url, root, ...files] = process.argv.slice(2);
let fails = 0;
const check = (ok, msg) => { console.log((ok ? "PASS  " : "FAIL  ") + msg); if (!ok) fails++; };

(async () => {
  const b = await chromium.launch();
  const p = await b.newPage({ viewport: { width: 1400, height: 900 } });
  const errs = [];
  p.on("pageerror", (e) => errs.push(e.message));
  p.on("dialog", (d) => d.accept());
  await p.goto(url);
  await p.waitForFunction(() => typeof S !== "undefined" && S.init && document.querySelector(".stepBtn"));
  for (const f of files) {
    errs.length = 0;
    await p.click("#openBtn");
    await p.fill("#openPath", `${root}/${f}`);
    await p.click("#openGo");
    await p.waitForFunction(() => !document.getElementById("openDlg").open, null, { timeout: 20000 }).catch(() => {});
    await p.waitForFunction(() => S.geom || (S.template === "userMesh" && S.meshInfo !== "loading…"), null, { timeout: 60000 }).catch(() => {});
    await p.click(".stepBtn[data-step=material]");
    await p.waitForTimeout(400);
    const r = await p.evaluate(() => {
      v3Draw();
      const M = V3.model, g = S.geom, v = S.values.geometry || {};
      const out = { template: S.template, opened: !document.getElementById("openDlg").open, info: S.meshInfo || "" };
      if (!M || !g) return out;
      let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
      // the container and the material; a footing body may stand above the box
      for (const f of M.faces) if (f.kind !== "body") for (const [x, y, z] of f.v) {
        const h = g.wedge ? Math.hypot(x, z) : x;
        x0 = Math.min(x0, g.wedge ? -h : h); x1 = Math.max(x1, h); y0 = Math.min(y0, y); y1 = Math.max(y1, y);
      }
      out.across = x1 - x0; out.tall = y1 - y0; out.wedge = g.wedge; out.mirror = g.mirror;
      out.D = +(v.diameter ?? v.width ?? NaN); out.H = +(v.height ?? NaN);
      out.T = +(v.thickness ?? 0.02);
      const c = document.getElementById("canvas3d"), ctx = c.getContext("2d");
      const px = ctx.getImageData(0, 0, c.width, c.height).data;
      let n = 0; for (let i = 3; i < px.length; i += 4) if (px[i] > 0) n++;
      out.drawn = n / (c.width * c.height);
      out.visible = c.offsetParent !== null;
      return out;
    });
    const name = `${f} (${r.template})`;
    if (r.template === "userMesh" && !r.across) {
      // needs the Gmsh Python module for its .geo mesh
      check(r.opened && !errs.length, `${name}: opens, mesh: ${r.info || "not loaded"} ${errs.join(" | ")}`);
      continue;
    }
    check(r.opened && !errs.length && r.across > 0, `${name}: opens without errors ${errs.join(" | ")}`);
    if (!r.across) continue;
    // the container's size: an STL shell (hoppers) adds its thickness on each side
    const want = r.template === "conicalHopper" ? r.D + 2 * r.T : r.D;
    const okD = Number.isNaN(r.D) || Math.abs(r.across - want) <= 0.02 * r.D;
    const okH = Number.isNaN(r.H) || r.template === "conicalHopper" || Math.abs(r.tall - r.H) <= 0.02 * r.H;
    check(okD && okH, `${name}: 3D view ${r.across.toFixed(3)} m across (geometry ${r.D}), ` +
      `${r.tall.toFixed(3)} m tall (geometry ${Number.isNaN(r.H) ? "-" : r.H})` +
      `${r.wedge ? ", revolved" : r.mirror === 2 ? ", mirrored" : ""}`);
    check(r.visible && r.drawn > 0.01, `${name}: drawn (${(100 * r.drawn).toFixed(1)} % of the view)`);
  }
  await b.close();
  console.log(fails ? `FAILED: ${fails}` : "ALL PASS");
  process.exit(fails ? 1 : 0);
})();
