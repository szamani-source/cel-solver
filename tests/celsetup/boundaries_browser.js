// Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
// WP UI.6: the boundaries panel: gas and heat per patch, in a headless browser.
//   node tests/celsetup/boundaries_browser.js http://127.0.0.1:PORT WORKDIR
const { chromium } = require("playwright");
const url = process.argv[2], work = process.argv[3];
const fails = [];
function check(ok, msg) { console.log((ok ? "PASS  " : "FAIL  ") + msg); if (!ok) fails.push(msg); }

(async () => {
  const b = await chromium.launch();
  const p = await b.newPage({ viewport: { width: 1400, height: 900 } });
  const errs = [];
  p.on("pageerror", (e) => errs.push(e.message));
  await p.goto(url);
  await p.waitForFunction(() => typeof S !== "undefined" && S.init && document.querySelector(".stepBtn"));
  await p.evaluate(() => openYaml({ example: "hotWheatSilo.yaml" }));
  await p.waitForFunction(() => S.template === "flatBottom" && S.geom);
  await p.click(".stepBtn[data-step=walls]");
  const rows = await p.$$eval("#bndSet .field.bnd", (f) => f.map((x) => x.dataset.patch));
  check(rows.join(" ") === "outlet bottom wall top", `silo patches listed: ${rows}`);
  const sel = async (id) => p.$eval(id, (e) => e.value);
  const start = [await sel("#g_outlet"), await sel("#g_top"), await sel("#g_bottom"), await sel("#h_wall"), await sel("#h_bottom")];
  check(start.join(" ") === "open open sealed convective adiabatic",
    `start: outlet and top open (auto), floor sealed, wall convective, floor adiabatic (${start})`);
  check(await p.$eval("#hh_wall", (e) => e.value) === "10", "wall h shown from wallHeat");

  await p.selectOption("#g_bottom", "inflow");
  await p.fill("#gv_bottom", "0.05");
  await p.selectOption("#g_top", "sealed");
  await p.selectOption("#h_bottom", "flux");
  await p.fill("#hq_bottom", "500");
  await p.selectOption("#h_top", "fixed");
  await p.fill("#hT_top", "300");
  const v = await p.evaluate(() => [val("gas", "inflow"), val("gas", "openPatches"), val("thermal", "wallHeat"), val("thermal", "fixedT")]);
  check(v[0] === "bottom=0.05" && v[1] === "outlet" && v[2] === "wall: h=10 Tinf=293.15; bottom: q=500" && v[3] === "top=300",
    `panel writes the entries: inflow '${v[0]}', openPatches '${v[1]}', wallHeat '${v[2]}', fixedT '${v[3]}'`);

  // save through the page's own config
  const r = await p.evaluate(async (w) => api("/api/save", { config: config(), yamlPath: w + "/silo.yaml", caseDir: w + "/silo" }), work);
  check(!r.error, `saved the silo case (${r.error || r.case})`);

  // box: a side turned into an outlet is open to the air by default
  await p.click(".stepBtn[data-step=type]");
  await p.click("input[name=tpl][value=box]");
  await p.click(".stepBtn[data-step=walls]");
  await p.evaluate(() => { S.values.gas.openPatches = "auto"; buildForm(); });
  await p.selectOption("#b_right", "outlet");
  const g = [await sel("#g_right"), await sel("#g_top"), await sel("#g_left")];
  check(g.join(" ") === "open open sealed", `box: outlet side and free top open, left wall sealed (${g})`);
  check(errs.length === 0, `no script errors (${errs.join("; ")})`);
  await b.close();
  console.log(fails.length ? "FAILED: " + fails.join("; ") : "ALL PASS");
  process.exit(fails.length ? 1 : 0);
})();
