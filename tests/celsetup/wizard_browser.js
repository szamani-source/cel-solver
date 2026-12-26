// Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
// WP UI.5: drive the setup GUI's wizard in a headless browser (Playwright).
//   node tests/celsetup/wizard_browser.js http://127.0.0.1:PORT SHOTDIR
// Prints PASS/FAIL lines; exits non-zero on a failure.
const { chromium } = require("playwright");
const url = process.argv[2], shots = process.argv[3];
const fails = [];
function check(ok, msg) { console.log((ok ? "PASS  " : "FAIL  ") + msg); if (!ok) fails.push(msg); }

(async () => {
  const b = await chromium.launch();
  const p = await b.newPage({ viewport: { width: 1400, height: 900 } });
  const errs = [];
  p.on("pageerror", (e) => errs.push(e.message));
  p.on("console", (m) => { if (m.type() === "error") errs.push(m.text()); });
  await p.goto(url);
  await p.waitForFunction(() => typeof S !== "undefined" && S.init && document.querySelector(".stepBtn"));
  const steps = async () => p.$$eval(".stepBtn", (bs) => bs.map((x) => x.dataset.step));
  // GT.1 (decision 0148): every page is a tab, always there; gas and thermal say "off"
  const ALL = "type geometry material gas thermal walls numerics run review";
  const off = async () => p.$$eval(".stepBtn.off", (bs) => bs.map((x) => x.dataset.step).join(" "));
  check((await steps()).join(" ") === ALL && (await off()) === "gas thermal",
    `solid only: tabs ${(await steps()).join(", ")}; off: ${await off()}`);
  const mapTabs = await p.$$eval(".navmap li.mapTab > a", (a) => a.map((x) => x.dataset.step).join(" "));
  check(mapTabs === ALL, `navigator map lists every page: ${mapTabs}`);
  if (shots) await p.screenshot({ path: `${shots}/wizard-type.png` });

  // solid, gas and temperature: two more steps, gas and thermal models on
  await p.click("input[name=cat][value=solidFluidThermal]");
  check((await steps()).join(" ") === ALL && (await off()) === "",
    `solid, gas and temperature: tabs ${(await steps()).join(", ")}; none off`);
  const models = await p.evaluate(() => [val("gas", "model"), val("thermal", "model")]);
  check(models[0] === "poreGas" && models[1] === "equilibrium", `category sets the models: ${models}`);

  // walk every step with Next; each shows its entries
  const seen = [];
  for (let i = 0; i < 8; i++) {
    await p.click("#nextBtn");
    const st = await p.evaluate(() => S.step);
    const n = await p.$$eval("#form .field", (f) => f.length);
    seen.push(`${st}:${n}`);
    if (shots && ["gas", "thermal", "review"].includes(st)) {
      await p.waitForTimeout(st === "review" ? 1500 : 300);
      await p.screenshot({ path: `${shots}/wizard-${st}.png` });
    }
  }
  check(seen.length === 8 && seen.slice(0, 7).every((x) => +x.split(":")[1] > 0),
    `Next walks every step: ${seen.join(", ")}`);

  // the map jumps to a group on another page
  await p.click(".navmap a[data-grp=grp-numerics-1]");
  await p.waitForTimeout(200);
  const jumped = await p.evaluate(() => [S.step, !!document.getElementById("grp-numerics-1"),
    document.getElementById("grp-numerics-1").querySelector("legend").textContent]);
  check(jumped[0] === "numerics" && jumped[1] && /flow rules/.test(jumped[2]),
    `map jumps to Numerics, ${jumped[2]}`);
  check(await p.$("#f_material_shearCap") !== null && await p.$("#f_gas_pTolerance") !== null,
    "Numerics page holds the flow switches (material) and the gas solver (gas)");
  const vis = (id) => p.evaluate((i) => document.getElementById(i).offsetParent !== null, id);
  const on3d = [await vis("canvas3d"), await vis("canvas")];
  const drawn3d = await p.evaluate(() => { v3Draw(); return !S.geom || !!(V3.model && V3.model.faces.length); });
  await p.click(".stepBtn[data-step=geometry]");
  await p.waitForTimeout(300);
  const onMesh = [await vis("canvas3d"), await vis("canvas")];
  await p.click(".stepBtn[data-step=numerics]");
  check(on3d[0] && !on3d[1] && drawn3d && !onMesh[0] && onMesh[1],
    `small 3D geometry view on Numerics (${on3d}, faces ${drawn3d}), the mesh on Geometry & mesh (${onMesh})`);
  const numIds = ["#f_material_limiterU", "#f_material_yieldShearJump", "#f_gas_pSolver",
    "#f_gas_laplacian", "#f_run_secondOrder", "#f_schemes_divSchemes", "#f_schemes_solvers"];
  const numHas = [];
  for (const id of numIds) numHas.push(await p.$(id) !== null);
  const preset = await p.evaluate(() => document.getElementById("f_schemes_ddtSchemes").placeholder);
  check(numHas.every(Boolean) && preset === "default Euler",
    `Numerics page holds the remap limiters, gas linear solver and schemes, fvSchemes and ` +
    `fvSolution, pre-filled with defaults (ddtSchemes: ${preset}; ${numHas})`);
  const other = await p.evaluate(() => STEPS.map((s) => s.id).filter((t) =>
    tabGroups(t).some((g) => g.title === "Other")));
  check(other.length === 0, `every entry sits in a named group (Other on: ${other.join(", ") || "none"})`);

  // conditional entries: zehnerSchlunder shows kParticle, hides k
  await p.click(".stepBtn[data-step=thermal]");
  const has = async (id) => (await p.$(id)) !== null;
  const before = [await has("#f_thermal_k"), await has("#f_thermal_kParticle")];
  await p.selectOption("#f_thermal_conductivity", "zehnerSchlunder");
  await p.waitForTimeout(100);
  const after = [await has("#f_thermal_k"), await has("#f_thermal_kParticle")];
  check(before[0] && !before[1] && !after[0] && after[1], `conductivity choice swaps k and kParticle (${before} -> ${after})`);
  const req = await p.$eval("#f_thermal_c", (e) => e.placeholder);
  check(req === "required", `specific heat marked required with temperature on (${req})`);

  // a missing entry marks its step
  await p.waitForFunction(() => S.errStep === "thermal", null, { timeout: 30000 }).catch(() => {});
  check(await p.$(".stepBtn.err[data-step=thermal]") !== null, "the missing specific heat marks the Temperature step");
  const mapErr = await p.$$eval(".navmap li.mapGrp.err a", (a) => a.map((x) => x.textContent));
  check(mapErr.length === 1 && /Model and properties/.test(mapErr[0]),
    `the navigator map marks the group with the error: ${mapErr}`);
  await p.fill("#f_thermal_c", "1620");
  await p.fill("#f_thermal_kParticle", "0.2");

  // review: the YAML has the sections
  await p.click(".stepBtn[data-step=review]");
  await p.waitForFunction(() => /thermal:/.test(document.getElementById("yamlView").textContent), null, { timeout: 30000 });
  const y = await p.textContent("#yamlView");
  check(/gas:[^\n]*\n\s*model: poreGas/.test(y) && /thermal:[^\n]*\n\s*model: equilibrium/.test(y) && /c: 1620/.test(y),
    "review: the input file has gas and thermal with the given values");

  // box: sides listed in the boundaries step with their defaults
  await p.click(".stepBtn[data-step=type]");
  await p.click("input[name=tpl][value=box]");
  await p.click(".stepBtn[data-step=walls]");
  const sides = await p.$$eval("#bndSet .field.bnd", (f) => f.map((x) => x.dataset.patch));
  check(sides.join(" ") === "left right top bottom", `box sides in the boundaries step: ${sides}`);
  const dflt = await p.$eval("#b_top option", (o) => o.textContent);
  check(dflt === "default: free", `box top defaults to free (${dflt})`);
  if (shots) await p.screenshot({ path: `${shots}/wizard-box-walls.png` });

  check(errs.length === 0, `no script errors (${errs.join("; ")})`);
  await b.close();
  console.log(fails.length ? "FAILED: " + fails.join("; ") : "ALL PASS");
  process.exit(fails.length ? 1 : 0);
})();
