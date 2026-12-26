// Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
// Screenshots of the setup page for the manual (WP GT.5, decision 0148).
//   node tests/celsetup/manual_shots.js URL ROOT OUTDIR
// URL: a running `celSetup --gui` (with OpenFOAM sourced, so the meshes are
// real; setup-gui-usermesh.png also needs the gmsh Python module, made by
// hand); ROOT: the repository; OUTDIR: where the PNGs go (docs/manual/figures).
const { chromium } = require("playwright");
const [url, root, out] = process.argv.slice(2);

(async () => {
  const b = await chromium.launch();
  const p = await b.newPage({ viewport: { width: 1500, height: 950 } });
  const errs = [];
  p.on("pageerror", (e) => errs.push(e.message));
  p.on("dialog", (d) => d.accept());   // "changes not saved are lost"
  await p.goto(url);
  await p.waitForFunction(() => typeof S !== "undefined" && S.init && document.querySelector(".stepBtn"));
  const settle = async () => {
    await p.waitForTimeout(800);
    await p.waitForFunction(() => document.getElementById("toast").hidden, null, { timeout: 60000 }).catch(() => {});
    await p.waitForTimeout(1500);
  };
  const open = async (path) => {
    await p.click("#openBtn");
    await p.fill("#openPath", `${root}/${path}`);
    await p.click("#openGo");
    await p.waitForTimeout(1500);
    if (await p.evaluate(() => document.getElementById("openDlg").open))
      throw new Error(`open ${path}: ${await p.textContent("#openDlg")}`);
    await settle();
  };
  const tab = async (id) => { await p.click(`.stepBtn[data-step=${id}]`); await settle(); };
  const shot = async (name) => p.screenshot({ path: `${out}/setup-gui-${name}.png` });

  await open("tutorials/solidFluidThermal/cylindricalSilo/celSetup.yaml");
  await tab("type");
  await shot("casetype");
  await tab("numerics");
  await shot("numerics");

  await open("tools/celsetup/examples/planeTank.yaml");
  await tab("geometry");
  await p.check("input[name=colour][value=alpha]");
  await settle();
  await shot("planetank");

  await open("tutorials/solidFluidThermal/hotSiloDischarge/celSetup.yaml");
  await tab("walls");
  await shot("boundaries");

  await open("tools/celsetup/examples/footing.yaml");
  await tab("geometry");
  const grp = () => p.evaluate(() => [...document.querySelectorAll("fieldset")]
    .find((f) => /Footing body/.test(f.querySelector("legend").textContent)).id);
  await p.evaluate((id) => document.querySelectorAll(`#${id} details`).forEach((d) => { d.open = true; }), await grp());
  await p.selectOption("#f_geometry_footingMotion", "deformable");
  await settle();
  const g = await grp();
  await p.evaluate((id) => document.querySelectorAll(`#${id} details`).forEach((d) => { d.open = true; }), g);
  await p.click(`.navmap a[data-grp=${g}]`);
  await p.waitForTimeout(1200);
  await shot("footing");

  console.log("errors:", JSON.stringify(errs));
  await b.close();
})();
