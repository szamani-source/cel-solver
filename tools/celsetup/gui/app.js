// Author: Sia Zamani, first version 2026-11-23, celFoam 2.4.0 of 2026-12-31
// celSetup GUI (WP S.4; wizard WP UI.5). Plain JavaScript, no libraries, works offline.
"use strict";

const $ = (id) => document.getElementById(id);
const S = {
  init: null, template: null, values: {}, geom: null, mesh: null, colour: "size",
  view: null, meshReq: 0, geomReq: 0, runCase: null, other: null, otherReq: 0,
  user: null, hl: null, step: "type", errStep: null,
};

// ---------- tabs (GT.1, decision 0148; wizard UI.5) --------------------------
// One tab (page) per part of the case. The input file keeps its sections; the
// tabs only group its entries (GROUPS). An entry no group names lands in its
// section's default tab, so a new schema entry is never lost.
const STEPS = [
  { id: "type", title: "Case type", text: "The physics and the shape of the case. Or open an example." },
  { id: "geometry", title: "Geometry & mesh", text: "The shape, where the material starts, and the cells." },
  { id: "material", title: "Solid model", text: "The material law and its values." },
  { id: "gas", title: "Gas model", text: "Air in the pores and the void.", model: "gas" },
  { id: "thermal", title: "Thermal model", text: "Temperature of the grains and the gas.", model: "thermal" },
  { id: "walls", title: "Boundaries", text: "Wall friction and a condition for every patch.", boundaries: true },
  { id: "numerics", title: "Numerics", text: "How the equations are solved: time step, flow rules, gas and heat solvers." },
  { id: "run", title: "Run & output", text: "End time, writes, cores, restarts." },
  { id: "review", title: "Review & run", text: "The input file, where to write the case, and the run." },
];
const SECTION_TAB = { geometry: "geometry", mesh: "geometry", material: "material", gas: "gas",
  thermal: "thermal", walls: "walls", run: "run", schemes: "numerics" };
const GROUPS = [
  { tab: "geometry", title: "Shape and fill", sec: "geometry", keys: "*" },
  { tab: "geometry", title: "Footing body", sec: "geometry", keys: ["footingWidth", "footingX", "footingHeight", "footingSpeed", "footingFriction", "footingAdhesion", "footingMotion", "footingMass", "footingInertia", "footingOmega", "footingDensity", "footingE", "footingNu", "footingCells", "footingHourglass", "footingHourglassType", "footingDamping", "footingDrive"] },
  { tab: "geometry", title: "Mesh", sec: "mesh", keys: "*" },
  { tab: "material", title: "Model and elasticity", sec: "material", keys: ["model", "rho", "E", "nu"] },
  { tab: "material", title: "Strength", sec: "material", keys: ["phi", "psi", "c", "cohesionCurve", "sigmaT", "fit", "sigmaY", "H"] },
  { tab: "material", title: "Granular flow, mu(I)", sec: "material", keys: ["d", "rhoS", "mu2", "I0", "muIAlpha", "nonlocalA"] },
  { tab: "material", title: "Compaction cap", sec: "material", keys: ["capLambda", "capP0"] },
  { tab: "material", title: "Packing pressure (Princeton) and dilatancy", sec: "material", keys: ["princetonFr", "princetonR", "princetonS", "princetonMin", "princetonMax", "phi0", "phiC", "bPhi", "KDil"] },
  { tab: "material", title: "Stress at rest", sec: "material", keys: ["restRelaxTime", "restRelaxSpeed", "restRelaxK0"] },
  { tab: "gas", title: "Model", sec: "gas", keys: ["model", "drag", "coupled"] },
  { tab: "gas", title: "Grains and gas", sec: "gas", keys: ["rhoP", "d", "T", "p0", "alphaVoid", "eMin"] },
  { tab: "gas", title: "Open patches and air in", sec: "gas", keys: ["openPatches", "inflow", "inflowRamp"] },
  { tab: "gas", title: "Dam-break options (route B) and lift check", sec: "gas", keys: ["diffusivity", "frictionOnly", "liftCheck", "liftWarn", "liftTime", "liftRatio"] },
  { tab: "thermal", title: "Model and properties", sec: "thermal", keys: ["model", "c", "conductivity", "k", "kParticle", "kGas", "rhoP", "cGas", "variableGas"] },
  { tab: "thermal", title: "Start temperature", sec: "thermal", keys: ["T0", "zoneT", "zoneXMin", "zoneXMax", "zoneYMin", "zoneYMax", "voidT", "TgVoid"] },
  { tab: "thermal", title: "Heat at the patches", sec: "thermal", keys: ["wallHeat", "fixedT", "gasFixedT"] },
  { tab: "thermal", title: "Heat sources", sec: "thermal", keys: ["plasticHeating"] },
  { tab: "walls", title: "Walls", sec: "walls", keys: "*" },
  { tab: "numerics", title: "Solid: time step and start", sec: "run", keys: ["maxCo", "gravityRamp", "damping", "dampingStart", "dampingEnd", "secondOrder", "solveMomentum"] },
  { tab: "numerics", title: "Solid: flow rules", sec: "material", keys: ["rules", "shearCap", "normalCap", "spreadLayers", "flowImpedance", "fullBlend", "voidPlasticFlow", "freeSurface"] },
  { tab: "numerics", title: "Solid: face solver and overfill", sec: "material", keys: ["yieldShearJump", "slowFlowJump", "slowFlowMin", "fullBlendVoid", "overfillStress", "looseFall", "wallCornerFaces", "faceStatePosition", "wallLines", "wallPatchExtrapolation", "linearWalls", "stressJumpVelocity", "stressJumpTime", "stressJumpAcross", "stressJumpShare", "stressExchange", "nodalStrain"] },
  { tab: "numerics", title: "Solid: Lagrange step", sec: "material", keys: ["lagrangeScheme", "hourglass", "bulkViscosityLinear", "bulkViscosityQuadratic"] },
  { tab: "numerics", title: "Solid: remap limiters", sec: "material", keys: ["limiterRho", "limiterU", "limiterSigma", "limiterEpsP", "limiterEpsPEq"] },
  { tab: "numerics", title: "Gas solver", sec: "gas", keys: ["pTolerance", "nOuter", "nAnderson", "nCorr", "poreInertia", "inertiaForce", "surfaceCarry", "laplacian", "divUg"], model: "gas" },
  { tab: "numerics", title: "Gas linear solvers", sec: "gas", keys: ["pSolver", "pPreconditioner", "pRelTol", "pMaxIter", "USolver", "UPreconditioner", "URelTol", "UMaxIter", "parallelCheck", "parallelCheckEvery"], model: "gas" },
  { tab: "numerics", title: "Thermal solver", sec: "thermal", keys: ["limiter"], model: "thermal" },
  { tab: "numerics", title: "OpenFOAM fvSchemes and fvSolution", sec: "schemes", keys: "*" },
  { tab: "run", title: "Time", sec: "run", keys: ["endTime", "openTime", "gravity"] },
  { tab: "run", title: "Start and stop", sec: "run", keys: ["startFrom", "startTime", "stopAt", "deltaT", "runTimeModifiable"] },
  { tab: "run", title: "Output", sec: "run", keys: ["writeInterval", "keepWrites", "writeFormat", "writePrecision", "writeCompression", "timeFormat", "timePrecision"] },
  { tab: "run", title: "Cores, restarts and a copy", sec: "run", keys: ["nProcs", "decomposeMethod", "restartAttempts", "mirrorTo", "mirrorEvery"] },
];

// the groups of a tab with their entries (schema order), leftovers in "Other"
function tabGroups(tab) {
  const sch = S.init.schema[S.template] || {};
  const named = {};
  for (const g of GROUPS) if (Array.isArray(g.keys)) for (const k of g.keys) named[g.sec + "." + k] = true;
  const out = [];
  for (const g of GROUPS.filter((x) => x.tab === tab)) {
    const entries = (sch[g.sec] || []).filter((e) => g.keys === "*" ? !named[g.sec + "." + e.key] : g.keys.includes(e.key));
    if (entries.length) out.push({ ...g, entries });
  }
  for (const [sec, t] of Object.entries(SECTION_TAB)) {
    if (t !== tab || !sch[sec]) continue;
    if (GROUPS.some((g) => g.sec === sec && g.keys === "*")) continue;
    const rest = sch[sec].filter((e) => !named[sec + "." + e.key]);
    if (rest.length) out.push({ tab, title: "Other", sec, keys: rest.map((e) => e.key), entries: rest });
  }
  return out;
}

function tabOf(sec, key) {
  if (sec === "boundaries") return "walls";
  const g = GROUPS.find((x) => x.sec === sec && (x.keys === "*" || (key && x.keys.includes(key))));
  return g ? g.tab : (SECTION_TAB[sec] || null);
}
const CATEGORIES = [
  { id: "solid", title: "Solid only", text: "granular material without air: silos, hoppers, footings" },
  { id: "solidFluid", title: "Solid and gas", text: "air in the pores and the void: fine powders, packed beds, fluidised flows" },
  { id: "solidFluidThermal", title: "Solid, gas and temperature", text: "adds the energy equation: hot grain, heated walls, hot air" },
];
const TEMPLATE_INFO = {
  conicalHopper: ["Hopper or conical silo", "a cylinder over a cone (axisymmetric) or a plane hopper; body-fitted mesh, STL wall"],
  flatBottom: ["Flat-bottomed silo or tank", "a cylindrical silo (axisymmetric) or a plane tank with an outlet in the floor"],
  box: ["Box", "packed beds and columns, channels, dam breaks, moving beds, a strip footing"],
  userMesh: ["Your own mesh", "from Gmsh, Fluent, I-DEAS, ... with a condition for every patch"],
};
const GRANULAR_ONLY = ["phi", "psi", "c", "cohesionCurve", "sigmaT", "fit", "d", "rhoS", "mu2", "I0", "nonlocalA",
  "capLambda", "capP0", "muIAlpha"];

function entryOf(sec, key) {
  return ((S.init.schema[S.template] || {})[sec] || []).find((e) => e.key === key);
}

function val(sec, key) {
  const v = (S.values[sec] || {})[key];
  if (v !== undefined && v !== "") return String(v);
  const e = entryOf(sec, key);
  return e ? fmtDefault(e.default) : "";
}

function category() {
  if (val("thermal", "model") !== "none") return "solidFluidThermal";
  if (val("gas", "model") !== "none") return "solidFluid";
  return "solid";
}

function setCategory(c) {
  S.values.gas = S.values.gas || {}; S.values.thermal = S.values.thermal || {};
  if (c === "solid") { delete S.values.gas.model; delete S.values.thermal.model; }
  else if (val("gas", "model") === "none") S.values.gas.model = "poreGas";
  if (c === "solidFluid") delete S.values.thermal.model;
  if (c === "solidFluidThermal" && val("thermal", "model") === "none") S.values.thermal.model = "equilibrium";
}

// entries that mean nothing with the current choices are hidden
function visible(sec, e) {
  const k = e.key;
  if (sec === "material") {
    const m = val("material", "model");
    const gran = m === "mohrCoulomb" || m === "druckerPrager";
    if (!gran && GRANULAR_ONLY.includes(k)) return false;
    if ((k === "sigmaY" || k === "H") && m !== "vonMises") return false;
    if (k === "sigmaT" && m !== "mohrCoulomb") return false;
    if ((k === "fit" || k === "cohesionCurve") && m !== "druckerPrager") return false;
    if (k === "capP0" && !val("material", "capLambda")) return false;
  }
  if (sec === "gas") {
    const m = val("gas", "model");
    if (m === "none") return k === "model";
    if (k === "poreInertia" && m !== "gasFlow") return false;
    if (k === "frictionOnly" && !val("gas", "diffusivity")) return false;
    if (k === "inflowRamp" && !val("gas", "inflow")) return false;
    if ((k === "liftWarn" || k === "liftTime") && val("gas", "liftCheck") === "no") return false;
  }
  if (sec === "thermal") {
    const m = val("thermal", "model"), gas = val("gas", "model") !== "none";
    if (m === "none") return k === "model";
    const zs = val("thermal", "conductivity") === "zehnerSchlunder";
    if (k === "k" && zs) return false;
    if ((k === "kParticle" || k === "rhoP") && !zs) return false;
    if (["cGas", "TgVoid", "variableGas"].includes(k) && !gas) return false;
    if (k === "gasFixedT" && m !== "twoTemperature") return false;
    if (k.startsWith("zone") && k !== "zoneT" && !val("thermal", "zoneT")) return false;
  }
  if (sec === "geometry" && S.template === "box" && k.startsWith("footing") && k !== "footingWidth"
      && !val("geometry", "footingWidth")) return false;
  if (sec === "geometry" && k.startsWith("footing")) {
    const fm = val("geometry", "footingMotion");
    if (["footingMass", "footingInertia"].includes(k) && fm !== "free") return false;
    if (k === "footingOmega" && fm === "deformable") return false;
    if (["footingDensity", "footingE", "footingNu", "footingCells", "footingHourglass",
         "footingHourglassType", "footingDamping", "footingDrive"].includes(k) && fm !== "deformable") return false;
  }
  if (sec === "run" && k === "mirrorEvery" && !val("run", "mirrorTo")) return false;
  return true;
}

// entries the current choices make required (the schema cannot say it)
function requiredNow(sec, k) {
  const m = val(sec, "model");
  if (sec === "material") {
    if (k === "phi") return m === "mohrCoulomb" || m === "druckerPrager";
    if (k === "sigmaY") return m === "vonMises";
    if (k === "d") return (m === "mohrCoulomb" || m === "druckerPrager") && val("material", "rules") === "recommended";
  }
  if (sec === "thermal" && m !== "none") {
    if (k === "c") return true;
    if (k === "k") return val("thermal", "conductivity") === "constant";
    if (k === "kParticle") return val("thermal", "conductivity") === "zehnerSchlunder";
  }
  return false;
}

function stepList() {
  // every tab is always there; the gas and thermal tabs say when their model is off
  return STEPS;
}

function hasBoundaries() { return S.template === "userMesh" || S.template === "box"; }

function stepOfSection(sec, key) { return tabOf(sec, key); }

// Geometry & mesh (and Boundaries, which points at patches on it) show the
// mesh large; the other tabs a small 3D view of the geometry (Sia 2026-12-03)
const MESH_TABS = ["geometry", "walls"];
function viewMode() {
  const three = !MESH_TABS.includes(S.step);
  document.body.classList.toggle("view3d", three);
  if (three) v3Draw(); else if (!S.moved) setTimeout(fit, 0); else draw();
}

function goStep(id) {
  S.step = id;
  viewMode();
  buildForm();
  $("form").scrollTop = 0;
  if (id === "review") updateYaml();
}

function modelOff(st) { return st.model && val(st.model, "model") === "none"; }

function renderNav() {
  const list = stepList();
  if (!list.find((x) => x.id === S.step)) S.step = list[0].id;
  const i = list.findIndex((x) => x.id === S.step);
  $("steps").innerHTML = list.map((st, k) =>
    `<button class="stepBtn${st.id === S.step ? " current" : ""}${st.id === S.errStep ? " err" : ""}` +
    `${modelOff(st) ? " off" : ""}" data-step="${st.id}" title="${st.text || ""}">` +
    `<span class="num">${k + 1}</span>${st.title}${modelOff(st) ? ' <span class="offTag">off</span>' : ""}</button>`).join("");
  for (const b of $("steps").querySelectorAll("button")) b.onclick = () => goStep(b.dataset.step);
  const st = list[i];
  $("stepHead").innerHTML = `<h2>${st.title}</h2>` + (st.text ? `<div class="sectext">${st.text}</div>` : "");
  $("backBtn").disabled = i === 0;
  $("nextBtn").hidden = i === list.length - 1;
  $("stepCount").textContent = `page ${i + 1} of ${list.length}`;
  $("backBtn").onclick = () => goStep(list[Math.max(0, i - 1)].id);
  $("nextBtn").onclick = () => goStep(list[Math.min(list.length - 1, i + 1)].id);
  renderMap();
}

// the navigator map: every tab and its groups; a click jumps there
function renderMap() {
  const nav = $("navmap");
  if (!nav || !S.init) return;
  const groupState = (g) => {
    const v = S.values[g.sec] || {};
    const ch = g.entries.some((e) => v[e.key] !== undefined);
    const err = S.errField && S.errField[0] === g.sec && g.entries.some((e) => e.key === S.errField[1]);
    return (err ? " err" : "") + (ch ? " changed" : "");
  };
  let html = `<div class="mapHead">Navigator</div><ol>`;
  for (const st of stepList()) {
    const groups = (st.id === "type" || st.id === "review") ? [] : tabGroups(st.id);
    const extra = [];
    if (st.boundaries) extra.push({ title: "Patches", id: "bndSet" });
    if (st.id === "type") extra.push({ title: "Physics", id: "grp-type-0" }, { title: "Shape", id: "grp-type-1" }, { title: "Examples", id: "grp-type-2" });
    if (st.id === "review") extra.push({ title: "Where to write", id: "grp-review-0" }, { title: "Run", id: "runSet" }, { title: "Input file", id: "grp-review-2" });
    html += `<li class="mapTab${st.id === S.step ? " current" : ""}${st.id === S.errStep ? " err" : ""}${modelOff(st) ? " off" : ""}">` +
      `<a href="#" data-step="${st.id}">${st.title}</a>${modelOff(st) ? ' <span class="offTag">off</span>' : ""}`;
    const rows = groups.filter((g) => !modelOff(st) || g.keys.includes("model"))
      .map((g, j) => `<li class="mapGrp${groupState(g)}"><a href="#" data-step="${st.id}" data-grp="grp-${st.id}-${j}">${g.title}</a></li>`)
      .concat(extra.map((x) => `<li class="mapGrp"><a href="#" data-step="${st.id}" data-grp="${x.id}">${x.title}</a></li>`));
    if (rows.length) html += `<ul>${rows.join("")}</ul>`;
    html += "</li>";
  }
  nav.innerHTML = html + "</ol>";
  for (const a of nav.querySelectorAll("a")) {
    a.onclick = (ev) => {
      ev.preventDefault();
      if (S.step !== a.dataset.step) goStep(a.dataset.step);
      const el = a.dataset.grp && $(a.dataset.grp);
      if (el) {
        el.scrollIntoView({ block: "start" });
        el.classList.remove("flash"); void el.offsetWidth; el.classList.add("flash");
      }
    };
  }
}

function typeStep(form) {
  const cat = category();
  const cats = document.createElement("fieldset");
  cats.id = "grp-type-0";
  cats.innerHTML = `<legend>Physics</legend>` + CATEGORIES.map((c) =>
    `<label class="card${c.id === cat ? " sel" : ""}"><input type="radio" name="cat" value="${c.id}" ` +
    `${c.id === cat ? "checked" : ""}><b>${c.title}</b><span>${c.text}</span></label>`).join("");
  for (const r of cats.querySelectorAll("input")) {
    r.onchange = () => { setCategory(r.value); buildForm(); changed(); };
  }
  form.appendChild(cats);
  const tpl = document.createElement("fieldset");
  tpl.id = "grp-type-1";
  tpl.innerHTML = `<legend>Shape</legend>` + Object.keys(S.init.schema).map((t) => {
    const [title, text] = TEMPLATE_INFO[t] || [t, ""];
    return `<label class="card${t === S.template ? " sel" : ""}"><input type="radio" name="tpl" value="${t}" ` +
      `${t === S.template ? "checked" : ""}><b>${title}</b><span>${text}</span></label>`;
  }).join("");
  for (const r of tpl.querySelectorAll("input")) {
    r.onchange = () => { $("template").value = r.value; $("template").onchange(); };
  }
  form.appendChild(tpl);
  const ex = document.createElement("fieldset");
  ex.id = "grp-type-2";
  ex.innerHTML = `<legend>Or start from an example</legend><ul class="examples">` +
    (S.init.examples || []).map((e) => `<li><a href="#" data-ex="${e.name}">${e.name.replace(/\.yaml$/, "")}</a> ` +
      `<span class="note">${e.text}</span></li>`).join("") + "</ul>";
  for (const a of ex.querySelectorAll("a")) {
    a.onclick = (ev) => { ev.preventDefault(); openYaml({ example: a.dataset.ex }); };
  }
  form.appendChild(ex);
}

function reviewStep(form) {
  const box = document.createElement("div");
  box.innerHTML =
    `<fieldset id="grp-review-0"><legend>Where to write</legend>` +
    `<div class="field"><div class="row"><label for="rvYaml">input file</label><input id="rvYaml" value="${$("yamlPath").value || S.init.yamlPath}"></div></div>` +
    `<div class="field"><div class="row"><label for="rvCase">case folder</label><input id="rvCase" value="${$("caseDir").value || S.init.caseDir}"></div></div>` +
    `<div class="rvButtons"><button id="rvSave" class="primary">Save case</button> <button id="rvRun">Run</button></div></fieldset>` +
    `<fieldset id="runSet"><legend>Run</legend><div class="sectext">Runs ./Allrun in the background: it restarts ` +
    `after a crash and continues from the last write. Closing this page does not stop it.</div>` +
    `<div class="rvButtons"><button id="rvStart" class="primary">Start or continue</button> <button id="rvStop">Stop</button></div>` +
    `<div id="runState" class="desc">not started from this page</div>` +
    `<div class="progress"><div id="runBar" style="width:0%"></div></div>` +
    `<canvas id="runPlot" class="runPlot" width="400" height="160" hidden></canvas>` +
    `<pre id="runTail" class="yaml tail"></pre></fieldset>` +
    `<fieldset id="grp-review-2"><legend>Input file</legend><div class="sectext">What Save writes (advanced entries at their defaults left out).</div>` +
    `<pre id="yamlView" class="yaml">…</pre></fieldset>`;
  form.appendChild(box);
  $("rvYaml").oninput = () => ($("yamlPath").value = $("rvYaml").value);
  $("rvCase").oninput = () => ($("caseDir").value = $("rvCase").value);
  $("yamlPath").value = $("rvYaml").value; $("caseDir").value = $("rvCase").value;
  $("rvSave").onclick = () => $("saveGo").onclick({ preventDefault() {} });
  $("rvRun").onclick = () => $("runBtn").onclick();
  $("rvStart").onclick = () => startRun();
  $("rvStop").onclick = async () => {
    const r = await api("/api/stop", { caseDir: runDir() });
    toast(r.error ? r.error : "Stop requested: the run stops at once; Start or continue resumes from the last write");
    poll();
  };
  if (S.runCase) poll();
}

function runDir() { return S.runCase || $("caseDir").value || S.init.caseDir; }

async function startRun() {
  const dir = runDir();
  const r = await api("/api/run", { caseDir: dir });
  if (r.error) { toast(r.error); return; }
  S.runCase = dir;
  toast("Started: " + dir);
  setTimeout(poll, 1500);
}

// ---------- run monitor (UI.7) ------------------------------------------------
function fmtDur(s) {
  if (s == null) return "?";
  if (s < 90) return Math.round(s) + " s";
  if (s < 5400) return Math.round(s / 60) + " min";
  return (s / 3600).toFixed(1) + " h";
}

function showRun(r) {
  if (!$("runState")) return;
  const frac = r.time && r.endTime ? Math.min(1, r.time / r.endTime) : 0;
  $("runState").innerHTML = `<b>${r.running ? "running" : (r.status || "not running").split(";")[0]}</b> · ` +
    `t = ${r.time != null ? r.time.toPrecision(4) : "0"} of ${r.endTime ?? "?"} s (${(100 * frac).toFixed(1)} %)` +
    (r.running && r.eta != null ? ` · about ${fmtDur(r.eta)} left` : "") + `<br><span class="note">${runDir()}</span>`;
  $("runBar").style.width = (100 * frac).toFixed(1) + "%";
  $("runTail").textContent = r.tail || "";
  plotRun(r);
}

function plotRun(r) {
  const c = $("runPlot"); if (!c) return;
  c.hidden = (r.writes || []).length < 1;         // no plot before the first write
  if (c.hidden) return;
  const dpr = window.devicePixelRatio || 1, w = c.clientWidth, h = c.clientHeight;
  c.width = w * dpr; c.height = h * dpr;
  const g = c.getContext("2d"); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
  const css = getComputedStyle(document.body);
  const pts = (r.writes || []);
  const key = pts.some((p) => p.out > 0) ? "out" : (pts.some((p) => p.fed > 0) ? "fed" : "mass");
  const label = { out: "discharged mass", fed: "fed mass", mass: "mass in the domain" }[key];
  g.fillStyle = css.getPropertyValue("--muted"); g.font = "12px system-ui";
  if (pts.length < 2) { g.fillText("the discharged mass is drawn here from the first writes", 8, 20); return; }
  const T = r.endTime || pts[pts.length - 1].t, ys = pts.map((p) => p[key]);
  const y0 = Math.min(0, ...ys), y1 = Math.max(...ys, 1e-12);
  const L = 56, B = 22, Tp = 24, X = (t) => L + (w - L - 8) * t / T,
    Y = (y) => h - B - (h - B - Tp) * (y - y0) / (y1 - y0);
  const num = (v) => (v === 0 ? "0" : Math.abs(v) >= 0.01 && Math.abs(v) < 1e4 ? v.toPrecision(3) : v.toExponential(2));
  g.strokeStyle = css.getPropertyValue("--line"); g.beginPath(); g.moveTo(L, Tp); g.lineTo(L, h - B); g.lineTo(w - 8, h - B); g.stroke();
  g.fillText(label + ", kg in the meshed part (as the log)", 8, 14);
  g.textAlign = "right"; g.fillText(num(y1), L - 4, Tp + 4); g.fillText(num(y0), L - 4, h - B); g.textAlign = "left";
  g.fillText("0", L - 4, h - 6); g.fillText(T + " s", w - 50, h - 6);
  g.strokeStyle = css.getPropertyValue("--accent"); g.lineWidth = 2; g.beginPath();
  pts.forEach((p, i) => (i ? g.lineTo(X(p.t), Y(p[key])) : g.moveTo(X(p.t), Y(p[key])))); g.stroke();
}

async function updateYaml() {
  if (S.step !== "review" || !$("yamlView")) return;
  const r = await api("/api/yaml", { config: config() });
  if (!$("yamlView")) return;
  $("yamlView").textContent = r.error ? "Not ready: " + r.error : r.yaml;
}
// G.3: boundary condition colours on the drawing
const BCOL = { wall: "#3a3f45", outlet: "#d62728", inlet: "#1f77b4", symmetry: "#2ca02c",
  free: "#9467bd", load: "#8c564b", none: "#ff9800" };
const NAMES = { blockMesh: "blockMesh", gmsh: "Gmsh" };

async function api(path, body) {
  const r = await fetch(path, body === undefined ? {} : {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body),
  });
  return r.json();
}

function toast(msg, ms = 6000) {
  const t = $("toast");
  t.textContent = msg; t.hidden = false;
  clearTimeout(toast.timer);
  toast.timer = setTimeout(() => (t.hidden = true), ms);
}

// ---------- form ----------------------------------------------------------
function fmtDefault(v) {
  if (v === null || v === undefined) return "";
  if (v === true) return "yes";
  if (v === false) return "no";
  return String(v);
}

function buildForm() {
  renderNav();
  const sch = S.init.schema[S.template];
  const form = $("form");
  form.innerHTML = "";
  const st = STEPS.find((x) => x.id === S.step);
  if (st.id === "type") { typeStep(form); return; }
  if (st.id === "review") { reviewStep(form); return; }
  const groups = tabGroups(st.id);
  if (st.model && modelOff(st)) {
    const note = document.createElement("div");
    note.className = "offNote";
    note.textContent = `Off for this case. Choose a model to turn it on (or pick the physics on the Case type page).`;
    form.appendChild(note);
  }
  groups.forEach((g, j) => {
    const sec = g.sec;
    if (g.model && val(g.model, "model") === "none") return;
    if (st.model && modelOff(st) && !g.keys.includes("model")) return;
    const fs = document.createElement("fieldset");
    fs.id = `grp-${st.id}-${j}`;
    const text = g.keys === "*" ? (S.init.sections[S.template + "." + sec] || S.init.sections[sec] || "") : "";
    fs.innerHTML = `<legend>${g.title}</legend>` + (text ? `<div class="sectext">${text}</div>` : "") +
      `<div class="secTag">${sec}:</div>`;
    const adv = document.createElement("details");
    adv.innerHTML = "<summary>Advanced</summary>";
    let nAdv = 0, n = 0;
    for (const e of g.entries) {
      if (!visible(sec, e)) continue;
      if (st.model && modelOff(st) && e.key !== "model") continue;
      const el = fieldEl(sec, e);
      n++;
      if (e.level === "advanced") { adv.appendChild(el); nAdv++; } else fs.appendChild(el);
    }
    if (!n) return;
    // a group of advanced entries only, or the Numerics page: shown open
    if (nAdv && (nAdv === n || st.id === "numerics")) adv.open = true;
    if (nAdv) fs.appendChild(adv);
    if (S.template === "userMesh" && sec === "mesh") {
      const b = document.createElement("div");
      b.className = "field";
      b.innerHTML = `<button id="loadMesh" class="primary">Load mesh</button> <span id="meshInfo" class="desc">${S.meshInfo || ""}</span>`;
      b.querySelector("button").onclick = loadMesh;
      fs.appendChild(b);
    }
    form.appendChild(fs);
  });
  if (st.boundaries && (hasBoundaries() || val("gas", "model") !== "none" || val("thermal", "model") !== "none")) {
    const bs = document.createElement("fieldset");
    bs.id = "bndSet";
    form.appendChild(bs);
    buildBoundaries();
  }
}

// the mesher choice belongs to templates that make their own mesh
function meshToolbar() {
  const own = S.template !== "userMesh";
  $("mesher").closest("label").hidden = !own;
  $("compare").closest("label").hidden = !own;
  if (!own) $("compare").checked = false;
}

// ---------- user mesh (G.3) ------------------------------------------------
// the mesh line sits on the Geometry & mesh tab; a file opened on another tab
// loads its mesh too, so keep the text for when that tab is built
function meshInfo(t) { S.meshInfo = t; const e = $("meshInfo"); if (e) e.textContent = t; }

async function loadMesh() {
  meshInfo("loading…");
  const r = await api("/api/loadmesh", { config: config() });
  if (r.error) { meshInfo(""); showError(r.error); return; }
  S.user = r; S.mesh = null; S.other = null;
  v3Draw();
  S.values.boundaries = S.values.boundaries || {};
  for (const p of r.patches) {
    if (!S.values.boundaries[p.name] && p.suggest) S.values.boundaries[p.name] = { type: p.suggest };
  }
  meshInfo(`${r.format}: ${r.nCells.toLocaleString()} cells, ${r.patches.length} patches, ` +
    (r.kind === "3D" ? "3D (not supported yet: give the front and back patches type empty)" : r.kind));
  buildBoundaries();
  S.moved = false; fit();
  changed();
}

function buildBoundaries() {
  const bs = $("bndSet");
  if (!bs) return;
  const mech = hasBoundaries();
  bs.innerHTML = `<legend>boundaries</legend><div class="sectext">` +
    (mech ? "A condition for every patch of the mesh" : "The patches of this shape") +
    (val("gas", "model") !== "none" ? ", the gas there" : "") +
    (val("thermal", "model") !== "none" ? ", the heat there" : "") +
    `. Point at a patch to see it on the drawing.</div>`;
  const plist = patchList();
  if (!plist) { bs.innerHTML += `<div class="desc">Give the mesh file (step Geometry and mesh) and press Load mesh.</div>`; return; }
  const bt = S.init.btypes;
  for (const p of plist) {
    const cur = (S.values.boundaries || {})[p.name] || {};
    const div = document.createElement("div");
    div.className = "field bnd" + (cur.type || p.dflt || !mech ? "" : " bad");
    div.dataset.patch = p.name;
    const t = cur.type || p.dflt;
    if (mech) {
      const sel = `<select id="b_${p.name}"><option value="">${p.dflt ? "default: " + p.dflt : "choose…"}</option>` + Object.keys(bt).filter((x) => !p.dflt || (x !== "wedge" && x !== "empty")).map((x) =>
        `<option ${cur.type === x ? "selected" : ""}>${x}</option>`).join("") + "</select>";
      div.innerHTML = `<div class="row"><label for="b_${p.name}" title="${p.foamType}, ${p.nFaces} faces">` +
        `<span class="swatch" style="background:${t === "wedge" || t === "empty" ? "transparent" : (BCOL[t] || BCOL.none)}"></span>${p.name}</label>${sel}<span class="unit">${p.nFaces}</span></div>` +
        `<div class="desc">${cur.type ? bt[cur.type].text : (p.dflt ? bt[p.dflt].text : "no condition yet")}</div>`;
      for (const e of (cur.type ? bt[cur.type].entries : [])) {
        const req = e.default === "required";
        const ph = req ? "required" : (e.default === null ? "off" : fmtDefault(e.default));
        const row = document.createElement("div");
        row.className = "row sub";
        row.innerHTML = `<label title="${e.text}">${e.key}</label><input value="${cur[e.key] ?? ""}" placeholder="${ph}" ` +
          `title="${e.text}" spellcheck="false"><span class="unit">${e.unit || ""}</span>`;
        row.querySelector("input").addEventListener("input", (ev) => {
          const v = ev.target.value.trim();
          if (v === "") delete S.values.boundaries[p.name][e.key]; else S.values.boundaries[p.name][e.key] = v;
          changed();
        });
        div.appendChild(row);
      }
      div.querySelector("select").addEventListener("change", (ev) => {
        S.values.boundaries = S.values.boundaries || {};
        const x = ev.target.value;
        if (!x) delete S.values.boundaries[p.name];
        else S.values.boundaries[p.name] = { type: x };
        buildBoundaries(); changed();
      });
    } else {
      div.innerHTML = `<div class="row"><label><span class="swatch" style="background:${BCOL[t] || BCOL.none}"></span>${p.name}</label>` +
        `<span class="desc">${p.role}</span></div>`;
    }
    if (t !== "wedge" && t !== "empty" && t !== "symmetry") physicsRows(div, p);
    div.addEventListener("mouseenter", () => { S.hl = p.name; draw(); });
    div.addEventListener("mouseleave", () => { S.hl = null; draw(); });
    bs.appendChild(div);
  }
}

// ---------- gas and heat per patch (UI.6) ------------------------------------
// The panel edits the text entries of the gas and thermal sections
// (openPatches, inflow, wallHeat, fixedT, gasFixedT), so the YAML stays one list.
function parsePV(text) {
  const out = {};
  for (const it of String(text || "").replace(/,/g, " ").split(/\s+/).filter(Boolean)) {
    const [k, v] = it.split("=");
    out[k] = v === undefined ? "" : v;
  }
  return out;
}
function composePV(d) {
  return Object.entries(d).map(([k, v]) => (v === "" || v === undefined ? k : `${k}=${v}`)).join(", ");
}
function parseHeat(text) {
  const out = {};
  for (const part of String(text || "").split(";").map((x) => x.trim()).filter(Boolean)) {
    const [p, rest] = part.split(":");
    out[p.trim()] = parsePV(rest);
  }
  return out;
}
function composeHeat(d) {
  return Object.entries(d).map(([p, kv]) => `${p}: ` + Object.entries(kv).map(([k, v]) => `${k}=${v}`).join(" ")).join("; ");
}
function setEntry(sec, key, text) {
  S.values[sec] = S.values[sec] || {};
  if (text === "") delete S.values[sec][key]; else S.values[sec][key] = text;
}

// the patches open to the atmosphere when openPatches is auto
function autoOpen() {
  const inflow = parsePV(val("gas", "inflow"));
  return (patchList() || []).filter((p) => p.autoOpen && !(p.name in inflow)).map((p) => p.name);
}
function openMap() {
  const op = val("gas", "openPatches");
  if (op === "auto" || op === "") { const d = {}; for (const n of autoOpen()) d[n] = ""; return d; }
  if (op === "none") return {};
  return parsePV(op);
}

function physicsRows(div, p) {
  const n = p.name;
  const gasOn = val("gas", "model") !== "none", th = val("thermal", "model");
  const row = (label, html) => {
    const r = document.createElement("div");
    r.className = "row sub";
    r.innerHTML = `<label>${label}</label>${html}`;
    div.appendChild(r);
    return r;
  };
  const num = (id, v, ph, unit) => `<input id="${id}" class="num" value="${v ?? ""}" placeholder="${ph}"><span class="unit">${unit}</span>`;
  if (gasOn) {
    const open = openMap(), inflow = parsePV(val("gas", "inflow"));
    const kind = n in inflow ? "inflow" : (n in open ? "open" : "sealed");
    const r = row("gas", `<select id="g_${n}"><option value="sealed">sealed</option><option value="open">open (atmosphere)</option>` +
      `<option value="inflow">air blown in</option></select>` +
      (kind === "open" ? num(`gv_${n}`, open[n], "0", "Pa gauge") : kind === "inflow" ? num(`gv_${n}`, inflow[n], "required", "m/s") : ""));
    r.querySelector("select").value = kind;
    r.querySelector("select").onchange = (ev) => {
      const o = openMap(), f = parsePV(val("gas", "inflow"));
      delete o[n]; delete f[n];
      if (ev.target.value === "open") o[n] = "";
      if (ev.target.value === "inflow") f[n] = "0.01";
      setEntry("gas", "openPatches", composePV(o) || "none");
      setEntry("gas", "inflow", composePV(f));
      buildForm(); changed();
    };
    const inp = r.querySelector("input");
    if (inp) inp.oninput = () => {
      if (kind === "open") { const o = openMap(); o[n] = inp.value.trim(); setEntry("gas", "openPatches", composePV(o)); }
      else { const f = parsePV(val("gas", "inflow")); f[n] = inp.value.trim(); setEntry("gas", "inflow", composePV(f)); }
      changed();
    };
  }
  if (th !== "none") {
    const heat = parseHeat(val("thermal", "wallHeat")), fixed = parsePV(val("thermal", "fixedT"));
    const h = heat[n] || {};
    const kind = n in fixed ? "fixed" : ("q" in h ? "flux" : ("h" in h ? "convective" : "adiabatic"));
    const r = row("heat", `<select id="h_${n}"><option value="adiabatic">adiabatic</option><option value="convective">convective (h, Tinf)</option>` +
      `<option value="flux">heat flux q</option><option value="fixed">fixed temperature</option></select>` +
      (kind === "convective" ? num(`hh_${n}`, h.h, "h", "W/(m²K)") + num(`ht_${n}`, h.Tinf, "Tinf", "K")
        : kind === "flux" ? num(`hq_${n}`, h.q, "q", "W/m²") : kind === "fixed" ? num(`hT_${n}`, fixed[n], "T", "K") : ""));
    r.querySelector("select").value = kind;
    r.querySelector("select").onchange = (ev) => {
      const hh = parseHeat(val("thermal", "wallHeat")), ff = parsePV(val("thermal", "fixedT"));
      delete hh[n]; delete ff[n];
      const k = ev.target.value;
      if (k === "convective") hh[n] = { h: "10", Tinf: val("thermal", "T0") };
      if (k === "flux") hh[n] = { q: "1000" };
      if (k === "fixed") ff[n] = val("thermal", "T0");
      setEntry("thermal", "wallHeat", composeHeat(hh)); setEntry("thermal", "fixedT", composePV(ff));
      buildForm(); changed();
    };
    for (const inp of r.querySelectorAll("input")) {
      inp.oninput = () => {
        const hh = parseHeat(val("thermal", "wallHeat")), ff = parsePV(val("thermal", "fixedT"));
        const v = inp.value.trim(), id = inp.id.slice(0, 2);
        if (id === "hT") ff[n] = v; else { hh[n] = hh[n] || {}; hh[n][{ hh: "h", ht: "Tinf", hq: "q" }[id]] = v; }
        setEntry("thermal", "wallHeat", composeHeat(hh)); setEntry("thermal", "fixedT", composePV(ff));
        changed();
      };
    }
    if (th === "twoTemperature") {
      const g = parsePV(val("thermal", "gasFixedT"));
      const r2 = row("gas T", num(`gt_${n}`, g[n], "free", "K"));
      r2.querySelector("input").oninput = (ev) => {
        const gg = parsePV(val("thermal", "gasFixedT"));
        if (ev.target.value.trim()) gg[n] = ev.target.value.trim(); else delete gg[n];
        setEntry("thermal", "gasFixedT", composePV(gg)); changed();
      };
    }
  }
}

// the patches: the loaded mesh's, the box sides, or the fixed patches of a shape
function patchList() {
  const bt = (n) => ((S.values.boundaries || {})[n] || {}).type;
  if (S.template === "box") {
    const split = val("geometry", "splitX");
    const has = (k) => { const v = val("geometry", k); return v !== null && v !== undefined && v !== ""; };
    const sides = ["left", "right", "top"].concat(has("inletWidth") ? ["inlet"] : [],
      split ? ["bottomLeft", "bottomRight"] : ["bottom"], has("outletWidth") ? ["outlet"] : []);
    const DFLT = { top: "free", outlet: "outlet", inlet: null };   // an inlet needs its speed
    return sides.map((n) => {
      const dflt = n in DFLT ? DFLT[n] : "wall", t = bt(n) || dflt;
      return { name: n, nFaces: "", foamType: "patch", dflt, autoOpen: ["free", "outlet", "load"].includes(t) };
    });
  }
  if (S.template === "userMesh") {
    return S.user ? S.user.patches.map((p) => Object.assign({}, p, { autoOpen: ["free", "outlet", "load"].includes(bt(p.name)) })) : null;
  }
  const fixed = S.template === "flatBottom"
    ? [["outlet", "outlet", "the opening in the floor (a wall until openTime)", true], ["bottom", "wall", "the floor", false],
       ["wall", "wall", "the side wall", false], ["top", "free", "the top of the silo", true]]
    : [["outlet", "outlet", "the end of the spout (a wall until openTime)", true],
       ["top", "free", "the top of the domain", true]];
  return fixed.map(([n, t, role, ao]) => ({ name: n, dflt: t, role, autoOpen: ao, fixed: true }));
}

function missingBoundaries() {
  if (!S.user) return null;
  return S.user.patches.filter((p) => !((S.values.boundaries || {})[p.name] || {}).type).map((p) => p.name);
}

function fieldEl(sec, e) {
  const div = document.createElement("div");
  const given = (S.values[sec] || {})[e.key];
  const req = e.default === "required" || requiredNow(sec, e.key);
  div.className = "field" + (req ? " required" : "") + (given !== undefined ? " changed" : "");
  const id = `f_${sec}_${e.key}`;
  let input;
  if (e.choices) {
    input = `<select id="${id}">` + e.choices.map((c) =>
      `<option ${fmtDefault(given ?? e.default) === c ? "selected" : ""}>${c}</option>`).join("") + "</select>";
  } else {
    const ph = req ? "required" : (e.default === null ? "off" : fmtDefault(e.default));
    const val = given === undefined || given === null ? "" : fmtDefault(given);
    input = `<input id="${id}" value="${val.replace(/"/g, "&quot;")}" placeholder="${ph}" spellcheck="false">`;
  }
  div.innerHTML = `<div class="row"><label for="${id}" title="${e.key}">${e.key}</label>${input}` +
    `<span class="unit">${e.unit || ""}</span></div><div class="desc">${e.text}` +
    (req ? "" : ` <i>Default: ${e.default === null ? "off" : fmtDefault(e.default)}.</i>`) + "</div>";
  const inp = div.querySelector("input,select");
  inp.addEventListener("input", () => {
    S.values[sec] = S.values[sec] || {};
    const v = inp.value.trim();
    if (v === "" || (e.choices && v === fmtDefault(e.default) && given === undefined)) delete S.values[sec][e.key];
    else S.values[sec][e.key] = v;
    div.classList.toggle("changed", S.values[sec][e.key] !== undefined);
    changed();
    // a choice (or a switch entry) can show or hide other entries
    if (e.choices || ["capLambda", "diffusivity", "inflow", "zoneT", "footingWidth", "mirrorTo", "splitX"].includes(e.key)) {
      clearTimeout(fieldEl.t);
      fieldEl.t = setTimeout(() => { const f = document.activeElement && document.activeElement.id; buildForm(); if (f && $(f)) $(f).focus(); }, e.choices ? 0 : 600);
    }
  });
  return div;
}

function config() {
  const c = { case: S.values.case || "celCase", template: S.template };
  for (const sec of Object.keys(S.init.schema[S.template])) c[sec] = { ...(S.values[sec] || {}) };
  if (hasBoundaries()) c.boundaries = JSON.parse(JSON.stringify(S.values.boundaries || {}));
  return c;
}

let tGeom = null, tMesh = null;
function changed() {
  clearTimeout(tGeom); clearTimeout(tMesh);
  clearTimeout(changed.tm); changed.tm = setTimeout(renderMap, 200);
  $("mesher").value = mesherNow();
  S.other = null; S.otherReq++;
  tGeom = setTimeout(updateGeometry, 150);
  tMesh = setTimeout(updateMesh, 1200);
}

function mesherNow() { return (S.values.mesh || {}).mesher || "blockMesh"; }

async function updateGeometry() {
  const id = ++S.geomReq;
  const g = await api("/api/geometry", { config: config() });
  if (id !== S.geomReq) return;
  if (g.error) { showError(g.error); return; }
  S.geom = g;
  if (S.errStep) { S.errStep = null; S.errField = null; renderNav(); }
  updateYaml();
  $("summary").innerHTML = `<b>${g.summary}</b>` + (g.mass != null ? `; material ${Math.round(g.mass).toLocaleString()} kg` : "");
  if (!S.view) fit();
  draw();
  v3Draw();
}

async function updateMesh() {
  if (!S.init.openfoam) {
    $("checks").innerHTML = `<div class="error">OpenFOAM is not loaded (blockMesh not found): ` +
      `the mesh preview and checks need it. Source OpenFOAM's bashrc and start celSetup --gui again.</div>`;
    return;
  }
  if (S.template === "userMesh") {
    const miss = missingBoundaries();
    if (miss === null || miss.length) {
      S.meshReq++;
      $("checks").innerHTML = `<div class="error">${miss === null ? "Load the mesh first (Mesh: file, then Load mesh)."
        : "Give a condition for every patch: " + miss.join(", ")}. The checks run once every patch has one.</div>`;
      return;
    }
  }
  const id = ++S.meshReq;
  $("busy").hidden = false;
  const m = await api("/api/mesh", { config: config() });
  if (id !== S.meshReq) return;
  $("busy").hidden = true;
  if (m.error) { showError(m.error); return; }
  S.mesh = m;
  showChecks();
  draw();
  v3Draw();
  if ($("compare").checked) updateCompare();
}

// G.2: the same case meshed with the other mesher, drawn on top
async function updateCompare() {
  const id = ++S.otherReq;
  const other = mesherNow() === "gmsh" ? "blockMesh" : "gmsh";
  const info = (S.init.meshers || {})[other];
  if (info && !info.ok) { toast(`Cannot compare: ${info.note}`); $("compare").checked = false; return; }
  $("busy").textContent = `building the ${NAMES[other]} mesh…`; $("busy").hidden = false;
  const m = await api("/api/compare", { config: config() });
  $("busy").hidden = true; $("busy").textContent = "building mesh…";
  if (id !== S.otherReq) return;
  if (m.error) { toast(`${NAMES[other]}: ${m.error}`, 9000); return; }
  S.other = m;
  showChecks();
  draw();
}

function showError(msg) {
  $("busy").hidden = true;
  const sm = /^(\w+):/.exec(msg);
  const fm = /^(\w+): '(\w+)'/.exec(msg) || /^(\w+): unknown entr\w+ (\w+)/.exec(msg)
    || /^(\w+): (\w+) must be/.exec(msg) || /^(\w+): give (\w+)/.exec(msg) || /^(\w+): (\w+)/.exec(msg);
  const es = sm ? stepOfSection(sm[1], fm && fm[2]) : null;
  const ef = fm ? fm[1] + "." + fm[2] : null;
  if (es !== S.errStep || ef !== (S.errField || []).join(".")) {
    S.errStep = es; S.errField = fm ? [fm[1], fm[2]] : null; renderNav();
  }
  $("checks").innerHTML = `<div class="error">${msg}</div>`;
  for (const el of document.querySelectorAll(".field")) el.classList.remove("bad");
  const m = /^(\w+): '(\w+)'/.exec(msg) || /^(\w+): unknown entr\w+ (\w+)/.exec(msg)
    || /^(\w+): (\w+) must be/.exec(msg) || /^(\w+): give (\w+)/.exec(msg);
  if (m) { const el = $(`f_${m[1]}_${m[2]}`); if (el) el.closest(".field").classList.add("bad"); }
  // a boundary condition: "boundaries: patch: ..." or "give a condition for a, b"
  const b = /^boundaries: ([\w.:-]+):/.exec(msg);
  const names = b ? [b[1]] : ((/give a condition for (.*)$/.exec(msg) || [])[1] || "").split(", ").filter(Boolean);
  for (const n of names) { const el = document.querySelector(`[data-patch="${n}"]`); if (el) el.classList.add("bad"); }
}

function showChecks() {
  const m = S.mesh;
  if (S.errStep) { S.errStep = null; S.errField = null; renderNav(); }
  for (const el of document.querySelectorAll(".field")) el.classList.remove("bad");
  const h4 = m.hours["4"] ?? m.hours[4];
  $("summary").innerHTML = (S.geom ? `<b>${S.geom.summary}</b>; ` : "") +
    `${m.nCells.toLocaleString()} cells, time step ${m.dt.toExponential(3)} s, about ` +
    `${h4 >= 1 ? h4.toFixed(1) + " h" : Math.round(h4 * 60) + " min"} on 4 cores. ${m.fill}. ` +
    `Verdict: <span class="badge ${m.verdict}" style="display:inline-block;width:46px">${m.verdict}</span>`;
  $("checks").innerHTML = compareTable() + m.checks.map((c) =>
    `<div class="check"><span class="badge ${c.status}">${c.status}</span><span><b>${c.name}</b>: ${c.text}</span></div>`).join("");
}

function compareTable() {
  const a = S.mesh, b = S.other;
  if (!a || !b || !$("compare").checked) return "";
  const h = (m) => { const v = m.hours["4"] ?? m.hours[4]; return v >= 1 ? v.toFixed(1) + " h" : Math.round(v * 60) + " min"; };
  const rows = [
    ["cells", (m) => m.nCells.toLocaleString()],
    ["time step (s)", (m) => m.dt.toExponential(4)],
    ["non-orthogonality max (deg)", (m) => m.nonOrth.toFixed(1)],
    ["run time on 4 cores", h],
    ["verdict", (m) => `<span class="badge ${m.verdict}">${m.verdict}</span>`],
  ];
  return `<table class="cmp"><tr><th></th><th>${NAMES[a.mesher]} (colours)</th>` +
    `<th>${NAMES[b.mesher]} (<span class="otherline">lines</span>)</th></tr>` +
    rows.map(([k, f]) => `<tr><td>${k}</td><td>${f(a)}</td><td>${f(b)}</td></tr>`).join("") + "</table>";
}

// ---------- drawing -------------------------------------------------------
const SPECTRAL = [[158, 1, 66], [213, 62, 79], [244, 109, 67], [253, 174, 97], [254, 224, 139],
  [230, 245, 152], [171, 221, 164], [102, 194, 165], [50, 136, 189], [94, 79, 162]];
const SAND = [[250, 246, 236], [240, 214, 150], [214, 160, 70], [150, 95, 30]];
function ramp(stops, t) {
  t = Math.min(1, Math.max(0, t)) * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(t)), f = t - i;
  const a = stops[i], b = stops[i + 1];
  return `rgb(${a.map((x, k) => Math.round(x + f * (b[k] - x))).join(",")})`;
}

function bounds() {
  if (S.user) { const [[x0, y0], [x1, y1]] = S.user.box; return [x0, y0, x1, y1]; }
  const pts = [];
  if (S.geom) { for (const s of S.geom.solids) pts.push(...s); pts.push(...S.geom.fill); }
  if (!pts.length) return [0, 0, 1, 1];
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (const [x, y] of pts) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
  return [x0, y0, x1, y1];
}

function fit() {
  const c = $("canvas"), [x0, y0, x1, y1] = bounds();
  const w = c.clientWidth, h = c.clientHeight, pad = 30;
  const s = Math.min((w - 2 * pad) / Math.max(x1 - x0, 1e-9), (h - 2 * pad) / Math.max(y1 - y0, 1e-9));
  S.view = { s, ox: pad - x0 * s + (w - 2 * pad - (x1 - x0) * s) / 2, oy: h - pad + y0 * s - (h - 2 * pad - (y1 - y0) * s) / 2 };
  draw();
}

function draw() {
  const c = $("canvas"), dpr = window.devicePixelRatio || 1;
  const w = c.clientWidth, h = c.clientHeight;
  if (c.width !== w * dpr || c.height !== h * dpr) { c.width = w * dpr; c.height = h * dpr; }
  const g = c.getContext("2d");
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.clearRect(0, 0, w, h);
  if (!S.view) return;
  const { s, ox, oy } = S.view;
  const X = (x) => ox + x * s, Y = (y) => oy - y * s;
  const dark = matchMedia("(prefers-color-scheme: dark)").matches;
  const mesh = S.mesh;
  if (mesh) {
    const vals = S.colour === "size" ? mesh.size : mesh.alpha;
    let lo = 0, hi = 1;
    if (S.colour === "size") {
      const sorted = [...mesh.size].sort((a, b) => a - b);
      lo = sorted[0]; hi = sorted[Math.floor(0.98 * (sorted.length - 1))];
    }
    const edges = $("edges").checked && s * (mesh.size[0] / 1000) > 3;
    g.lineWidth = 0.5;
    g.strokeStyle = dark ? "rgba(0,0,0,.45)" : "rgba(60,70,80,.45)";
    for (let i = 0; i < mesh.polys.length; i++) {
      const q = mesh.polys[i];
      g.beginPath();
      g.moveTo(X(q[0][0]), Y(q[0][1]));
      for (let k = 1; k < q.length; k++) g.lineTo(X(q[k][0]), Y(q[k][1]));
      g.closePath();
      const t = (vals[i] - lo) / Math.max(hi - lo, 1e-12);
      g.fillStyle = S.colour === "size" ? ramp(SPECTRAL, t) : ramp(SAND, t);
      g.fill();
      if (edges) g.stroke();
    }
    legend(lo, hi);
    if (S.other && $("compare").checked) {
      // only when the cells are big enough on screen to tell the lines apart
      const visible = s * (S.other.size[0] / 1000) > 4;
      if (visible) {
        g.strokeStyle = dark ? "#ff7bd5" : "#c2187a"; g.lineWidth = 0.9;
        for (const q of S.other.polys) { poly(g, q, X, Y); g.stroke(); }
      }
      $("legend").innerHTML += `<div><span class="otherline">━</span> ${NAMES[S.other.mesher]} cell edges` +
        (visible ? "" : " (zoom in to see them)") + "</div>";
    }
    const L = mesh.limit;
    const lx = L.r ?? L.centre[0], ly = L.y ?? L.centre[1];
    g.strokeStyle = dark ? "#fff" : "#000"; g.lineWidth = 2;
    g.beginPath(); g.arc(X(lx), Y(ly), 9, 0, 2 * Math.PI); g.stroke();
  } else if (S.user) {
    g.lineWidth = 0.5; g.strokeStyle = dark ? "rgba(200,210,220,.5)" : "rgba(60,70,80,.45)";
    g.fillStyle = dark ? "#262c33" : "#eef1f4";
    for (const q of S.user.polys) { poly(g, q, X, Y); g.fill(); if (s * 0.004 > 3) g.stroke(); }
    if (S.geom && S.geom.fill) {
      g.fillStyle = dark ? "rgba(214,160,70,.45)" : "rgba(214,160,70,.55)";
      poly(g, S.geom.fill, X, Y); g.fill();
    }
    $("legend").innerHTML = "<div>your mesh (checks run when every patch has a condition)</div>";
  } else if (S.geom && S.geom.fill) {
    g.fillStyle = dark ? "rgba(214,160,70,.45)" : "rgba(214,160,70,.55)";
    poly(g, S.geom.fill, X, Y); g.fill();
    $("legend").innerHTML = "<div>geometry (mesh building…)</div>";
  }
  if (S.user || (S.template === "box" && S.mesh && S.mesh.patches)) drawPatches(g, X, Y, dark);
  if (S.geom) {
    g.strokeStyle = dark ? "#ef6f61" : "#c0392b"; g.lineWidth = 1.5;
    for (const sp of S.geom.solids) { poly(g, sp, X, Y); g.stroke(); }
  }
}

function drawPatches(g, X, Y, dark) {
  const segs = {};
  if (S.mesh && S.mesh.patches) Object.assign(segs, S.mesh.patches);
  else for (const p of S.user.patches) segs[p.name] = p.segments;
  const used = new Set();
  for (const [name, list] of Object.entries(segs)) {
    const t = ((S.values.boundaries || {})[name] || {}).type
      || ((patchList() || []).find((p) => p.name === name) || {}).dflt;
    if (t === "wedge" || t === "empty") continue;
    const hl = S.hl === name;
    let col = BCOL[t] || BCOL.none;
    if (t === "wall" && dark) col = "#d0d6dd";
    used.add(t || "none");
    g.strokeStyle = hl ? (dark ? "#ffff66" : "#ffbf00") : col;
    g.lineWidth = hl ? 6 : 3;
    g.setLineDash(t === "symmetry" ? [6, 4] : []);
    g.beginPath();
    for (const sg of list) { g.moveTo(X(sg[0][0]), Y(sg[0][1])); for (const q of sg.slice(1)) g.lineTo(X(q[0]), Y(q[1])); }
    g.stroke();
  }
  g.setLineDash([]);
  $("legend").innerHTML += [...used].map((t) =>
    `<div><span class="swatch" style="background:${BCOL[t]}"></span>${t === "none" ? "no condition yet" : t}</div>`).join("");
}

function poly(g, pts, X, Y) {
  g.beginPath();
  g.moveTo(X(pts[0][0]), Y(pts[0][1]));
  for (const [x, y] of pts.slice(1)) g.lineTo(X(x), Y(y));
  g.closePath();
}

function legend(lo, hi) {
  const stops = S.colour === "size" ? SPECTRAL : SAND;
  const grad = stops.map((c, i) => `rgb(${c.join(",")}) ${(100 * i / (stops.length - 1)).toFixed(0)}%`).join(",");
  const title = S.colour === "size" ? "cell size, smaller side (mm)" : "material fraction at the start";
  const f = (v) => S.colour === "size" ? v.toFixed(1) : v.toFixed(1);
  $("legend").innerHTML = `<div>${title}</div><div class="bar" style="background:linear-gradient(90deg,${grad})"></div>` +
    `<div class="ends"><span>${f(lo)}</span><span>${f(hi)}${S.colour === "size" ? "+" : ""}</span></div>` +
    `<div style="margin-top:4px">○ cell that sets the time step</div>`;
}

function setupCanvas() {
  const c = $("canvas");
  let drag = null;
  c.addEventListener("wheel", (ev) => {
    ev.preventDefault();
    if (!S.view) return;
    const r = c.getBoundingClientRect(), mx = ev.clientX - r.left, my = ev.clientY - r.top;
    const k = Math.exp(-ev.deltaY * 0.0015);
    S.view.ox = mx - (mx - S.view.ox) * k; S.view.oy = my - (my - S.view.oy) * k; S.view.s *= k;
    S.moved = true;
    draw();
  }, { passive: false });
  c.addEventListener("mousedown", (ev) => { drag = [ev.clientX, ev.clientY]; c.style.cursor = "grabbing"; });
  window.addEventListener("mouseup", () => { drag = null; c.style.cursor = "grab"; });
  window.addEventListener("mousemove", (ev) => {
    if (drag && S.view) {
      S.view.ox += ev.clientX - drag[0]; S.view.oy += ev.clientY - drag[1];
      S.moved = true;
      drag = [ev.clientX, ev.clientY]; draw();
    }
    hover(ev);
  });
  // refit while the user has not zoomed or panned; the view keeps its size
  // changes (checks appearing below it) from cutting the drawing
  new ResizeObserver(() => (S.moved ? draw() : fit())).observe(c);
}

function hover(ev) {
  const c = $("canvas"), r = c.getBoundingClientRect(), hv = $("hover");
  if (!S.view || !S.mesh || ev.clientX < r.left || ev.clientX > r.right || ev.clientY < r.top || ev.clientY > r.bottom) {
    hv.hidden = true; return;
  }
  const x = (ev.clientX - r.left - S.view.ox) / S.view.s, y = (S.view.oy - (ev.clientY - r.top)) / S.view.s;
  const m = S.mesh;
  for (let i = 0; i < m.polys.length; i++) {
    if (inside(x, y, m.polys[i])) {
      hv.hidden = false;
      hv.textContent = `${m.wedge ? "r" : "x"} ${(x * 1000).toFixed(1)} mm, y ${(y * 1000).toFixed(1)} mm: ` +
        `cell ${m.size[i].toFixed(2)} mm, material ${m.alpha[i].toFixed(2)}`;
      return;
    }
  }
  hv.hidden = true;
}

function inside(x, y, q) {
  let c = false;
  for (let i = 0, j = q.length - 1; i < q.length; j = i++) {
    if ((q[i][1] > y) !== (q[j][1] > y) && x < q[i][0] + (y - q[i][1]) * (q[j][0] - q[i][0]) / (q[j][1] - q[i][1])) c = !c;
  }
  return c;
}

// ---------- save and run ---------------------------------------------------
function setupButtons() {
  $("openBtn").onclick = () => {
    $("openPath").value = S.init.yamlPath || "";
    $("exampleList").innerHTML = (S.init.examples || []).map((e) =>
      `<li><a href="#" data-ex="${e.name}">${e.name}</a> <span class="note">${e.text}</span></li>`).join("");
    for (const a of $("exampleList").querySelectorAll("a")) {
      a.onclick = (ev) => { ev.preventDefault(); openYaml({ example: a.dataset.ex }); };
    }
    $("openDlg").showModal();
  };
  $("openGo").onclick = (ev) => { ev.preventDefault(); openYaml({ path: $("openPath").value }); };
  $("saveBtn").onclick = () => {
    $("yamlPath").value = $("yamlPath").value || S.init.yamlPath;
    $("caseDir").value = $("caseDir").value || S.init.caseDir;
    $("saveDlg").showModal();
  };
  $("saveGo").onclick = async (ev) => {
    ev.preventDefault();
    $("saveDlg").close();
    toast("Saving and meshing…");
    const r = await api("/api/save", { config: config(), yamlPath: $("yamlPath").value, caseDir: $("caseDir").value });
    toast(r.error ? "Not saved: " + r.error : `Saved ${r.yaml}\nCase ${r.case}\n${r.mesh}`, 9000);
    if (!r.error) { S.runCase = r.case; S.saved = JSON.stringify(config()); }
  };
  $("runBtn").onclick = async () => {
    const dir = runDir();
    if (!confirm(`Start ./Allrun in\n${dir}\n?\nIt runs in the background; closing this page does not stop it.`)) return;
    goStep("review");
    await startRun();
  };
  for (const el of document.querySelectorAll("input[name=colour]")) {
    el.onchange = () => { S.colour = el.value; draw(); };
  }
  $("edges").onchange = draw;
  $("fitBtn").onclick = () => { S.moved = false; fit(); };
  $("limBtn").onclick = () => {
    if (!S.mesh) return;
    const L = S.mesh.limit, c = $("canvas"), [x0, y0, x1, y1] = bounds();
    const lx = L.r ?? L.centre[0], ly = L.y ?? L.centre[1];
    const w = 0.12 * Math.max(x1 - x0, y1 - y0), s = Math.min(c.clientWidth, c.clientHeight) / w;
    // the cell a little left of and below the middle, so its surroundings show
    S.view = { s, ox: c.clientWidth * 0.35 - lx * s, oy: c.clientHeight * 0.7 + ly * s };
    S.moved = true; draw();
  };
  $("mesher").onchange = () => {
    const f = $("f_mesh_mesher");
    if (f) { f.value = $("mesher").value; f.dispatchEvent(new Event("input")); }
  };
  $("compare").onchange = () => {
    if ($("compare").checked) updateCompare(); else { S.other = null; S.otherReq++; showChecks(); draw(); }
  };
  $("template").onchange = () => {
    // keep the material and run entries; the template's own sections start afresh
    S.template = $("template").value;
    S.values = { case: S.values.case, material: S.values.material, gas: S.values.gas, thermal: S.values.thermal, run: S.values.run };
    S.user = null; S.mesh = null; S.other = null; S.geom = null; S.view = null;
    buildForm(); meshToolbar(); changed(); setTimeout(fit, 300);
  };
}

async function openYaml(body) {
  if (S.saved !== undefined && S.saved !== JSON.stringify(config()) &&
      !confirm("Open another file? Changes not saved are lost.")) return;
  const r = await api("/api/open", body);
  if (r.error) { toast("Not opened: " + r.error, 9000); return; }
  $("openDlg").close();
  S.init.yamlPath = r.yamlPath; S.init.caseDir = r.caseDir;
  $("yamlPath").value = r.yamlPath; $("caseDir").value = r.caseDir; S.runCase = null;
  await applyConfig(r.config);
  toast(`Opened ${r.yamlPath}`);
}

async function poll() {
  clearTimeout(poll.t);
  if (!S.runCase) return;
  const r = await api("/api/status?case=" + encodeURIComponent(S.runCase));
  S.run = r;
  showRun(r);
  if (r.running) poll.t = setTimeout(poll, 3000);
}

// ---------- start ------------------------------------------------------------
// G.4: a configuration (from the start, or Open) into the form
async function applyConfig(cfg) {
  S.template = cfg.template || Object.keys(S.init.schema)[0];
  $("template").value = S.template;
  S.user = null; S.mesh = null; S.other = null; S.geom = null; S.view = null; S.moved = false;
  S.values = { case: cfg.case };
  for (const sec of Object.keys(S.init.schema[S.template])) {
    S.values[sec] = {};
    for (const [k, v] of Object.entries(cfg[sec] || {})) S.values[sec][k] = fmtDefault(v);
  }
  if (cfg.boundaries) {
    S.values.boundaries = {};
    for (const [p, d] of Object.entries(cfg.boundaries)) {
      S.values.boundaries[p] = {};
      for (const [k, v] of Object.entries(typeof d === "object" ? d : { type: d })) S.values.boundaries[p][k] = fmtDefault(v);
    }
  }
  buildForm();
  $("mesher").value = mesherNow();
  meshToolbar();
  S.saved = JSON.stringify(config());
  if (S.template === "userMesh" && (S.values.mesh || {}).file) { await loadMesh(); return; }
  await updateGeometry();
  fit();
  updateMesh();
}

async function main() {
  S.init = await api("/api/init");
  $("template").innerHTML = Object.keys(S.init.schema).map((t) => `<option>${t}</option>`).join("");
  for (const o of $("mesher").options) {
    const info = (S.init.meshers || {})[o.value];
    if (info && !info.ok) { o.disabled = true; o.textContent += " (not found)"; o.title = info.note; }
  }
  setupCanvas();
  v3Init();
  setupButtons();
  window.addEventListener("beforeunload", (ev) => {
    if (S.saved !== undefined && S.saved !== JSON.stringify(config())) { ev.preventDefault(); ev.returnValue = ""; }
  });
  await applyConfig(S.init.config);
  viewMode();
}
main();
