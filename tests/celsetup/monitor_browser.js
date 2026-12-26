// Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
// WP UI.7: the Run panel of the setup GUI in a headless browser.
//   node tests/celsetup/monitor_browser.js http://127.0.0.1:PORT CASEDIR
const { chromium } = require("playwright");
const url = process.argv[2], dir = process.argv[3];
const fails = [];
function check(ok, msg) { console.log((ok ? "PASS  " : "FAIL  ") + msg); if (!ok) fails.push(msg); }
(async () => {
  const b = await chromium.launch();
  const p = await b.newPage({ viewport: { width: 1400, height: 900 } });
  const errs = [];
  p.on("pageerror", (e) => errs.push(e.message));
  await p.goto(url);
  await p.waitForFunction(() => typeof S !== "undefined" && S.init && document.querySelector(".stepBtn"));
  await p.click(".stepBtn[data-step=review]");
  await p.fill("#rvCase", dir);
  await p.click("#rvStart");
  await p.waitForFunction(() => /running/.test(document.getElementById("runState").textContent)
    && S.run && S.run.writes.length >= 2, null, { timeout: 120000 });
  const st = await p.textContent("#runState");
  const bar = await p.$eval("#runBar", (e) => parseFloat(e.style.width));
  const tail = await p.textContent("#runTail");
  check(/t = .* of .* s \(/.test(st) && bar > 0 && /Time = /.test(tail), `panel: '${st.split("\n")[0]}', bar ${bar} %, log shown`);
  const drawn = await p.$eval("#runPlot", (c) => {
    const d = c.getContext("2d").getImageData(0, 0, c.width, c.height).data;
    let n = 0; for (let i = 3; i < d.length; i += 4) if (d[i] > 0) n++; return n;
  });
  check(drawn > 500, `plot drawn (${drawn} pixels)`);
  await p.click("#rvStop");
  await p.waitForFunction(() => /stopped/.test(document.getElementById("runState").textContent), null, { timeout: 60000 })
    .catch(() => {});
  check(/stopped/.test(await p.textContent("#runState")), `Stop button: '${(await p.textContent("#runState")).split("\n")[0]}'`);
  check(errs.length === 0, `no script errors (${errs.join("; ")})`);
  await b.close();
  console.log(fails.length ? "FAILED: " + fails.join("; ") : "ALL PASS");
  process.exit(fails.length ? 1 : 0);
})();
