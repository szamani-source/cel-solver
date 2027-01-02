// Author: Sia Zamani, first version 2026-11-22, celFoam 2.4.0 of 2026-12-31
/* celFoam user manual: builds the side menu, the on-page contents and the
   previous/next links from one list (NAV), and renders the equations with the
   KaTeX copy in assets/katex. Pages stay readable without JavaScript; this only
   adds navigation and typesetting. tests/test_manual.sh checks that NAV and the
   files in docs/manual agree. */

var NAV = [
    { group: "Start here", pages: [
        ["index.html", "Home"],
        ["install.html", "Installation"],
        ["quickstart.html", "Quick start"]
    ]},
    { group: "Using celFoam", pages: [
        ["case-setup.html", "Case setup reference"],
        ["meshing.html", "Meshing guide"],
        ["setup-tool.html", "Setup tool (celSetup)"]
    ]},
    { group: "Theory and models", pages: [
        ["theory-equations.html", "Equations and numerics"],
        ["theory-materials.html", "Material models"],
        ["theory-bodies.html", "Bodies and contact"],
        ["theory-gas.html", "Gas in the pores and the void"],
        ["theory-thermal.html", "Temperature"],
        ["assumptions.html", "Assumptions and limits"]
    ]},
    { group: "Tutorials", pages: [
        ["tutorials.html", "Overview of the tutorials"]
    ]},
    { group: "Tutorials: solid only", pages: [
        ["tut-smokeBox.html", "smokeBox"],
        ["tut-siloDischarge.html", "siloDischarge"],
        ["tut-siloCohesion.html", "siloCohesion"],
        ["tut-siloFed.html", "siloFed"],
        ["tut-stlSilo.html", "stlSilo"],
        ["tut-stlHopper.html", "stlHopper"],
        ["tut-coutoHopper.html", "coutoHopper"],
        ["tut-coutoHopperFed.html", "coutoHopperFed"],
        ["tut-conicalSilo.html", "conicalSilo"],
        ["tut-largeSilo.html", "largeSilo"],
        ["tut-flatBottomedBin.html", "flatBottomedBin"],
        ["tut-wedgeHopper.html", "wedgeHopper"],
        ["tut-setupPlaneTank.html", "setupPlaneTank"],
        ["tut-importedMesh.html", "importedMesh"],
        ["tut-squareSilo3D.html", "squareSilo3D"],
        ["tut-clusterRun.html", "clusterRun"],
        ["tut-compactionColumn.html", "compactionColumn"],
        ["tut-stripFooting.html", "stripFooting"],
        ["tut-fallingBlock.html", "fallingBlock"],
        ["tut-deformablePad.html", "deformablePad"],
        ["tut-adhesivePile.html", "adhesivePile"],
        ["tut-directShear.html", "directShear"],
        ["tut-rigidBodyMotion.html", "rigidBodyMotion"],
        ["tut-cylindricalSilo-solid.html", "cylindricalSilo"]
    ]},
    { group: "Tutorials: solid and gas", pages: [
        ["tut-ergunPackedBed.html", "ergunPackedBed"],
        ["tut-consolidatingColumn.html", "consolidatingColumn"],
        ["tut-fluidisationOnset.html", "fluidisationOnset"],
        ["tut-airImpededHopper.html", "airImpededHopper"],
        ["tut-fluidisedDamBreak.html", "fluidisedDamBreak"],
        ["tut-cylindricalSilo-solidFluid.html", "cylindricalSilo"]
    ]},
    { group: "Tutorials: solid, gas and temperature", pages: [
        ["tut-hotAirPackedBed.html", "hotAirPackedBed"],
        ["tut-movingBedHeatedWall.html", "movingBedHeatedWall"],
        ["tut-heatedAirChannel.html", "heatedAirChannel"],
        ["tut-hotSiloDischarge.html", "hotSiloDischarge"],
        ["tut-heatedMetalPunch.html", "heatedMetalPunch"],
        ["tut-cylindricalSilo-solidFluidThermal.html", "cylindricalSilo"]
    ]},
    { group: "Validation", pages: [
        ["validation-couto.html", "Couto silo (main validation)"],
        ["validation-cylindrical-silo.html", "Cylindrical silo, three modes"],
        ["validation.html", "All validation cases"]
    ]},
    { group: "Reference", pages: [
        ["faq.html", "FAQ and known issues"],
        ["references.html", "References"]
    ]}
];

(function ()
{
    "use strict";

    var here = location.pathname.split("/").pop() || "index.html";

    function el(tag, attrs, text)
    {
        var e = document.createElement(tag);
        for (var k in attrs) { e.setAttribute(k, attrs[k]); }
        if (text) { e.textContent = text; }
        return e;
    }

    // ---- theme: follow the system, with a manual override kept per browser ----
    function storedTheme()
    {
        try { return localStorage.getItem("celManualTheme"); } catch (e) { return null; }
    }

    function applyTheme(t)
    {
        if (t) { document.documentElement.setAttribute("data-theme", t); }
        else { document.documentElement.removeAttribute("data-theme"); }
    }

    applyTheme(storedTheme());

    function build()
    {
        var flat = [];
        NAV.forEach(function (g) { g.pages.forEach(function (p) { flat.push(p); }); });

        // ---- side menu ----
        var side = el("nav", { "class": "side", "aria-label": "Manual contents" });
        var brand = el("a", { "class": "brand", href: "index.html" }, "celFoam manual");
        side.appendChild(brand);
        side.appendChild(el("p", { "class": "tagline" },
            "Explicit Coupled Eulerian-Lagrangian solver for bulk solids, on OpenFOAM v2512"));

        NAV.forEach(function (g)
        {
            side.appendChild(el("div", { "class": "group" }, g.group));
            var ul = el("ul");
            g.pages.forEach(function (p)
            {
                var li = el("li");
                var a = el("a", { "class": "page" + (p[0] === here ? " current" : ""), href: p[0] }, p[1]);
                li.appendChild(a);
                if (p[0] === here)
                {
                    var heads = document.querySelectorAll("main h2[id]");
                    if (heads.length)
                    {
                        var toc = el("div", { "class": "toc" });
                        heads.forEach(function (h)
                        {
                            toc.appendChild(el("a", { href: "#" + h.id }, h.textContent));
                        });
                        li.appendChild(toc);
                    }
                }
                ul.appendChild(li);
            });
            side.appendChild(ul);
        });

        var tbtn = el("button", { "class": "theme-toggle", type: "button" }, "Light / dark");
        tbtn.addEventListener("click", function ()
        {
            var dark = document.documentElement.getAttribute("data-theme") === "dark"
                || (!document.documentElement.getAttribute("data-theme")
                    && window.matchMedia("(prefers-color-scheme: dark)").matches);
            var next = dark ? "light" : "dark";
            applyTheme(next);
            try { localStorage.setItem("celManualTheme", next); } catch (e) { /* private window */ }
        });
        side.appendChild(tbtn);

        // ---- top bar for narrow screens ----
        var bar = el("div", { "class": "topbar" });
        var mbtn = el("button", { type: "button", "aria-label": "Open the menu" }, "Menu");
        mbtn.addEventListener("click", function () { document.body.classList.toggle("menu-open"); });
        bar.appendChild(mbtn);
        bar.appendChild(el("a", { href: "index.html" }, "celFoam manual"));

        document.body.insertBefore(side, document.body.firstChild);
        document.body.insertBefore(bar, document.body.firstChild);

        side.addEventListener("click", function (ev)
        {
            if (ev.target.tagName === "A") { document.body.classList.remove("menu-open"); }
        });

        // ---- previous / next ----
        var i = -1;
        flat.forEach(function (p, k) { if (p[0] === here) { i = k; } });
        var main = document.querySelector("main");
        if (main && i >= 0)
        {
            var pager = el("div", { "class": "pager" });
            if (i > 0)
            {
                var pa = el("a", { "class": "prev", href: flat[i - 1][0] });
                pa.appendChild(el("small", {}, "Previous"));
                pa.appendChild(document.createTextNode(flat[i - 1][1]));
                pager.appendChild(pa);
            }
            if (i < flat.length - 1)
            {
                var na = el("a", { "class": "next", href: flat[i + 1][0] });
                na.appendChild(el("small", {}, "Next"));
                na.appendChild(document.createTextNode(flat[i + 1][1]));
                pager.appendChild(na);
            }
            main.appendChild(pager);
        }

        // ---- wide tables scroll sideways on phones ----
        document.querySelectorAll("main table").forEach(function (t)
        {
            if (t.parentNode.classList && t.parentNode.classList.contains("table-wrap")) { return; }
            var w = el("div", { "class": "table-wrap" });
            t.parentNode.insertBefore(w, t);
            w.appendChild(t);
        });

        // ---- equations ----
        if (window.renderMathInElement)
        {
            window.renderMathInElement(document.querySelector("main"), {
                delimiters: [
                    { left: "$$", right: "$$", display: true },
                    { left: "\\(", right: "\\)", display: false }
                ],
                throwOnError: false
            });
        }
    }

    if (document.readyState === "loading") { document.addEventListener("DOMContentLoaded", build); }
    else { build(); }
})();
