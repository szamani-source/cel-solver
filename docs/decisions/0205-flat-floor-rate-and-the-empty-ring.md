# 0205: Why a flat floor empties too fast, and the outlet to draw

Date: 2026-12-29. Status: accepted (texts only). Follow-up of 0185.

## Context

Sia (2026-12-29): "I keep getting faster flowrates when compared to the literature/experiments. why?", for flat floors.
The texts gave one reason, the empty edge of an outlet in real grains. That explains the wheat silo (grain 4 mm, outlet
60 mm) and not the 3D sand silo (1 mm, 120 mm), which is 38 % too fast although its edge counts for 3 %.

## Findings

1. **The empty ring.** Beverloo's law is W = C rho sqrt(g) (D - k d)^2.5 with k = 1.5: grains do not pass close to the
   edge. A continuum fills the whole outlet, so it is faster by (1 - 1.5 d/D)^-2.5: 1.30 for an outlet of 15 grains,
   1.08 for 50, 1.04 for 100. Staron et al. 2014 (arXiv 1306.6279) find the same in 2D: k = 2.17 for discs, 0.56 for a continuum.
2. **Thin shear bands.** A real band is 10 to 20 grains wide, ours one or two cells. The core over the outlet is held back
   too little, and less on finer cells: C = 0.80, 0.85 and 0.98 with 3, 6 and 12 cells across the outlet radius (sand,
   1 mm, 0185). With grains of 4 mm the mu(I) friction is higher and the rate hardly depends on the mesh (+3 %).
3. **Air**, when it is left out: 0.2 mm sand flows 16 % slower with it, 4 mm grains the same (`airImpededHopper`).

For the wheat silo the rate is what continuum theory gives, not more: the hour-glass theory, with the sand sliding on
itself in a funnel of 30 to 60 degrees, gives 1.55 to 1.68 kg/s
(`tools/silo_reference.py --hopper 45 --cone --phi 30.17 --delta_w 30.17 --rho 856 --D 0.06`), celFoam 1.43 to 1.47,
Beverloo 1.05.

**Test of the remedy.** `cylindricalSilo` on the coarse mesh with an outlet of 54 mm (1.5 d less) and the same number of cells:

| Outlet in the model | Rate, 0.7 to 1.1 s | Against Beverloo for 60 mm (1.054 kg/s) |
| --- | --- | --- |
| 60 mm | 1.435 kg/s | +36 % |
| 54 mm | 1.115 kg/s | +6 %, inside the band of 1.00 to 1.18 |

## Decision

The texts name the three causes and the remedy: draw a flat outlet 1.5 grain diameters smaller when it is up to about 50
grains wide; for finer grains calibrate on one measured rate, with the same number of cells across the outlet in all
runs. The tutorials keep the real outlet, so their numbers stay. A setting that leaves the ring out by itself is offered
to Sia, not built.

## Consequences

No change of the solver or of a check. One run, one silo: a second grain size would show how far the remedy carries.
