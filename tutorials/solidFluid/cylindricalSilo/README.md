# cylindricalSilo: wheat and the air in its pores

The small flat-bottomed silo of `solid/cylindricalSilo` (0.2 m across, wheat to 0.5 m,
60 mm central outlet) with the air in the pores of the wheat (version 2). As grains
dilate over the outlet they draw air in; the pore pressure falls below atmospheric and
its upward gradient holds them back. With 4 mm wheat kernels the pores are wide and the
effect is small, as Crewdson, Ormond and Nedderman (1977) predict for coarse grains: this
case shows the gas coupling in a silo and checks that it stays out of the way when it
should (WP CS.1, decision 0146). For a strongly air-impeded discharge see
`airImpededHopper` (0.2 mm sand).

## What this case teaches

- A gas run is the dry case plus one file, `constant/gasProperties`, and the field `p`. The
  solid part stays the same.
- For 4 mm wheat the air changes the rate by 1 %, less than the scatter of this mesh. An effect
  smaller than the scatter cannot be read from one run; the gas gradient at the outlet shows it
  better.

More: [gas in the pores](../../LESSONS.md#gas-in-the-pores), [judging a
result](../../LESSONS.md#judging-a-result).

## Setup

| | |
| --- | --- |
| Silo, fill, mesh, material, walls | as `solid/cylindricalSilo` (wheat of `coutoHopper`, mu(I); coarse mesh 1,958 cells) |
| Gas | air at 20 C, `model poreGas`, drag law `ergunWenYu`, grains 4 mm, kernels 1380 kg/m3 (gas fraction 0.38), two-way coupled (`constant/gasProperties`) |
| Gas boundaries | atmospheric (gauge 0, `fixedValue`) at the open top and the outlet; wall and floor carry no gas (`zeroGradient`) (`0.orig/p`) |

![Mesh](mesh.png)

The only differences from the dry case are `constant/gasProperties` and `0.orig/p`.

## Numerics

- The solid as in `solid/cylindricalSilo`: Lagrange step plus remap, wedge, Mohr-Coulomb
  with mu(I) and `flowImpedance`, settling with the outlet closed to 0.4 s.
- After each solid step the pore pressure is solved implicitly over the same step (WP F.2,
  decision 0127): gas mass balance with the Ergun/Wen-Yu mobility at each face, Newton
  iterations to `pTolerance` 1e-4 Pa (decision 0141). The gas mass is conserved to
  round-off.
- Coupling (decision 0128): sigma is the effective stress; the grains feel -grad p, and
  their volume change and motion carry and squeeze the gas. Void cells are at the
  atmosphere's pressure (decision 0129).
- Range of validity (decision 0135): the bed stays packed; the lift check in
  `log.celFoam` (`Gas lift:`) reads 0 % here.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc
cd tutorials/solidFluid/cylindricalSilo
./Allrun          # coarse mesh on 4 processors, about 35 minutes
python3 plot.py   # wallStress.png, discharge.png, snapshots.png, silo.txt
./Allclean
```

`plot.py` compares with the dry run when `../../solid/cylindricalSilo/silo.txt` exists.

## Expected results

Coarse mesh, run of 2026-12-25 with celFoam 2.3.0.

![Discharge](discharge.png)

The pore pressure stays within a few pascals of atmospheric (figure below); the mean gas
gradient across the bottom row over the outlet is -111 Pa/m, 1.3 % of the bulk weight
rho_b g. Crewdson et al. (1977) replace g by g + (1/rho_b) dp/dz at the outlet
(Barletta et al. 2003, eq. 3), which gives 0.993 of the dry rate.

| Rate (kg/s) | 0.5 to 0.95 s | 0.95 to 1.4 s |
| --- | --- | --- |
| Dry (`solid/cylindricalSilo`) | 0.886 | 0.865 |
| With air (this case) | 0.927 | 0.832 |
| Hot, with air (`solidFluidThermal/cylindricalSilo`) | 0.890 | 0.834 |

From 0.7 to 1.4 s the run with air gives 0.860 kg/s, 0.98 of the dry 0.880, against
Crewdson's 0.993. The rates of single windows differ by 4 to 5 % in both directions: that is the
scatter of the coarse outlet (six cells across its radius), not an effect of the air. Up to
celFoam 2.2 the rate of this case jumped by a fifth after 0.95 s; with the defaults of 2.3.0 it
does not.

![Grain speed and gas pressure](snapshots.png)

Wall stress at rest as in the dry silo (Janssen K 0.43 within 2.5 % up to 0.30 m, wall
friction fully mobilised); in discharge the switch-like peak near 0.14 m as in the dry
silo.

![Wall normal stress](wallStress.png)

Mass is conserved to 1e-14 kg.
