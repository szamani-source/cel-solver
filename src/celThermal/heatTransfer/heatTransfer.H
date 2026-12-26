/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-26, celFoam 2.3.0 of 2026-12-26

Class
    Foam::heatTransfer

Description
    Temperature in the granular material (version 2 temperature work, T
    series, decision 0136). Library celThermal, called by the celFoam
    driver after the gas solve.

    WP T.1: conduction in the grains of a bed that may move but is not yet
    carried by the remap (T.2). Per cell the energy is C T with the heat
    capacity C = rho c V, rho the bulk density of the solid (alpha times
    the material density, phi_s rho_s). The explicit finite-volume update

        C_P (T_P' - T_P) = dt sum_f k_f |S_f| (n . grad T)_f

    uses the over-relaxed non-orthogonal split of OpenFOAM's corrected
    Laplacian:

        (n . grad T)_f = (T_N - T_P) delta_f + c_f . (grad T)_f,
        delta_f = 1/max(n . d, 0.05 |d|),  c_f = n - delta_f d,

    with grad T the Gauss gradient (linear face values), so that a linear
    temperature is reproduced exactly on non-orthogonal parallelogram cells.
    k_f = k min(a_P, a_N), a the material fraction (1 without a free
    surface): empty cells neither store nor conduct heat.

    Boundaries come from the patch types in 0/T:
      fixedValue (and any type that fixes the value): Dirichlet, with the
          non-orthogonal correction from the cell gradient;
      zeroGradient: adiabatic;
      fixedGradient: heat flux q = k gradient into the material (gradient =
          dT/dn on the outward normal);
      processor, cyclic: as interior faces.

    The step is sub-cycled if the solid step ever exceeds half the explicit
    conduction limit min_P C_P / sum_f k_f |S_f| delta_f (about 20 s on
    4 mm cells of sand; it does not happen in practice). The heat that
    crosses the boundaries is summed (heatIn) so that the energy balance can
    be checked to round-off.

    constant/thermalProperties:

        model        equilibrium;   // none | equilibrium (T.1) |
                                    // twoTemperature (T.4, field Tg)
        c            830;           // specific heat of the grains [J/(kg K)]
        conductivity constant;      // constant | zehnerSchlunder (T.3)
        k            0.25;          // bed conductivity [W/(m K)] (constant)
        kParticle    3;             // zehnerSchlunder: grain material [W/(m K)]
        kGas         0.02569;       // zehnerSchlunder: gas [W/(m K)], air 20 C
        rhoP         2650;          // zehnerSchlunder: grain density [kg/m^3]
        walls                       // optional, overrides the 0/T patch type
        {
            hot  { h 50; Tinf 350; }   // convective (film + half cell)
            side { q 1000; }           // heat flux into the material [W/m^2]
        }

    WP T.3: zehnerSchlunder takes the packing of the filled part,
    phi_s = rho/(alpha rhoP), per cell (Zehner and Schluender 1970 as split
    by Kuipers et al. 1992; docs/spec/thermal-references.md); faces use the
    harmonic mean of the two cells. Convective walls put the film 1/h and
    the half cell 1/(k delta) in series (no non-orthogonal correction).
        limiter      MC;            // remap limiter of T (T.2, T.6), as rho,
                                    // U and sigma; superbee keeps fronts
                                    // sharper but steps smooth profiles
        voidT        293.15;        // written in empty cells [K] (T.2)

    WP T.4: with the pore gas, equilibrium adds the gas heat capacity and
    carries T with the gas flow; twoTemperature gives the gas its own Tg
    (conducted with (1 - sqrt(phi_s)) kGas, carried upwind with the total
    gas mass flux, exchanging heat with the grains by Gunn (1978), exact per
    cell). Keywords cGas (1006 J/(kg K)) and TgVoid (voidT): the gas
    temperature held in the void of a poreGas case.

    WP T.2: T moves with the material. The solid's remap carries it mass
    weighted (eulerianSolid::addPassenger), so sum m c T is conserved; an
    emptied cell holds no heat (voidT is only what is written there); open
    outlets carry out m c T of the cell, open inlets bring material at the
    inlet patch value of 0/T.

    WP T.2b: immersed STL walls and bodies: heat is stored in the open
    volume and conducted through the open face area (covered cells hold
    none); the solid mixes T by mass with its small cut cells and gives
    covered cells ghost values. STL walls are adiabatic.

    WP T.7: with the pore gas, variableGas yes (default no) makes the gas
    an ideal gas at its own temperature (Tg, or T with equilibrium): rho_g
    = (p0 + p)/(R Tg), mu(Tg) Sutherland, kGas scaled by Sutherland's law
    for the conductivity of air (S = 194 K) from its value at the case
    temperature (gasProperties T). After each heat step the gas pressure
    of every cell follows its temperature at constant gas mass
    (poreGas::setGasTemperature). The gas heat capacity stays c_g (the
    pressure work is neglected, low Mach number).

        variableGas    yes;         // gas density, viscosity, conductivity
                                    // from the gas temperature (T.7)
        plasticHeating 0.9;         // beta: share of the plastic work that
                                    // heats the grains (T.7, default 0)

    plasticHeating beta adds beta sigma : d(epsP) per unit material volume
    in each step's Lagrange update (the stress after the update; for an
    associated von Mises material sigma_y d(epsPEq)): the Taylor-Quinney
    coefficient, about 0.9 for metals; for sand the frictional work. The
    solid adds the work up where it updates the stress, so that the turning
    of the plastic strain tensor with the material does not count
    (decision 0189).

    With no file, or model none, nothing is created and every v1 and v2
    result is unchanged bit for bit.

SourceFiles
    heatTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef celThermal_heatTransfer_H
#define celThermal_heatTransfer_H

#include "eulerianSolid.H"
#include "IOdictionary.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "autoPtr.H"

namespace Foam { class poreGas; }

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class heatTransfer Declaration
\*---------------------------------------------------------------------------*/

class heatTransfer
{
    // Private Data

        eulerianSolid& solid_;

        //- The pore gas, or null (WP T.4); its gas properties follow the
        //  temperature with variableGas (WP T.7)
        poreGas* gas_;

        const fvMesh& mesh_;

        IOdictionary dict_;

        word model_;

        //- Specific heat of the grains [J/(kg K)]
        scalar c_;

        //- Bed conductivity model and value [W/(m K)]
        word conductivity_;
        scalar k_;

        //- Zehner-Schluender inputs (WP T.3): gas and particle
        //  conductivity [W/(m K)], particle density [kg/m^3]
        scalar kGas_;
        scalar kParticle_;
        scalar rhoP_;

        //- Temperature of the grains [K]
        volScalarField T_;

        //- Heat that entered through the boundaries since the start [J]
        scalar heatIn_;

        //- Thermal energy at the start of this run [J]
        scalar energy0_;

        //- Heat carried in by material through inlets less that carried
        //  out through outlets, since the start [J] (WP T.2)
        scalar carriedIn_;

        //- Temperature before the remap (outlet faces carry it out)
        scalarField TOld_;

        //- Heat capacity of the gas before it moves in this step [J/K]
        scalarField CgOld_;

        //- Remap limiter of T and the value written in empty cells
        word limiter_;
        scalar voidT_;

        //- Bed conductivity per cell [W/(m K)] (written as kBed with
        //  zehnerSchlunder)
        volScalarField kCell_;

        //- Wall heat transfer per patch (WP T.3)
        enum wallKind { NONE, CONVECTIVE, FLUX };
        List<wallKind> wallType_;
        scalarList wallH_;
        scalarList wallTinf_;
        scalarList wallQ_;

        //- Gas (WP T.4): specific heat [J/(kg K)], the atmosphere's
        //  temperature in void cells (poreGas), gas temperature (model
        //  twoTemperature) and the gas part of the bed conductivity
        scalar cg_;
        scalar TgVoid_;
        autoPtr<volScalarField> Tg_;
        volScalarField kGasCell_;

        //- Sub-cycles used in the last step (conduction, gas advection)
        label nSub_;
        label nSubAdv_;

        //- Gas properties from the gas temperature (WP T.7)
        Switch variableGas_;

        //- Share of the plastic work that heats the grains (WP T.7) and the
        //  plastic heat since the start [J]
        scalar beta_;
        scalar plasticHeat_;

        //- Heat capacity [J/K] and material volume [m^3] per cell at the
        //  start of the step (plasticHeating)
        scalarField CPre_;
        scalarField VMat_;


    // Private Member Functions

        //- Material fraction per cell (alpha, or 1 without a free surface)
        tmp<scalarField> fill() const;

        //- Face area open to the material (immersed walls cut it)
        tmp<surfaceScalarField> openArea() const;

        //- The same as a field with processor halos (all: 1 everywhere,
        //  for the gas, which fills the cell)
        tmp<volScalarField> fillField(const bool all = false) const;

        //- Twice the explicit limit of one conduction problem
        scalar stableDeltaT
        (
            const volScalarField& kF,
            const volScalarField& aVol,
            const scalarField& C
        ) const;

        //- Explicit conduction step of one field; returns the heat in
        //  through non-coupled boundaries [J] (walls: thermalProperties
        //  walls apply)
        scalar conduct
        (
            volScalarField& Tfield,
            const volScalarField& kF,
            const volScalarField& aVol,
            const scalarField& C,
            const bool walls,
            const scalar dt
        );

        //- Heat the atmosphere brings into the void cells of a poreGas case
        //  with the gas that holds them at its pressure [J] (WP F.11)
        scalar atmosphereHeat
        (
            const volScalarField& Tfield,
            const surfaceScalarField& F,
            const scalarField& Cg,
            const scalar dt
        ) const;

        //- Heat carried by the gas, upwind; returns heat in [J]
        scalar advect
        (
            volScalarField& Tfield,
            const surfaceScalarField& F,
            const scalarField& C,
            const scalar dt
        );

        //- Grain-gas exchange (Gunn), implicit (WP T.4), with the grain
        //  and gas heat capacities per cell
        void exchange
        (
            const scalar dt,
            const scalarField& Cs,
            const scalarField& Cg
        );

        //- Sub-cycles for a step dt against the explicit limit dtc
        static label nSubCycles(const scalar dt, const scalar dtc);

        bool twoT() const noexcept { return model_ == "twoTemperature"; }

        //- Bed conductivity per cell from the current packing
        void correctK();

        //- Gas conductivity per cell [W/(m K)] (WP T.7)
        tmp<scalarField> kGasField() const;



public:

    // Constructors

        heatTransfer
        (
            eulerianSolid& solid,
            const IOobject& io,
            poreGas* gas = nullptr
        );

        //- Null without constant/thermalProperties or with model none
        static autoPtr<heatTransfer> New
        (
            eulerianSolid& solid,
            poreGas* gas = nullptr
        );

        heatTransfer(const heatTransfer&) = delete;
        void operator=(const heatTransfer&) = delete;


    // Member Functions

        const volScalarField& T() const noexcept { return T_; }

        scalar c() const noexcept { return c_; }

        //- Heat capacity of the grains per cell, rho c V [J/K]
        tmp<scalarField> capacity() const;

        //- Heat capacity of the gas per cell, phi_g rho_g c_g V [J/K]
        tmp<scalarField> gasCapacity() const;

        //- Total thermal energy sum C T [J] (all processors)
        scalar energy() const;

        //- Heat that entered through the boundaries [J] (all processors)
        scalar heatIn() const noexcept { return heatIn_; }

        //- Explicit conduction limit [s] (all processors)
        scalar stableDeltaT() const;

        //- Call before the solid's Lagrange step: keeps the heat capacity
        //  and the material volume (WP T.7, plasticHeating)
        void beforeLagrange();

        //- Call before the solid's remap: adds the plastic heat of the
        //  Lagrange step (WP T.7) and keeps T for the outlet faces
        void beforeRemap();

        //- The gas temperature: Tg (twoTemperature) or T (WP T.7)
        const volScalarField& gasTemperature() const
        {
            return twoT() ? Tg_() : T_;
        }

        //- The gas properties follow the gas temperature (WP T.7)
        bool variableGas() const noexcept { return variableGas_; }

        //- Plastic heat since the start [J] (all processors)
        scalar plasticHeat() const noexcept { return plasticHeat_; }

        //- Call after the solid's remap (which carries T, mass weighted):
        //  counts the heat carried through outlets and inlets and sets
        //  empty cells to voidT
        void afterRemap();

        //- Heat carried in through inlets less out through outlets [J]
        scalar carriedIn() const noexcept { return carriedIn_; }

        //- Advance the temperature over dt
        void solve(const scalar dt);

        //- Print energy, heat in and their balance
        void report() const;

        //- Write the energy bookkeeping to <time>/uniform/heatTransfer
        //  (restart, WP CS.1)
        void writeState() const;

        //- Read it back if the start time has one
        void readState();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
