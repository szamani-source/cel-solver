/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31

Class
    cel::constitutive::PointDriver

Description
    Single-point material test driver (WP CAL.1, decision 0218). Loads one
    material point of any kernel model along a laboratory path: isotropic
    compression, oedometer, drained or undrained triaxial compression and
    extension, drained (constant normal stress) or constant-volume simple
    shear, or any mix of strain and stress control per component. The same
    kernel celFoam calls in every cell, so an entry fitted here behaves the
    same in a celFoam case.

    Each increment prescribes some strain components and some stress
    components (Voigt order xx, yy, zz, xy, yz, zx; engineering shear
    strain; stress positive in tension). The free strain components are
    found by Newton iteration with a finite-difference Jacobian, starting
    from the elastic predictor, so no model needs a tangent operator. This
    is the algorithm of prototype/constitutive/driver.py (mixed_step), with
    a tighter default tolerance.

    A test is a list of stages that share the state: a stage of
    nSteps equal increments. Strain entries of a stage are changes over the
    stage; stress entries are values at its end (reached linearly). Stress
    components that a stage holds (radial stress of a triaxial stage,
    normal stress of a drained simple shear stage) keep their value at the
    start of the stage.

    The closed forms at the end of this file are the textbook results the
    driver is checked against (tests/test_point_test.sh) and that
    celPointTest prints beside each stage.

SourceFiles
    celPointDriver.C
\*---------------------------------------------------------------------------*/

#ifndef celPointDriver_H
#define celPointDriver_H

#include "celConstitutiveKernel.H"

#include <string>
#include <vector>

namespace cel
{
namespace constitutive
{

//- State of the material point
struct PointState
{
    //- Stress [Pa], tension positive
    Voigt sigma = {0, 0, 0, 0, 0, 0};

    //- Total strain since the start of the test (engineering shear)
    Voigt eps = {0, 0, 0, 0, 0, 0};

    //- History variables of the model
    History h;

    //- Time [s]
    double time = 0;
};


//- One increment with mixed control
struct MixedIncrement
{
    //- Strain increment of the strain-controlled components
    Voigt deps = {0, 0, 0, 0, 0, 0};

    //- True: strain controlled; false: the stress is to reach sigTarget
    bool strainControl[6] = {true, true, true, true, true, true};

    //- Target stress of the stress-controlled components at the step end
    Voigt sigTarget = {0, 0, 0, 0, 0, 0};

    //- Time step [s] (rate-dependent models)
    double dt = 1;
};


//- Kind of a stage
enum class StageType
{
    isotropic,      // pressure (stress control) or volumetricStrain
    oedometer,      // axial (zz) strain or stress, other strains zero
    triaxial,       // axial strain; drained: radial stress held,
                    // undrained: constant volume
    simpleShear,    // gamma_xy; drained: sigma_yy held, eps_yy free,
                    // undrained: eps_yy = 0; eps_xx = eps_zz = 0
    mixed           // any control per component
};

//- Stage type from its dictionary word; throws std::invalid_argument
StageType stageTypeFromName(const std::string& name);

//- Dictionary word of a stage type
const char* stageTypeName(StageType t);


//- One stage of a test
struct Stage
{
    StageType type = StageType::triaxial;

    //- Number of equal increments
    int nSteps = 100;

    //- Duration [s]; dt = duration/nSteps
    double duration = 100;

    //- triaxial and simpleShear: drained (stress held) or undrained
    //  (constant volume)
    bool drained = true;

    //- isotropic, oedometer: true if the end value is a stress
    bool stressControlled = false;

    //- Change of the driving strain over the stage (isotropic: volumetric
    //  strain, oedometer and triaxial: eps_zz, simpleShear: gamma_xy)
    double strain = 0;

    //- End value of the driving stress (isotropic: pressure, compression
    //  positive; oedometer: sigma_zz, tension positive) [Pa]
    double stress = 0;

    //- mixed: control per component, strain change and stress end value
    bool strainControl[6] = {true, true, true, true, true, true};
    Voigt mixedStrain = {0, 0, 0, 0, 0, 0};
    Voigt mixedStress = {0, 0, 0, 0, 0, 0};
};


//- Increments of a stage from the state at its start
std::vector<MixedIncrement> stageIncrements
(
    const Stage& stage,
    const PointState& start
);


//- The driver
class PointDriver
{
    const Model& model_;
    double K_;
    double G_;
    double tol_;
    int maxIter_;

public:

    //- tol: relative tolerance on the stress of stress-controlled
    //  components (scale: largest stress magnitude, at least 1 Pa)
    PointDriver(const Model& model, double tol = 1e-12, int maxIter = 50);

    //- One increment: updates s (stress, strain, history, time) and
    //  returns the number of Newton iterations. Throws std::runtime_error
    //  if the iteration does not converge.
    int step(const MixedIncrement& inc, PointState& s) const;

    //- All increments of a stage; appends the state after every increment
    //  to out (if not null)
    void runStage
    (
        const Stage& stage,
        PointState& s,
        std::vector<PointState>* out = nullptr
    ) const;
};


// Derived quantities

//- Pressure p = -tr(sigma)/3 [Pa], compression positive
double pressure(const Voigt sigma);

//- Deviatoric stress q = sqrt(3 J2) [Pa]
double deviatoricStress(const Voigt sigma);

//- Volumetric strain tr(eps), expansion positive
double volumetricStrain(const Voigt eps);


// Closed forms (compression-positive confining stress sigma3 > 0)

namespace closedForm
{

    //- Mohr-Coulomb triaxial failure deviator q = |sigma_a - sigma_r| at
    //  radial stress sigmaR: compression sigma_a = N sigmaR + 2c sqrt(N),
    //  extension sigmaR = N sigma_a + 2c sqrt(N), N = (1+sin phi)/(1-sin phi)
    double mcTriaxialDeviator
    (
        double phiDeg,
        double c,
        double sigmaR,
        bool extension
    );

    //- Drucker-Prager cone coefficients (eta, xi) of f = sqrt(J2) + eta p
    //  - xi c (p tension positive) for the fit "compression", "extension"
    //  or "plane_strain" (de Souza Neto, Peric and Owen, 2008, 6.4.3)
    void dpCoefficients
    (
        const std::string& fit,
        double phiDeg,
        double& eta,
        double& xi
    );

    //- Drucker-Prager triaxial failure deviator at radial stress sigmaR
    //  (drained path from the isotropic state, radial stress held)
    double dpTriaxialDeviator
    (
        const std::string& fit,
        double phiDeg,
        double c,
        double sigmaR,
        bool extension
    );

    //- Elastic coefficient of earth pressure at rest nu/(1 - nu)
    double elasticK0(double nu);

    //- Mohr-Coulomb plastic dilatancy in drained triaxial compression:
    //  d(eps_v)/d(eps_a) on the plateau = 1 - N_psi (both strains of the
    //  same sign convention), N_psi = (1+sin psi)/(1-sin psi)
    double mcTriaxialDilatancy(double psiDeg);

    //- Steady stress ratio tau_xy/sigma_n of Mohr-Coulomb in drained simple
    //  shear (plane strain, Davis 1968): sin phi cos psi/(1 - sin phi sin psi)
    double mcSimpleShearRatio(double phiDeg, double psiDeg);

    //- Steady dilatancy d(eps_yy)/d(gamma_xy) in drained simple shear:
    //  tan(psi)
    double simpleShearDilatancy(double psiDeg);

} // End namespace closedForm


} // End namespace constitutive
} // End namespace cel

#endif
