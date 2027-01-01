/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31

Application
    celPointTest

Description
    Single-point material tests (WP CAL.1, decision 0218): drives the
    material of constant/materialProperties, the same entries and the same
    C++ kernel as celFoam, along laboratory paths (isotropic compression,
    oedometer, drained and undrained triaxial compression and extension,
    drained and constant-volume simple shear, any mixed control) and writes
    one CSV curve per test. Beside each stage it prints the closed form the
    result should meet (Mohr-Coulomb and Drucker-Prager triaxial strength,
    elastic K0, slope of the compaction cap, steady simple shear).

    No mesh is needed. The tests are in system/pointTestDict (example with
    every entry explained: applications/utilities/celPointTest/example).
    Output: postProcessing/celPointTest/<test>.csv, columns

        step stage time eps_xx eps_yy eps_zz gamma_xy gamma_yz gamma_zx
        sigma_xx sigma_yy sigma_zz sigma_xy sigma_yz sigma_zx
        p q eps_v epsPEq pc

    strain with engineering shear, stress positive in tension [Pa],
    p = -tr(sigma)/3 (compression positive), q = sqrt(3 J2),
    eps_v = tr(eps) (expansion positive), pc the cap pressure [Pa].

Usage
    celPointTest [-case dir] [-dict file] [-material file] [-test name]

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "IFstream.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "constitutiveModel.H"

#include "celPointDriver.H"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Foam;
using namespace cel::constitutive;

namespace
{

//- Dictionary of a file, without the FoamFile header
dictionary readDict(const fileName& file)
{
    IFstream is(file);
    if (!is.good())
    {
        FatalErrorInFunction
            << "cannot open " << file << exit(FatalError);
    }
    dictionary d(is);
    d.remove("FoamFile");
    return d;
}


//- A stage from its dictionary
Stage readStage(const dictionary& d)
{
    Stage st;
    const word type(d.get<word>("type"));
    try
    {
        st.type = stageTypeFromName(type);
    }
    catch (const std::invalid_argument& e)
    {
        FatalIOErrorInFunction(d) << e.what() << exit(FatalIOError);
    }
    st.nSteps = d.getOrDefault<label>("steps", 100);
    st.duration = d.getOrDefault<scalar>("duration", st.nSteps);
    st.drained = d.getOrDefault<Switch>("drained", true);

    auto one = [&](const word& strainKey, const word& stressKey)
    {
        const bool hasStrain = d.found(strainKey);
        const bool hasStress = d.found(stressKey);
        if (hasStrain == hasStress)
        {
            FatalIOErrorInFunction(d)
                << "stage of type " << type << " needs either "
                << strainKey << " or " << stressKey << exit(FatalIOError);
        }
        st.stressControlled = hasStress;
        if (hasStrain) st.strain = d.get<scalar>(strainKey);
        if (hasStress) st.stress = d.get<scalar>(stressKey);
    };

    switch (st.type)
    {
        case StageType::isotropic:
            one("volumetricStrain", "pressure");
            break;
        case StageType::oedometer:
            one("axialStrain", "axialStress");
            break;
        case StageType::triaxial:
            st.strain = d.get<scalar>("axialStrain");
            break;
        case StageType::simpleShear:
            st.strain = d.get<scalar>("shearStrain");
            break;
        case StageType::mixed:
        {
            const wordList control(d.get<wordList>("control"));
            const List<scalar> strain(d.get<List<scalar>>("strain"));
            const List<scalar> stress(d.get<List<scalar>>("stress"));
            if (control.size() != 6 || strain.size() != 6 || stress.size() != 6)
            {
                FatalIOErrorInFunction(d)
                    << "mixed stage: control, strain and stress need six"
                    << " entries (xx yy zz xy yz zx)" << exit(FatalIOError);
            }
            for (int i = 0; i < 6; ++i)
            {
                if (control[i] != "strain" && control[i] != "stress")
                {
                    FatalIOErrorInFunction(d)
                        << "mixed stage: control entries are strain or stress,"
                        << " not " << control[i] << exit(FatalIOError);
                }
                st.strainControl[i] = (control[i] == "strain");
                st.mixedStrain[i] = strain[i];
                st.mixedStress[i] = stress[i];
            }
            break;
        }
    }
    return st;
}


//- Closed forms beside a stage, from the material entries
void closedForms
(
    const dictionary& mat,
    const Stage& st,
    const std::vector<PointState>& curve,
    std::size_t first,
    const PointState& start
)
{
    const word type(mat.get<word>("type"));
    const bool frictional = (type == "mohrCoulomb" || type == "druckerPrager");
    const bool rate = mat.found("mu2") || mat.found("cohesionCurve");
    const PointState& end = curve.back();

    char buf[512];
    auto say = [&](const char* text) { Info<< "    " << text << nl; };

    if (st.type == StageType::triaxial && st.drained && frictional)
    {
        const double sigmaR = -start.sigma[0];
        const bool ext = st.strain > 0;
        const double phi = mat.get<scalar>("phi");
        const double c = mat.get<scalar>("c");
        double qc;
        if (type == "mohrCoulomb")
        {
            qc = closedForm::mcTriaxialDeviator(phi, c, sigmaR, ext);
        }
        else
        {
            const std::string fit
            (
                mat.getOrDefault<word>("fit", "compression")
            );
            qc = closedForm::dpTriaxialDeviator(fit, phi, c, sigmaR, ext);
        }
        double qmax = 0;
        for (std::size_t k = first; k < curve.size(); ++k)
        {
            qmax = std::max(qmax, std::abs(curve[k].sigma[2] - curve[k].sigma[0]));
        }
        std::snprintf
        (
            buf, sizeof buf,
            "closed form: failure deviator %.6g kPa at radial stress %.6g kPa"
            " (%s); largest q reached %.6g kPa, ratio %.6f%s",
            qc/1e3, sigmaR/1e3, ext ? "extension" : "compression", qmax/1e3,
            qmax/qc, rate ? " (mu(I) or cohesionCurve: static strength only)" : ""
        );
        say(buf);
    }
    if
    (
        st.type == StageType::oedometer && type == "linearElastic"
     && end.sigma[2] != start.sigma[2]
    )
    {
        const double k0 =
            (end.sigma[0] - start.sigma[0])/(end.sigma[2] - start.sigma[2]);
        const double nu = mat.get<scalar>("nu");
        std::snprintf
        (
            buf, sizeof buf,
            "closed form: elastic K0 = nu/(1 - nu) = %.9f; measured"
            " d(sigma_xx)/d(sigma_zz) %.9f", closedForm::elasticK0(nu), k0
        );
        say(buf);
    }
    if
    (
        (st.type == StageType::oedometer || st.type == StageType::isotropic)
     && mat.found("capLambda") && curve.size() - first >= 10
     && curve[curve.size() - 1 - (curve.size() - first)/10].h.pc < end.h.pc
    )
    {
        // slope over the last tenth of the stage
        const std::size_t n = curve.size() - first;
        const PointState& a = curve[curve.size() - 1 - n/10];
        const double dLnP = std::log(pressure(end.sigma)/pressure(a.sigma));
        if (std::abs(dLnP) > 0)
        {
            const double slope =
                -(volumetricStrain(end.eps) - volumetricStrain(a.eps))/dLnP;
            std::snprintf
            (
                buf, sizeof buf,
                "closed form: on the cap d(eps_v)/d(ln p) = -capLambda ="
                " %.6g; measured over the last tenth %.6g, cap pressure %.6g"
                " kPa (exact while the friction return keeps p: psi = 0, or"
                " inside the friction cone)", -mat.get<scalar>("capLambda"),
                -slope, end.h.pc/1e3
            );
            say(buf);
            const double K =
                mat.get<scalar>("E")/(3.0*(1.0 - 2.0*mat.get<scalar>("nu")));
            const double kLam = K*mat.get<scalar>("capLambda");
            if (pressure(end.sigma) >= kLam)
            {
                std::snprintf
                (
                    buf, sizeof buf,
                    "warning: p above K capLambda = %.6g kPa, where the cap"
                    " stops acting (decision 0113): raise capLambda or E",
                    kLam/1e3
                );
                say(buf);
            }
        }
    }
    if
    (
        st.type == StageType::simpleShear && st.drained
     && type == "mohrCoulomb" && mat.get<scalar>("c") == 0
     && end.sigma[1] < 0
    )
    {
        const double phi = mat.get<scalar>("phi");
        const double psi = mat.get<scalar>("psi");
        const PointState& a = curve[curve.size() - 2];
        std::snprintf
        (
            buf, sizeof buf,
            "closed form (steady flow, Davis 1968): tau/sigma_n = %.6f,"
            " d(eps_yy)/d(gamma) = tan(psi) = %.6f; at the end %.6f and %.6f",
            closedForm::mcSimpleShearRatio(phi, psi),
            closedForm::simpleShearDilatancy(psi),
            end.sigma[3]/(-end.sigma[1]),
            (end.eps[1] - a.eps[1])/(end.eps[3] - a.eps[3])
        );
        say(buf);
    }
}

} // End anonymous namespace


int main(int argc, char* argv[])
{
    argList::addNote
    (
        "Single-point material tests with the celFoam material (WP CAL.1)"
    );
    argList::noParallel();
    argList::noFunctionObjects();
    argList::addOption
    (
        "dict", "file", "tests (default: system/pointTestDict)"
    );
    argList::addOption
    (
        "material", "file",
        "material entries (default: the dict's material block, else"
        " constant/materialProperties)"
    );
    argList::addOption("test", "name", "run only this test");

    argList args(argc, argv);
    const fileName caseDir(args.path());

    const fileName dictFile
    (
        args.getOrDefault<fileName>("dict", caseDir/"system"/"pointTestDict")
    );
    const dictionary testDict(readDict(dictFile));

    dictionary mat;
    if (args.found("material"))
    {
        mat = readDict(args.get<fileName>("material"));
    }
    else if (testDict.isDict("material"))
    {
        mat = testDict.subDict("material");
    }
    else
    {
        mat = readDict(caseDir/"constant"/"materialProperties");
    }

    // constitutiveModel::New reports the model it selected
    autoPtr<constitutiveModel> model(constitutiveModel::New(mat));

    const scalar tol = testDict.getOrDefault<scalar>("tolerance", 1e-12);
    const PointDriver driver(model->kernel(), tol);

    const fileName outDir
    (
        caseDir/testDict.getOrDefault<fileName>
        (
            "outputDir", fileName("postProcessing")/"celPointTest"
        )
    );
    mkDir(outDir);

    const dictionary& tests = testDict.subDict("tests");
    label nRun = 0;
    for (const entry& te : tests)
    {
        if (!te.isDict())
        {
            continue;
        }
        const word name(te.keyword());
        if (args.found("test") && args.get<word>("test") != name)
        {
            continue;
        }
        const dictionary& td = te.dict();
        Info<< nl << "Test " << name << nl;

        PointState s;
        if (td.found("initialStress"))
        {
            const List<scalar> s0(td.get<List<scalar>>("initialStress"));
            if (s0.size() != 6)
            {
                FatalIOErrorInFunction(td)
                    << "initialStress needs six entries (xx yy zz xy yz zx)"
                    << exit(FatalIOError);
            }
            for (int i = 0; i < 6; ++i) s.sigma[i] = s0[i];
        }
        else
        {
            const scalar p0 = td.getOrDefault<scalar>("initialPressure", 0);
            for (int i = 0; i < 3; ++i) s.sigma[i] = -p0;
        }

        std::vector<PointState> curve{s};
        std::vector<label> stageOf{0};
        label stageNo = 0;
        for (const entry& se : td.subDict("stages"))
        {
            if (!se.isDict())
            {
                continue;
            }
            ++stageNo;
            const Stage st(readStage(se.dict()));
            const PointState start = s;
            const std::size_t first = curve.size();
            try
            {
                driver.runStage(st, s, &curve);
            }
            catch (const std::exception& e)
            {
                FatalErrorInFunction
                    << "test " << name << ", stage " << se.keyword() << ": "
                    << e.what() << nl
                    << "    (a stress target the material cannot carry, or a"
                    << " step too large: use more steps)" << exit(FatalError);
            }
            stageOf.resize(curve.size(), stageNo);

            char buf[256];
            std::snprintf
            (
                buf, sizeof buf,
                "  stage %s (%s, %d steps): p %.6g kPa, q %.6g kPa, eps_v %.6g,"
                " eps_zz %.6g, gamma_xy %.6g",
                se.keyword().c_str(), stageTypeName(st.type), st.nSteps,
                pressure(s.sigma)/1e3, deviatoricStress(s.sigma)/1e3,
                volumetricStrain(s.eps), s.eps[2], s.eps[3]
            );
            Info<< buf << nl;
            closedForms(mat, st, curve, first, start);
        }

        OFstream os(outDir/(name + ".csv"));
        os  << "# celPointTest " << name << ", model " << model->kernel().name()
            << "; strain engineering shear, stress tension positive [Pa],"
            << " p compression positive, eps_v expansion positive" << nl
            << "step,stage,time,eps_xx,eps_yy,eps_zz,gamma_xy,gamma_yz,gamma_zx,"
            << "sigma_xx,sigma_yy,sigma_zz,sigma_xy,sigma_yz,sigma_zx,"
            << "p,q,eps_v,epsPEq,pc" << nl;
        for (std::size_t k = 0; k < curve.size(); ++k)
        {
            const PointState& c = curve[k];
            char line[1024];
            int n = std::snprintf
            (
                line, sizeof line, "%zu,%d,%.17g", k, int(stageOf[k]), c.time
            );
            for (int i = 0; i < 6; ++i)
            {
                n += std::snprintf(line + n, sizeof line - n, ",%.17g", c.eps[i]);
            }
            for (int i = 0; i < 6; ++i)
            {
                n += std::snprintf(line + n, sizeof line - n, ",%.17g", c.sigma[i]);
            }
            std::snprintf
            (
                line + n, sizeof line - n, ",%.17g,%.17g,%.17g,%.17g,%.17g",
                pressure(c.sigma), deviatoricStress(c.sigma),
                volumetricStrain(c.eps), c.h.epsPEq, c.h.pc
            );
            os  << line << nl;
        }
        Info<< "  wrote " << os.name() << nl;
        ++nRun;
    }

    if (nRun == 0)
    {
        FatalErrorInFunction
            << "no test run (tests block empty, or -test names none)"
            << exit(FatalError);
    }
    Info<< nl << "End" << nl;
    return 0;
}


// ************************************************************************* //
