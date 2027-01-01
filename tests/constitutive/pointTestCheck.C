/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31

    WP CAL.1: checks of the single-point driver (kernel/celPointDriver) on
    the C++ kernel. Usage: pointTestCheck <reference file>

    1. Mohr-Coulomb: drained triaxial compression and extension at three
       confining stresses (50, 100, 200 kPa), cohesive and cohesionless:
       the plateau deviator equals the closed form to 1e-6.
    2. Drucker-Prager, all three fits: the same against its own closed form;
       the compression fit gives the Mohr-Coulomb compression strength and
       the extension fit the Mohr-Coulomb extension strength (1e-6).
    3. Elastic oedometer: sigma_xx/sigma_zz = nu/(1 - nu) (K0) to 1e-12,
       for strain and for stress control.
    4. Compaction cap: isotropic compression and oedometer loading on the
       cap follow eps_v = -lambda* ln(p) (slope lambda* to 1e-9);
       unloading is elastic with the bulk modulus K.
    5. Dilatancy: on the triaxial plateau d(eps_v)/d(eps_a) = 1 - N_psi
       (Mohr-Coulomb) and eta_bar/(eta_bar/3 - 1/sqrt 3) (Drucker-Prager)
       to 1e-6; in drained simple shear the steady d(eps_yy)/d(gamma) is
       tan(psi) and the steady tau/sigma_n is Davis' sin phi cos psi/(1 -
       sin phi sin psi) (Mohr-Coulomb, and Drucker-Prager plane-strain fit
       with psi = phi, tan phi), to 1e-4 after gamma = 1.
    6. Control: stress-controlled stages reach their targets (1e-12
       relative), the undrained triaxial and simple shear keep the volume,
       a held stress stays held, the mixed stage reproduces a triaxial
       stage bit for bit, bad input is refused.
    7. The Python driver (prototype/constitutive/driver.py): eleven curves
       of the reference file, every model, oedometer, triaxial compression
       and extension, simple shear, apex, edge and tension returns: strain
       and stress agree to a relative 1e-9 at every step (radial strains
       of triaxial paths as their sum: on a Mohr-Coulomb edge only the sum
       is defined); the C++ radial strains stay equal.
\*---------------------------------------------------------------------------*/

#include "celConstitutiveKernel.H"
#include "celPointDriver.H"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace cel::constitutive;

namespace
{

int failures = 0;
int checks = 0;

void check(bool ok, const std::string& what)
{
    ++checks;
    std::printf("  %s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok)
    {
        ++failures;
    }
}

std::string fmt(const char* f, double a, double b = 0, double c = 0)
{
    char buf[256];
    std::snprintf(buf, sizeof buf, f, a, b, c);
    return buf;
}

double rel(double a, double b)
{
    return std::abs(a - b)/std::max(std::abs(b), 1e-300);
}

PointState isotropicState(double p)
{
    PointState s;
    for (int i = 0; i < 3; ++i)
    {
        s.sigma[i] = -p;
    }
    return s;
}

Stage triaxialStage(double eps, int n, bool drained = true)
{
    Stage st;
    st.type = StageType::triaxial;
    st.strain = eps;
    st.nSteps = n;
    st.drained = drained;
    return st;
}

//- q at the end of a drained triaxial test from isotropic p
double triaxialPeak(const Model& m, double p, double eps, int n)
{
    PointDriver drv(m);
    PointState s = isotropicState(p);
    drv.runStage(triaxialStage(eps, n), s);
    return std::abs(s.sigma[2] - s.sigma[0]);
}


// 1, 2: triaxial strengths
void strengths()
{
    std::printf("\n== 1, 2. Triaxial strengths against the closed forms\n");
    const double pc[3] = {50e3, 100e3, 200e3};
    for (double c : {0.0, 10e3})
    {
        Parameters mc{{"E", 20e6}, {"nu", 0.3}, {"phi", 30}, {"c", c}, {"psi", 5}};
        auto m = makeModel("mohrCoulomb", mc);
        for (double p : pc)
        {
            for (bool ext : {false, true})
            {
                const double q = triaxialPeak(*m, p, ext ? 0.03 : -0.05, 200);
                const double qc =
                    closedForm::mcTriaxialDeviator(30, c, p, ext);
                check
                (
                    rel(q, qc) < 1e-6,
                    fmt("mohrCoulomb c %g Pa, sigma_r %g kPa, ", c, p/1e3)
                  + (ext ? "extension" : "compression")
                  + fmt(": q %.9g, closed form %.9g", q, qc)
                );
            }
        }
        for (const char* fit : {"compression", "extension", "plane_strain"})
        {
            auto d = makeModel("druckerPrager", mc, Options{{"fit", fit}});
            for (double p : pc)
            {
                for (bool ext : {false, true})
                {
                    const double q =
                        triaxialPeak(*d, p, ext ? 0.03 : -0.05, 200);
                    const double qc =
                        closedForm::dpTriaxialDeviator(fit, 30, c, p, ext);
                    check
                    (
                        rel(q, qc) < 1e-6,
                        std::string("druckerPrager fit ") + fit
                      + fmt(", c %g Pa, sigma_r %g kPa, ", c, p/1e3)
                      + (ext ? "extension" : "compression")
                      + fmt(": q %.9g, closed form %.9g", q, qc)
                    );
                }
            }
        }
        // the fitted cones touch Mohr-Coulomb where they are fitted
        for (double p : pc)
        {
            const double qMcC = closedForm::mcTriaxialDeviator(30, c, p, false);
            const double qMcE = closedForm::mcTriaxialDeviator(30, c, p, true);
            auto dc = makeModel("druckerPrager", mc, Options{{"fit", "compression"}});
            auto de = makeModel("druckerPrager", mc, Options{{"fit", "extension"}});
            const double qc = triaxialPeak(*dc, p, -0.05, 200);
            const double qe = triaxialPeak(*de, p, 0.03, 200);
            check
            (
                rel(qc, qMcC) < 1e-6 && rel(qe, qMcE) < 1e-6,
                fmt("c %g Pa, sigma_r %g kPa: compression fit = MC compression"
                    " (%.2e), extension fit = MC extension", c, p/1e3,
                    rel(qc, qMcC))
              + fmt(" (%.2e)", rel(qe, qMcE))
            );
        }
    }
}


// 3: elastic K0
void elasticK0()
{
    std::printf("\n== 3. Elastic oedometer: K0 = nu/(1 - nu)\n");
    for (double nu : {0.2, 0.3, 0.45})
    {
        auto m = makeModel("linearElastic", {{"E", 10e6}, {"nu", nu}});
        PointDriver drv(*m);
        PointState s;
        Stage st;
        st.type = StageType::oedometer;
        st.strain = -0.01;
        st.nSteps = 10;
        drv.runStage(st, s);
        const double k0 = s.sigma[0]/s.sigma[2];
        // stress controlled, from a small isotropic start
        PointState s2;
        Stage st2;
        st2.type = StageType::oedometer;
        st2.stressControlled = true;
        st2.stress = -200e3;
        st2.nSteps = 10;
        drv.runStage(st2, s2);
        const double k02 = s2.sigma[0]/s2.sigma[2];
        const double k0c = closedForm::elasticK0(nu);
        check
        (
            rel(k0, k0c) < 1e-12 && rel(k02, k0c) < 1e-12
         && rel(s2.sigma[2], -200e3) < 1e-12 && s2.sigma[0] == s2.sigma[1],
            fmt("nu %.2f: K0 %.15f (strain), %.15f (stress control)", nu, k0,
                k02)
          + fmt(", closed form %.15f", k0c)
        );
    }
}


// 4: compaction cap on the lambda* line
void capLine()
{
    std::printf("\n== 4. Compaction cap: loading on the lambda* line\n");
    const double lam = 0.02;
    Parameters dp
    {
        {"E", 50e6}, {"nu", 0.3}, {"phi", 30}, {"c", 0}, {"psi", 0},
        {"capLambda", lam}, {"capP0", 1e3}
    };
    auto m = makeModel("druckerPrager", dp);
    const double K = 50e6/(3*(1 - 2*0.3));

    for (bool oedo : {false, true})
    {
        PointDriver drv(*m);
        PointState s = isotropicState(1e3);
        Stage st;
        st.type = oedo ? StageType::oedometer : StageType::isotropic;
        st.strain = -0.08;
        st.nSteps = 400;
        std::vector<PointState> out;
        drv.runStage(st, s, &out);
        // slope over the last half of the loading
        double worst = 0;
        for (std::size_t k = out.size()/2; k + 1 < out.size(); ++k)
        {
            const double dEv =
                volumetricStrain(out[k + 1].eps) - volumetricStrain(out[k].eps);
            const double dLnP =
                std::log(pressure(out[k + 1].sigma)/pressure(out[k].sigma));
            worst = std::max(worst, rel(-dEv/dLnP, lam));
        }
        check
        (
            worst < 1e-9 && s.h.pc > 1e3,
            std::string(oedo ? "oedometer" : "isotropic")
          + fmt(" loading: d(eps_v)/d(ln p) = -lambda* to %.2e, p_c %.6g kPa",
                worst, s.h.pc/1e3)
        );

        // unloading to half the pressure: elastic, d p = -K d eps_v
        if (!oedo)
        {
            const double p1 = pressure(s.sigma);
            const double ev1 = volumetricStrain(s.eps);
            const double pc1 = s.h.pc;
            Stage un;
            un.type = StageType::isotropic;
            un.stressControlled = true;
            un.stress = 0.5*p1;
            un.nSteps = 20;
            drv.runStage(un, s);
            const double kMeasured =
                -(pressure(s.sigma) - p1)/(volumetricStrain(s.eps) - ev1);
            check
            (
                rel(kMeasured, K) < 1e-9 && s.h.pc == pc1
             && rel(pressure(s.sigma), 0.5*p1) < 1e-12,
                fmt("isotropic unloading elastic: K %.9g, closed form %.9g",
                    kMeasured, K)
            );
        }
    }
}


// 5: dilatancy and simple shear
void dilatancy()
{
    std::printf("\n== 5. Dilatancy and steady simple shear\n");
    for (double psi : {0.0, 5.0, 10.0, 20.0})
    {
        Parameters p{{"E", 20e6}, {"nu", 0.3}, {"phi", 30}, {"c", 5e3}, {"psi", psi}};
        for (const char* model : {"mohrCoulomb", "druckerPrager"})
        {
            auto m = makeModel(model, p);
            PointDriver drv(*m);
            PointState s = isotropicState(100e3);
            std::vector<PointState> out;
            drv.runStage(triaxialStage(-0.05, 200), s, &out);
            const PointState& a = out[out.size() - 2];
            const PointState& b = out.back();
            const double ratio =
                (volumetricStrain(b.eps) - volumetricStrain(a.eps))
               /(b.eps[2] - a.eps[2]);
            double expect;
            if (std::string(model) == "mohrCoulomb")
            {
                expect = closedForm::mcTriaxialDilatancy(psi);
            }
            else
            {
                double etaBar, unused;
                closedForm::dpCoefficients("compression", psi, etaBar, unused);
                expect = etaBar/(etaBar/3.0 - 1.0/std::sqrt(3.0));
            }
            check
            (
                std::abs(ratio - expect) < 1e-6,
                std::string(model)
              + fmt(" psi %g: triaxial d(eps_v)/d(eps_a) %.9f, closed form"
                    " %.9f", psi, ratio, expect)
            );
        }
    }

    struct Case { const char* model; const char* fit; double phi; double psi; };
    const Case cases[] =
    {
        {"mohrCoulomb", "", 30, 0},
        {"mohrCoulomb", "", 30, 10},
        {"mohrCoulomb", "", 35, 35},
        {"druckerPrager", "plane_strain", 30, 30}
    };
    for (const Case& c : cases)
    {
        Parameters p{{"E", 20e6}, {"nu", 0.3}, {"phi", c.phi}, {"c", 0}, {"psi", c.psi}};
        Options o;
        if (*c.fit)
        {
            o["fit"] = c.fit;
        }
        auto m = makeModel(c.model, p, o);
        PointDriver drv(*m);
        PointState s = isotropicState(100e3);
        Stage st;
        st.type = StageType::simpleShear;
        st.strain = 1.0;
        st.nSteps = 2000;
        std::vector<PointState> out;
        drv.runStage(st, s, &out);
        const PointState& a = out[out.size() - 2];
        const PointState& b = out.back();
        const double ratio = b.sigma[3]/(-b.sigma[1]);
        const double dil = (b.eps[1] - a.eps[1])/(b.eps[3] - a.eps[3]);
        const double ratioC = closedForm::mcSimpleShearRatio(c.phi, c.psi);
        const double dilC = closedForm::simpleShearDilatancy(c.psi);
        check
        (
            rel(ratio, ratioC) < 1e-4 && std::abs(dil - dilC) < 1e-4
         && rel(b.sigma[1], -100e3) < 1e-12,
            std::string(c.model) + (*c.fit ? std::string(" ") + c.fit : "")
          + fmt(" phi %g psi %g: steady simple shear", c.phi, c.psi)
          + fmt(" tau/sigma_n %.6f (Davis %.6f), d(eps_yy)/d(gamma) %.6f",
                ratio, ratioC, dil)
          + fmt(" (tan psi %.6f)", dilC)
        );
    }
}


// 6: control
void control()
{
    std::printf("\n== 6. Control of the stages\n");
    Parameters mc{{"E", 20e6}, {"nu", 0.3}, {"phi", 30}, {"c", 5e3}, {"psi", 10}};
    auto m = makeModel("mohrCoulomb", mc);
    PointDriver drv(*m);

    // undrained triaxial: constant volume
    {
        PointState s = isotropicState(100e3);
        drv.runStage(triaxialStage(-0.05, 100, false), s);
        check
        (
            std::abs(volumetricStrain(s.eps)) < 1e-15
         && s.sigma[0] == s.sigma[1],
            fmt("undrained triaxial keeps the volume (eps_v %.1e), p from"
                " 100 to %.4g kPa (dilatant: p rises)",
                volumetricStrain(s.eps), pressure(s.sigma)/1e3)
        );
    }

    // undrained simple shear
    {
        PointState s = isotropicState(100e3);
        Stage st;
        st.type = StageType::simpleShear;
        st.drained = false;
        st.strain = 0.05;
        st.nSteps = 100;
        drv.runStage(st, s);
        check
        (
            volumetricStrain(s.eps) == 0 && s.eps[3] > 0.0499,
            fmt("undrained simple shear keeps the volume, sigma_yy %.4g kPa",
                s.sigma[1]/1e3)
        );
    }

    // drained triaxial holds the radial stress
    {
        PointState s = isotropicState(100e3);
        std::vector<PointState> out;
        drv.runStage(triaxialStage(-0.05, 100), s, &out);
        double worst = 0;
        for (const PointState& o : out)
        {
            worst = std::max(worst, rel(o.sigma[0], -100e3));
            worst = std::max(worst, rel(o.sigma[1], -100e3));
        }
        check(worst < 1e-12, fmt("drained triaxial radial stress held to %.1e", worst));

        // mixed stage, the same triaxial written out by component
        PointState s2 = isotropicState(100e3);
        Stage mx;
        mx.type = StageType::mixed;
        mx.nSteps = 100;
        mx.strainControl[0] = mx.strainControl[1] = false;
        mx.mixedStress[0] = mx.mixedStress[1] = -100e3;
        mx.mixedStrain[2] = -0.05;
        drv.runStage(mx, s2);
        bool same = true;
        for (int i = 0; i < 6; ++i)
        {
            same = same && s2.sigma[i] == s.sigma[i] && s2.eps[i] == s.eps[i];
        }
        check(same, "mixed stage = triaxial stage, bit for bit");
    }

    // isotropic stress control keeps a deviator, reaches the pressure
    {
        PointState s;
        s.sigma[0] = -60e3; s.sigma[1] = -60e3; s.sigma[2] = -90e3;
        Stage st;
        st.type = StageType::isotropic;
        st.stressControlled = true;
        st.stress = 200e3;
        st.nSteps = 20;
        drv.runStage(st, s);
        check
        (
            rel(pressure(s.sigma), 200e3) < 1e-12
         && std::abs((s.sigma[0] - s.sigma[2]) - 30e3) < 1e-6,
            fmt("isotropic stress control: p %.12g kPa, deviator kept %.9g kPa",
                pressure(s.sigma)/1e3, (s.sigma[0] - s.sigma[2])/1e3)
        );
    }

    // time and refusals
    {
        PointState s = isotropicState(100e3);
        Stage st = triaxialStage(-0.01, 10);
        st.duration = 3600;
        drv.runStage(st, s);
        check(rel(s.time, 3600) < 1e-12, fmt("time after a 1 h stage %.9g s", s.time));
        bool refused = false;
        try
        {
            stageTypeFromName("shearBox");
        }
        catch (const std::invalid_argument&)
        {
            refused = true;
        }
        bool refusedSteps = false;
        try
        {
            Stage z;
            z.nSteps = 0;
            stageIncrements(z, s);
        }
        catch (const std::invalid_argument&)
        {
            refusedSteps = true;
        }
        check(refused && refusedSteps, "unknown stage type and zero steps refused");
    }

    // a path past the strength of a stress-controlled stage is reported
    {
        auto e = makeModel("mohrCoulomb", {{"E", 20e6}, {"nu", 0.3}, {"phi", 30}, {"c", 0}, {"psi", 0}});
        PointDriver d2(*e);
        PointState s = isotropicState(100e3);
        Stage mx;
        mx.type = StageType::mixed;
        mx.nSteps = 10;
        for (int i = 0; i < 3; ++i)
        {
            mx.strainControl[i] = false;
            mx.mixedStress[i] = -100e3;
        }
        mx.mixedStress[2] = -1e6;   // q 900 kPa > strength 200 kPa
        bool thrown = false;
        try
        {
            d2.runStage(mx, s);
        }
        catch (const std::runtime_error&)
        {
            thrown = true;
        }
        check(thrown, "stress target beyond the strength stops with an error");
    }
}


// 7: Python driver
void python(const std::string& file)
{
    std::printf("\n== 7. Same curves as prototype/constitutive/driver.py\n");
    std::ifstream in(file);
    if (!in)
    {
        check(false, "cannot open " + file);
        return;
    }
    std::string line;
    int nCases = 0;
    while (std::getline(in, line))
    {
        std::istringstream is(line);
        std::string tag;
        is >> tag;
        if (tag != "case")
        {
            continue;
        }
        std::string name, model;
        int n;
        is >> name >> model >> n;
        Parameters p;
        for (int i = 0; i < n; ++i)
        {
            std::string k;
            double v;
            is >> k >> v;
            p[k] = v;
        }
        Options o;
        std::string kind;
        double a1 = 0, a2 = 0;
        int steps = 0;
        std::vector<std::vector<double>> rows;
        while (std::getline(in, line))
        {
            std::istringstream ls(line);
            ls >> tag;
            if (tag == "option")
            {
                std::string k, v;
                ls >> k >> v;
                o[k] = v;
            }
            else if (tag == "path")
            {
                ls >> kind;
                if (kind == "oedometer")
                {
                    ls >> a1 >> steps;
                }
                else
                {
                    ls >> a1 >> a2 >> steps;
                }
            }
            else if (tag == "row")
            {
                std::vector<double> r(12);
                for (double& x : r)
                {
                    ls >> x;
                }
                rows.push_back(r);
            }
            else if (tag == "end")
            {
                break;
            }
        }
        ++nCases;

        auto m = makeModel(model, p, o);
        PointDriver drv(*m);
        PointState s;
        Stage st;
        st.nSteps = steps;
        if (kind == "oedometer")
        {
            st.type = StageType::oedometer;
            st.strain = a1;
        }
        else
        {
            s = isotropicState(a1);
            st.type =
                kind == "triaxial" ? StageType::triaxial : StageType::simpleShear;
            st.strain = a2;
        }
        std::vector<PointState> out{s};
        drv.runStage(st, s, &out);

        double worstS = 0, worstE = 0, sScale = 1, eScale = 1e-300;
        for (const auto& r : rows)
        {
            for (int i = 0; i < 6; ++i)
            {
                sScale = std::max(sScale, std::abs(r[6 + i]));
                eScale = std::max(eScale, std::abs(r[i]));
            }
        }
        const bool sameLength = out.size() == rows.size();
        // On a Mohr-Coulomb edge (sigma_xx = sigma_yy on the triaxial
        // plateau) the two plastic multipliers are free: only the sum of the
        // radial strains is defined, and Python's split differs from its own
        // symmetry by the finite-difference noise. So the radial strains are
        // compared as a sum, and the C++ split is checked to be symmetric.
        double asym = 0;
        for (std::size_t k = 0; sameLength && k < rows.size(); ++k)
        {
            const double* e = out[k].eps;
            const std::vector<double>& r = rows[k];
            const double de[5] =
            {
                (e[0] + e[1]) - (r[0] + r[1]), e[2] - r[2], e[3] - r[3],
                e[4] - r[4], e[5] - r[5]
            };
            for (double d : de)
            {
                worstE = std::max(worstE, std::abs(d)/eScale);
            }
            for (int i = 0; i < 6; ++i)
            {
                worstS = std::max(worstS, std::abs(out[k].sigma[i] - r[6 + i])/sScale);
            }
            if (kind == "triaxial")
            {
                asym = std::max(asym, std::abs(e[0] - e[1])/eScale);
            }
        }
        check
        (
            sameLength && worstS < 1e-9 && worstE < 1e-9 && asym < 1e-12,
            name + fmt(": %g steps, stress %.1e, strain %.1e", double(rows.size() - 1),
                       worstS, worstE)
          + fmt(" (relative to the largest value), radial asymmetry %.1e", asym)
        );
    }
    check(nCases == 11, fmt("%g reference curves read", nCases));
}

} // End anonymous namespace


int main(int argc, char* argv[])
{
    if (argc != 2)
    {
        std::fprintf(stderr, "usage: pointTestCheck <reference file>\n");
        return 2;
    }
    try
    {
        strengths();
        elasticK0();
        capLine();
        dilatancy();
        control();
        python(argv[1]);
    }
    catch (const std::exception& e)
    {
        std::printf("FAIL: exception %s\n", e.what());
        return 1;
    }
    std::printf("\n%d of %d checks passed\n", checks - failures, checks);
    return failures ? 1 : 0;
}
