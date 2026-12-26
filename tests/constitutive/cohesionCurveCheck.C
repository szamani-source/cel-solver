// Author: Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26
// Drucker-Prager with a cohesion curve (WP SC.7): see tests/test_cohesion_curve.sh

#include "celConstitutiveKernel.H"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>

using namespace cel::constitutive;

static const double pi = std::acos(-1.0);

// Wheat curve of the paper: uniaxial yield strength over its peak (160 kPa)
static const double strain[] = {0, 0.0033, 0.0153, 0.03, 0.05, 0.1, 0.15, 0.168};
static const double factor[] = {0.95, 0.977, 1, 0.985, 0.925, 0.79, 0.73, 0.719};

static double curve(double e)
{
    if (e <= strain[0]) return factor[0];
    for (int i = 1; i < 8; ++i)
    {
        if (e < strain[i])
        {
            return factor[i - 1]
              + (e - strain[i - 1])/(strain[i] - strain[i - 1])
               *(factor[i] - factor[i - 1]);
        }
    }
    return factor[7];
}

static Parameters wheat(double c)
{
    return {{"E", 10.674e6}, {"nu", 0.3}, {"phi", 31.63}, {"c", c}, {"psi", 2.9}};
}

static void addCurve(Parameters& p, bool flat = false)
{
    for (int i = 0; i < 8; ++i)
    {
        p["cohesionStrain" + std::to_string(i)] = strain[i];
        p["cohesionFactor" + std::to_string(i)] = flat ? 1.0 : factor[i];
    }
}

// Triaxial compression along yy at confining pressure p3; the lateral strain
// that keeps the confining stress is found by secant steps. Returns the
// largest relative error of the deviator stress against the cone.
static double triaxial(const Model& m, double c, double p3, double& peak, double& last)
{
    const double sq = std::sqrt(3.0);
    const double tphi = std::tan(31.63*pi/180);
    const double eta = 3*tphi/std::sqrt(9 + 12*tphi*tphi);
    const double xi = 3/std::sqrt(9 + 12*tphi*tphi);
    double s[6] = {-p3, -p3, -p3, 0, 0, 0};
    History h;
    double err = 0;
    peak = 0;
    const double de = -2e-6;
    for (int n = 0; n < 100000; ++n)
    {
        double lat[2] = {0, -de*0.3}, r[2], sn[6];
        History hn;
        for (int k = 0; k < 2; ++k)
        {
            const double d[6] = {lat[k], de, lat[k], 0, 0, 0};
            m.update(d, s, h, sn, hn);
            r[k] = sn[0] + p3;
        }
        for (int it = 0; it < 30 && std::abs(r[1]) > 1e-9*(p3 + c); ++it)
        {
            const double x = lat[1] - r[1]*(lat[1] - lat[0])/(r[1] - r[0]);
            lat[0] = lat[1]; r[0] = r[1]; lat[1] = x;
            const double d[6] = {x, de, x, 0, 0, 0};
            m.update(d, s, h, sn, hn);
            r[1] = sn[0] + p3;
        }
        const bool plastic = hn.epsPEq > h.epsPEq;
        const double q = sn[0] - sn[1];
        if (plastic)
        {
            // q/sqrt3 = eta (p3 + q/3) + xi c f
            const double qe = (eta*p3 + xi*c*curve(h.epsPEq))/(1/sq - eta/3);
            err = std::max(err, std::abs(q/qe - 1));
        }
        peak = std::max(peak, q);
        last = q;
        std::memcpy(s, sn, sizeof(s));
        h = hn;
    }
    return err;
}

static int fails = 0;
static void report(const char* name, bool ok, const char* detail)
{
    std::printf("%s  %s: %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (!ok) ++fails;
}

int main()
{
    const Options fit{{"fit", "plane_strain"}};
    char txt[200];
    const double c = 76.3;
    Parameters p = wheat(c);
    addCurve(p);
    const auto m = makeModel("druckerPrager", p, fit);

    for (const double p3 : {0.0, 200.0})
    {
        double peak, last;
        const double e = triaxial(*m, c, p3, peak, last);
        std::snprintf(txt, sizeof(txt), "largest error %.2g (limit 0.005); "
            "deviator peak %.1f Pa, at the end %.1f Pa", e, peak, last);
        report(p3 > 0 ? "triaxial, 200 Pa" : "uniaxial",
               e < 0.005 && last < 0.95*peak, txt);
    }
    {
        Parameters q = wheat(c);
        addCurve(q, true);
        const auto a = makeModel("druckerPrager", q, fit);
        const auto b = makeModel("druckerPrager", wheat(c), fit);
        double s[2][6] = {{-100, -100, -100, 0, 0, 0}, {-100, -100, -100, 0, 0, 0}};
        History h[2];
        bool same = true;
        for (int n = 0; n < 2000; ++n)
        {
            const double d[6] = {1e-6*std::sin(n), -2e-6, 1e-6, 1e-6*std::cos(n), 0, 0};
            for (int k = 0; k < 2; ++k)
            {
                double sn[6];
                History hn;
                (k ? *b : *a).update(d, s[k], h[k], sn, hn);
                std::memcpy(s[k], sn, sizeof(sn));
                h[k] = hn;
            }
            same = same && !std::memcmp(s[0], s[1], sizeof(s[0]))
                && h[0].epsPEq == h[1].epsPEq;
        }
        std::snprintf(txt, sizeof(txt), "2000 steps, plastic strain %.3g", h[0].epsPEq);
        report("flat curve is the old model bit for bit", same && h[0].epsPEq > 0, txt);
    }
    {
        Parameters q = wheat(c);
        q["cohesionStrain0"] = 0.1; q["cohesionFactor0"] = 1;
        q["cohesionStrain1"] = 0.05; q["cohesionFactor1"] = 0.5;
        bool threw = false;
        try { makeModel("druckerPrager", q, fit); }
        catch (const std::invalid_argument&) { threw = true; }
        report("a curve that goes back is refused", threw, "std::invalid_argument");
    }
    return fails ? 1 : 0;
}
