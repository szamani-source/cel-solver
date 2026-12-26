// Author: Sia Zamani, first version 2026-11-14, celFoam 2.3.0 of 2026-12-26
#include "celConstitutiveKernel.H"
#include "celLinearElastic.H"
#include "celVonMises.H"
#include "celDruckerPrager.H"
#include "celMohrCoulomb.H"

#include <cmath>
#include <stdexcept>

namespace cel
{
namespace constitutive
{

Elastic::Elastic(double E, double nu)
:
    K(E/(3.0*(1.0 - 2.0*nu))),
    G(E/(2.0*(1.0 + nu)))
{}


void Elastic::addStress(const Voigt sigma, const Voigt deps, Voigt out) const
{
    const double lambda = K - 2.0*G/3.0;
    const double ev = deps[0] + deps[1] + deps[2];
    for (int i = 0; i < 3; ++i)
    {
        out[i] = sigma[i] + (lambda*ev + 2.0*G*deps[i]);
        out[i + 3] = sigma[i + 3] + G*deps[i + 3];
    }
}


void Elastic::strain(const Voigt dsigma, Voigt out) const
{
    // Normal part: tr/(9K) + dev/(2G); shear (engineering): tau/G
    const double p = (dsigma[0] + dsigma[1] + dsigma[2])/3.0;
    for (int i = 0; i < 3; ++i)
    {
        out[i] = p/(3.0*K) + (dsigma[i] - p)/(2.0*G);
        out[i + 3] = dsigma[i + 3]/G;
    }
}


double meanStress(const Voigt s)
{
    return (s[0] + s[1] + s[2])/3.0;
}


void deviator(const Voigt s, Voigt out)
{
    const double p = meanStress(s);
    for (int i = 0; i < 3; ++i)
    {
        out[i] = s[i] - p;
        out[i + 3] = s[i + 3];
    }
}


double J2(const Voigt s)
{
    Voigt d;
    deviator(s, d);
    return
        0.5*(d[0]*d[0] + d[1]*d[1] + d[2]*d[2])
      + (d[3]*d[3] + d[4]*d[4] + d[5]*d[5]);
}


double parameter(const Parameters& p, const std::string& key)
{
    const auto it = p.find(key);
    if (it == p.end())
    {
        throw std::invalid_argument("missing material parameter '" + key + "'");
    }
    return it->second;
}


double parameter(const Parameters& p, const std::string& key, double def)
{
    const auto it = p.find(key);
    return it == p.end() ? def : it->second;
}


std::string option
(
    const Options& opts,
    const std::string& key,
    const std::string& def
)
{
    const auto it = opts.find(key);
    return it == opts.end() ? def : it->second;
}


void plasticCorrector
(
    const Elastic& el,
    const Voigt trial,
    const Voigt sigNew,
    const History& hOld,
    bool apex,
    History& hNew
)
{
    Voigt dsig, depsP;
    for (int i = 0; i < 6; ++i)
    {
        dsig[i] = trial[i] - sigNew[i];
    }
    el.strain(dsig, depsP);

    // Tensor shear strains, then the deviator
    double e[6];
    for (int i = 0; i < 6; ++i)
    {
        e[i] = i < 3 ? depsP[i] : 0.5*depsP[i];
    }
    const double ev = (e[0] + e[1] + e[2])/3.0;
    double dev[6];
    for (int i = 0; i < 6; ++i)
    {
        dev[i] = i < 3 ? e[i] - ev : e[i];
    }
    const double devNorm2 =
        (dev[0]*dev[0] + dev[1]*dev[1] + dev[2]*dev[2])
      + 2.0*(dev[3]*dev[3] + dev[4]*dev[4] + dev[5]*dev[5]);

    hNew = hOld;
    for (int i = 0; i < 6; ++i)
    {
        hNew.epsP[i] = hOld.epsP[i] + depsP[i];
    }
    hNew.epsPEq = hOld.epsPEq + std::sqrt(2.0/3.0*devNorm2);
    hNew.apex = apex;
}


std::unique_ptr<Model> makeModel
(
    const std::string& name,
    const Parameters& p,
    const Options& opts
)
{
    if (name == "linearElastic")
    {
        return std::unique_ptr<Model>(new LinearElastic(p));
    }
    if (name == "vonMises")
    {
        return std::unique_ptr<Model>(new VonMises(p));
    }
    if (name == "druckerPrager")
    {
        return std::unique_ptr<Model>(new DruckerPrager(p, opts));
    }
    if (name == "mohrCoulomb")
    {
        return std::unique_ptr<Model>(new MohrCoulomb(p));
    }
    throw std::invalid_argument
    (
        "unknown constitutive model '" + name
      + "' (valid: linearElastic vonMises druckerPrager mohrCoulomb)"
    );
}

} // End namespace constitutive
} // End namespace cel
