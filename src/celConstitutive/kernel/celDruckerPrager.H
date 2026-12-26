/*---------------------------------------------------------------------------*\
Author
    Sia Zamani, first version 2026-11-14, celFoam 2.3.0 of 2026-12-26

Class
    cel::constitutive::DruckerPrager

Description
    Drucker-Prager with non-associated flow (WP 2.5a), perfectly plastic or
    with a cohesion that follows the plastic strain (WP SC.7).

        f = sqrt(J2) + eta p - xi c,    g = sqrt(J2) + etaBar p

    p is the mean stress, positive in tension. eta and xi come from phi,
    etaBar from psi, by one of three matches to Mohr-Coulomb (option "fit"):
    compression (outer cone, default), extension (inner cone), plane_strain.
    Return to the smooth cone, or to the apex (zero deviator, p = xi c/eta)
    when the cone return would overshoot the axis.

    Parameters: E [Pa], nu [-], phi [deg], c [Pa], psi [deg], and the
                optional mu(I) set mu2, I0, d, rhoS, muIAlpha (celMuI.H,
                WP 3.6a): the cone slope then follows phi_m = atan(mu(I)).
                Cohesion curve (optional, decision 0159): pairs
                cohesionStrain<i>, cohesionFactor<i>, i = 0, 1, ...; the
                cohesion is c times the factor at the equivalent plastic
                strain at the start of the step, linear between points and
                constant past the ends.
    Options:    fit = compression | extension | plane_strain.
    Reference: dp_coefficients and drucker_prager in models.py.

SourceFiles
    celDruckerPrager.C
\*---------------------------------------------------------------------------*/

#ifndef celDruckerPrager_H
#define celDruckerPrager_H

#include "celConstitutiveKernel.H"
#include "celMuI.H"
#include "celNonlocal.H"
#include "celCap.H"

#include <utility>
#include <vector>

namespace cel
{
namespace constitutive
{

class DruckerPrager
:
    public Model
{
public:

    //- Match of the cone to Mohr-Coulomb
    enum class Fit
    {
        compression,
        extension,
        planeStrain
    };

    //- Fit from its dictionary word; throws std::invalid_argument if unknown
    static Fit fitFromName(const std::string& name);

    //- Dictionary word of a fit
    static const char* fitName(Fit fit);


private:

    Elastic el_;
    double c_;
    Fit fit_;
    double eta_;
    double xi_;
    double etaBar_;

    //- Cohesion curve (plastic strain, factor on c); empty = constant c
    std::vector<std::pair<double, double>> cohesionCurve_;

    //- mu(I) friction, or null (rate-independent)
    std::unique_ptr<FrictionLaw> law_;
    std::unique_ptr<Nonlocal> nl_;

    //- Compaction cap (WP K.1, decision 0113), or null
    std::unique_ptr<Cap> cap_;

    //- Cohesion at an equivalent plastic strain [Pa]
    double cohesion(double epsPEq) const;

    //- Cap the new stress, if there is a cap
    void capStress(const Voigt sigOld, Voigt sigNew, History& hNew) const
    {
        if (cap_) cap_->apply(el_, sigOld, sigNew, hNew);
    }

    //- Return mapping with cone coefficients eta, xi
    void returnMap
    (
        double eta,
        double xi,
        double etaBar,
        const Voigt deps,
        const Voigt sigOld,
        const History& hOld,
        Voigt sigNew,
        History& hNew
    ) const;


public:

    DruckerPrager(const Parameters& p, const Options& opts);

    const char* name() const override
    {
        return "druckerPrager";
    }

    void update
    (
        const Voigt deps,
        const Voigt sigOld,
        const History& hOld,
        Voigt sigNew,
        History& hNew
    ) const override;

    void updateRate
    (
        const Voigt deps,
        double dt,
        const Voigt sigOld,
        const History& hOld,
        Voigt sigNew,
        History& hNew
    ) const override;

    bool rateDependent() const override
    {
        return bool(law_);
    }

    //- The mu(I) law, or null
    const FrictionLaw* frictionLaw() const override
    {
        return law_.get();
    }

    const Cap* cap() const override
    {
        return cap_.get();
    }

    const Nonlocal* nonlocal() const override
    {
        return nl_.get();
    }

    void updateFluidity
    (
        const Voigt deps,
        double dt,
        double g,
        const Voigt sigOld,
        const History& hOld,
        Voigt sigNew,
        History& hNew
    ) const override;

    //- sqrt(J2)/(xi c - eta p) on the cone with slope phi
    double strengthRatio(const Voigt sigma, double epsPEq) const override;

    double waveModulus() const override
    {
        return el_.waveModulus();
    }

    double shearModulus() const override
    {
        return el_.G;
    }

    Fit fit() const
    {
        return fit_;
    }

    double eta() const
    {
        return eta_;
    }

    double xi() const
    {
        return xi_;
    }

    double etaBar() const
    {
        return etaBar_;
    }

    //- Yield function sqrt(J2) + eta p - xi c, for tests
    double yield(const Voigt sigma) const;
};

} // End namespace constitutive
} // End namespace cel

#endif
