// Author: Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31
#include "celPointDriver.H"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace cel
{
namespace constitutive
{

namespace
{

constexpr double pi = 3.14159265358979323846;

double rad(double deg)
{
    return deg*pi/180.0;
}

//- Elastic stiffness entry D(i, j) (engineering shear strain to stress)
double stiffness(double K, double G, int i, int j)
{
    if (i < 3 && j < 3)
    {
        return K - 2.0*G/3.0 + (i == j ? 2.0*G : 0.0);
    }
    return (i == j) ? G : 0.0;
}

//- Solve A x = b in place (n <= 6), Gaussian elimination with partial
//  pivoting. Returns false if A is singular: a pivot at or below pivotTol
//  times the largest entry of A.
bool solve(int n, double A[6][6], double b[6], double pivotTol = 0)
{
    double amax = 0;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            amax = std::max(amax, std::abs(A[i][j]));
        }
    }
    for (int k = 0; k < n; ++k)
    {
        int piv = k;
        for (int i = k + 1; i < n; ++i)
        {
            if (std::abs(A[i][k]) > std::abs(A[piv][k]))
            {
                piv = i;
            }
        }
        if (std::abs(A[piv][k]) <= pivotTol*amax || A[piv][k] == 0)
        {
            return false;
        }
        if (piv != k)
        {
            for (int j = 0; j < n; ++j)
            {
                std::swap(A[k][j], A[piv][j]);
            }
            std::swap(b[k], b[piv]);
        }
        for (int i = k + 1; i < n; ++i)
        {
            const double f = A[i][k]/A[k][k];
            for (int j = k; j < n; ++j)
            {
                A[i][j] -= f*A[k][j];
            }
            b[i] -= f*b[k];
        }
    }
    for (int i = n - 1; i >= 0; --i)
    {
        double s = b[i];
        for (int j = i + 1; j < n; ++j)
        {
            s -= A[i][j]*b[j];
        }
        b[i] = s/A[i][i];
    }
    return true;
}

//- Minimum-norm least-squares solution of J x = r (in r): pseudo-inverse
//  through the eigen-decomposition of J^T J (cyclic Jacobi), eigenvalues
//  below 1e-12 of the largest (singular values below 1e-6) taken as zero.
//  So a direction the stress does not see (an edge return that sees only
//  the sum of two free strains) gets no strain, as with numpy's lstsq.
void leastSquares(int n, double J[6][6], double r[6])
{
    double A[6][6];
    double V[6][6];
    double b[6];
    for (int i = 0; i < n; ++i)
    {
        b[i] = 0;
        for (int k = 0; k < n; ++k)
        {
            b[i] += J[k][i]*r[k];
        }
        for (int j = 0; j < n; ++j)
        {
            A[i][j] = 0;
            for (int k = 0; k < n; ++k)
            {
                A[i][j] += J[k][i]*J[k][j];
            }
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int sweep = 0; sweep < 60; ++sweep)
    {
        double off = 0;
        double diag = 0;
        for (int i = 0; i < n; ++i)
        {
            diag += A[i][i]*A[i][i];
            for (int j = i + 1; j < n; ++j)
            {
                off += A[i][j]*A[i][j];
            }
        }
        if (off <= 1e-34*diag)
        {
            break;
        }
        for (int p = 0; p < n; ++p)
        {
            for (int q = p + 1; q < n; ++q)
            {
                if (A[p][q] == 0)
                {
                    continue;
                }
                const double theta = (A[q][q] - A[p][p])/(2.0*A[p][q]);
                const double t =
                    (theta >= 0 ? 1.0 : -1.0)
                   /(std::abs(theta) + std::sqrt(theta*theta + 1.0));
                const double c = 1.0/std::sqrt(t*t + 1.0);
                const double sn = t*c;
                for (int k = 0; k < n; ++k)
                {
                    const double akp = A[k][p];
                    const double akq = A[k][q];
                    A[k][p] = c*akp - sn*akq;
                    A[k][q] = sn*akp + c*akq;
                }
                for (int k = 0; k < n; ++k)
                {
                    const double apk = A[p][k];
                    const double aqk = A[q][k];
                    A[p][k] = c*apk - sn*aqk;
                    A[q][k] = sn*apk + c*aqk;
                }
                for (int k = 0; k < n; ++k)
                {
                    const double vkp = V[k][p];
                    const double vkq = V[k][q];
                    V[k][p] = c*vkp - sn*vkq;
                    V[k][q] = sn*vkp + c*vkq;
                }
            }
        }
    }
    double lmax = 0;
    for (int i = 0; i < n; ++i)
    {
        lmax = std::max(lmax, A[i][i]);
    }
    if (!(lmax > 0))
    {
        throw std::runtime_error
        (
            "zero Jacobian in the mixed-control iteration: the stress does"
            " not respond to the free strains"
        );
    }
    double x[6] = {0, 0, 0, 0, 0, 0};
    for (int k = 0; k < n; ++k)
    {
        if (A[k][k] <= 1e-12*lmax)
        {
            continue;
        }
        double vb = 0;
        for (int i = 0; i < n; ++i)
        {
            vb += V[i][k]*b[i];
        }
        for (int i = 0; i < n; ++i)
        {
            x[i] += V[i][k]*vb/A[k][k];
        }
    }
    std::copy(x, x + n, r);
}

} // End anonymous namespace


StageType stageTypeFromName(const std::string& name)
{
    if (name == "isotropic") return StageType::isotropic;
    if (name == "oedometer") return StageType::oedometer;
    if (name == "triaxial") return StageType::triaxial;
    if (name == "simpleShear") return StageType::simpleShear;
    if (name == "mixed") return StageType::mixed;
    throw std::invalid_argument
    (
        "unknown stage type '" + name + "' (isotropic, oedometer, triaxial,"
        " simpleShear, mixed)"
    );
}


const char* stageTypeName(StageType t)
{
    switch (t)
    {
        case StageType::isotropic: return "isotropic";
        case StageType::oedometer: return "oedometer";
        case StageType::triaxial: return "triaxial";
        case StageType::simpleShear: return "simpleShear";
        case StageType::mixed: return "mixed";
    }
    return "unknown";
}


std::vector<MixedIncrement> stageIncrements
(
    const Stage& st,
    const PointState& start
)
{
    if (st.nSteps < 1)
    {
        throw std::invalid_argument("a stage needs at least one step");
    }
    if (!(st.duration > 0))
    {
        throw std::invalid_argument("a stage needs a positive duration");
    }
    const int n = st.nSteps;
    std::vector<MixedIncrement> incs(n);

    // Template increment: all strain controlled, zero strain
    MixedIncrement base;
    base.dt = st.duration/n;

    for (int k = 0; k < n; ++k)
    {
        MixedIncrement& inc = incs[k];
        inc = base;
        // Fraction of the stage reached at the end of increment k
        const double f = double(k + 1)/n;

        switch (st.type)
        {
            case StageType::isotropic:
            {
                if (st.stressControlled)
                {
                    const double p0 = pressure(start.sigma);
                    for (int i = 0; i < 3; ++i)
                    {
                        inc.strainControl[i] = false;
                        // deviator of the start is kept, pressure ramped
                        inc.sigTarget[i] =
                            start.sigma[i] + p0 - (p0 + f*(st.stress - p0));
                    }
                }
                else
                {
                    for (int i = 0; i < 3; ++i)
                    {
                        inc.deps[i] = st.strain/(3.0*n);
                    }
                }
                break;
            }
            case StageType::oedometer:
            {
                if (st.stressControlled)
                {
                    inc.strainControl[2] = false;
                    inc.sigTarget[2] =
                        start.sigma[2] + f*(st.stress - start.sigma[2]);
                }
                else
                {
                    inc.deps[2] = st.strain/n;
                }
                break;
            }
            case StageType::triaxial:
            {
                inc.deps[2] = st.strain/n;
                if (st.drained)
                {
                    for (int i = 0; i < 2; ++i)
                    {
                        inc.strainControl[i] = false;
                        inc.sigTarget[i] = start.sigma[i];
                    }
                }
                else
                {
                    inc.deps[0] = inc.deps[1] = -0.5*st.strain/n;
                }
                break;
            }
            case StageType::simpleShear:
            {
                inc.deps[3] = st.strain/n;
                if (st.drained)
                {
                    inc.strainControl[1] = false;
                    inc.sigTarget[1] = start.sigma[1];
                }
                break;
            }
            case StageType::mixed:
            {
                for (int i = 0; i < 6; ++i)
                {
                    inc.strainControl[i] = st.strainControl[i];
                    if (st.strainControl[i])
                    {
                        inc.deps[i] = st.mixedStrain[i]/n;
                    }
                    else
                    {
                        inc.sigTarget[i] =
                            start.sigma[i]
                          + f*(st.mixedStress[i] - start.sigma[i]);
                    }
                }
                break;
            }
        }
    }
    return incs;
}


PointDriver::PointDriver(const Model& model, double tol, int maxIter)
:
    model_(model),
    K_(model.waveModulus() - 4.0*model.shearModulus()/3.0),
    G_(model.shearModulus()),
    tol_(tol),
    maxIter_(maxIter)
{}


int PointDriver::step(const MixedIncrement& inc, PointState& s) const
{
    Voigt deps;
    std::copy(inc.deps, inc.deps + 6, deps);

    int freeIdx[6];
    int nFree = 0;
    for (int i = 0; i < 6; ++i)
    {
        if (!inc.strainControl[i])
        {
            freeIdx[nFree++] = i;
        }
    }

    Voigt sigNew;
    History hNew;
    int iterations = 0;

    if (nFree == 0)
    {
        model_.updateRate(deps, inc.dt, s.sigma, s.h, sigNew, hNew);
    }
    else
    {
        // Elastic predictor for the free components (driver.py mixed_step)
        {
            double A[6][6];
            double b[6];
            for (int a = 0; a < nFree; ++a)
            {
                const int i = freeIdx[a];
                b[a] = inc.sigTarget[i] - s.sigma[i];
                for (int j = 0; j < 6; ++j)
                {
                    if (inc.strainControl[j])
                    {
                        b[a] -= stiffness(K_, G_, i, j)*deps[j];
                    }
                }
                for (int c = 0; c < nFree; ++c)
                {
                    A[a][c] = stiffness(K_, G_, i, freeIdx[c]);
                }
            }
            if (!solve(nFree, A, b))
            {
                throw std::runtime_error("singular elastic predictor");
            }
            for (int a = 0; a < nFree; ++a)
            {
                deps[freeIdx[a]] = b[a];
            }
        }

        double scale = 1.0;
        for (int a = 0; a < nFree; ++a)
        {
            scale = std::max(scale, std::abs(inc.sigTarget[freeIdx[a]]));
        }
        for (int i = 0; i < 6; ++i)
        {
            scale = std::max(scale, std::abs(s.sigma[i]));
        }

        const double fdStep = 1e-9;
        double rmax = 0;
        bool converged = false;
        for (int it = 0; it < maxIter_; ++it)
        {
            iterations = it;
            model_.updateRate(deps, inc.dt, s.sigma, s.h, sigNew, hNew);
            double r[6];
            rmax = 0;
            for (int a = 0; a < nFree; ++a)
            {
                r[a] = sigNew[freeIdx[a]] - inc.sigTarget[freeIdx[a]];
                rmax = std::max(rmax, std::abs(r[a]));
            }
            if (rmax <= tol_*scale)
            {
                converged = true;
                break;
            }
            double J[6][6];
            double r0[6];
            for (int c = 0; c < nFree; ++c)
            {
                Voigt d2;
                std::copy(deps, deps + 6, d2);
                d2[freeIdx[c]] += fdStep;
                Voigt s2;
                History h2;
                model_.updateRate(d2, inc.dt, s.sigma, s.h, s2, h2);
                for (int a = 0; a < nFree; ++a)
                {
                    J[a][c] = (s2[freeIdx[a]] - sigNew[freeIdx[a]])/fdStep;
                }
            }
            double Jc[6][6];
            for (int a = 0; a < nFree; ++a)
            {
                r0[a] = r[a];
                for (int c = 0; c < nFree; ++c)
                {
                    Jc[a][c] = J[a][c];
                }
            }
            // a pivot of 1e-8 of the largest entry is finite-difference
            // noise (step 1e-9 on a stress of order 1e-7 E)
            if (!solve(nFree, J, r, 1e-8))
            {
                // singular (e.g. an edge return that sees only the sum of
                // two free strains): minimum-norm step as numpy's lstsq
                // gives it, through the regularised normal equations
                std::copy(r0, r0 + nFree, r);
                leastSquares(nFree, Jc, r);
            }
            for (int a = 0; a < nFree; ++a)
            {
                deps[freeIdx[a]] -= r[a];
            }
        }
        if (!converged)
        {
            std::ostringstream os;
            os  << "mixed control did not converge, residual " << rmax
                << " Pa (scale " << scale << " Pa)";
            throw std::runtime_error(os.str());
        }
    }

    std::copy(sigNew, sigNew + 6, s.sigma);
    for (int i = 0; i < 6; ++i)
    {
        s.eps[i] += deps[i];
    }
    s.h = hNew;
    s.time += inc.dt;
    return iterations;
}


void PointDriver::runStage
(
    const Stage& stage,
    PointState& s,
    std::vector<PointState>* out
) const
{
    const std::vector<MixedIncrement> incs = stageIncrements(stage, s);
    for (const MixedIncrement& inc : incs)
    {
        step(inc, s);
        if (out)
        {
            out->push_back(s);
        }
    }
}


double pressure(const Voigt sigma)
{
    return -meanStress(sigma);
}


double deviatoricStress(const Voigt sigma)
{
    return std::sqrt(3.0*J2(sigma));
}


double volumetricStrain(const Voigt eps)
{
    return eps[0] + eps[1] + eps[2];
}


namespace closedForm
{

double mcTriaxialDeviator
(
    double phiDeg,
    double c,
    double sigmaR,
    bool extension
)
{
    const double sp = std::sin(rad(phiDeg));
    const double N = (1.0 + sp)/(1.0 - sp);
    if (!extension)
    {
        return (N - 1.0)*sigmaR + 2.0*c*std::sqrt(N);
    }
    const double sigmaA = (sigmaR - 2.0*c*std::sqrt(N))/N;
    return sigmaR - sigmaA;
}


void dpCoefficients
(
    const std::string& fit,
    double phiDeg,
    double& eta,
    double& xi
)
{
    const double a = rad(phiDeg);
    const double sa = std::sin(a);
    const double ca = std::cos(a);
    const double ta = std::tan(a);
    if (fit == "compression" || fit == "extension")
    {
        const double d =
            std::sqrt(3.0)*(fit == "compression" ? 3.0 - sa : 3.0 + sa);
        eta = 6.0*sa/d;
        xi = 6.0*ca/d;
    }
    else if (fit == "plane_strain")
    {
        const double d = std::sqrt(9.0 + 12.0*ta*ta);
        eta = 3.0*ta/d;
        xi = 3.0/d;
    }
    else
    {
        throw std::invalid_argument("unknown Drucker-Prager fit '" + fit + "'");
    }
}


double dpTriaxialDeviator
(
    const std::string& fit,
    double phiDeg,
    double c,
    double sigmaR,
    bool extension
)
{
    double eta, xi;
    dpCoefficients(fit, phiDeg, eta, xi);
    // sqrt(J2) = q/sqrt(3); p (tension positive) = -(sigmaR +- q/3)
    const double k = 1.0/std::sqrt(3.0) + (extension ? eta/3.0 : -eta/3.0);
    return (eta*sigmaR + xi*c)/k;
}


double elasticK0(double nu)
{
    return nu/(1.0 - nu);
}


double mcTriaxialDilatancy(double psiDeg)
{
    const double s = std::sin(rad(psiDeg));
    return 1.0 - (1.0 + s)/(1.0 - s);
}


double mcSimpleShearRatio(double phiDeg, double psiDeg)
{
    const double sp = std::sin(rad(phiDeg));
    return sp*std::cos(rad(psiDeg))/(1.0 - sp*std::sin(rad(psiDeg)));
}


double simpleShearDilatancy(double psiDeg)
{
    return std::tan(rad(psiDeg));
}

} // End namespace closedForm


} // End namespace constitutive
} // End namespace cel
