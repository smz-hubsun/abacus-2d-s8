#pragma once
// Prototype, fixed-geometry unpolarized LCAO only. Hartree atomic units.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
namespace x_response {
inline std::string mode()
{
    const char* p = std::getenv("ABACUS_X_RESPONSE");
    return p ? p : "";
}
inline bool pbe_correlation() { return mode().compare(0,9,"lmbj-pbec")==0; }
inline bool kinetic() { return !mode().empty() && mode() != "pbe-none" && mode()!="lmbj-pbec"; }
inline double slope_integral(const double x)
{
    // integral_0^1 (1-2t)*(1-exp(-x*t))/t dt.
    // First nonzero term is x^2/12. The combined series avoids cancellation.
    if (x <= 3.0)
    {
        double term = x*x/2.0, sum = 0.;
        for (int m=2; m<38; ++m)
        {
            sum += term * (m-1) / (m*(m+1.0));
            term *= -x/(m+1.0);
            if (std::abs(term)<1.e-16*std::abs(sum)) break;
        }
        return sum;
    }
    double e1=0.;
    if (x<36.)
    {
        // Continued fraction for exp(x)*E1(x).
        double b=x+1., c=1.e100, d=1./b, v=d;
        for (int j=1; j<=90; ++j)
        {
            double a= -j*double(j);
            b+=2.;
            d=1./(a*d+b);
            c=b+a/c;
            const double q=c*d;
            v*=q;
            if (std::abs(q-1.)<2.e-15) break;
        }
        e1=v*std::exp(-x);
    }
    return 0.57721566490153286+std::log(x)+e1-2.-2.*std::expm1(-x)/x;
}

struct Operator { double scalar_ha, gradient; };

inline Operator correction(double n, double tau, bool mean)
{
    const double pi=3.14159265358979323846, mu=0.11, fraction=0.25;
    if (n<=1.e-14) return {0.,0.};
    const double k=std::cbrt(3.*pi*pi*n);
    const double a=fraction*slope_integral(k*k/(mu*mu))/(2.*pi*k);
    const double center=mean ? std::max(tau,0.)/n : 0.5*k*k;
    return {-a*center, a};
}

// Local linearization of the BJ response R(t)=sqrt(5/12)/pi*sqrt(2t).
// Use either the actual kinetic energy per electron or its uniform gas value
// in the derivative. Center the operator on the actual kinetic mean in both.
inline Operator bj(double n,double tau,bool uniform)
{
    constexpr double pi=3.14159265358979323846;
    constexpr double nth=3./(4.*pi*7.*7.*7.);
    if(n<=1.e-14) return {0.,0.};
    const double t=std::max(0.,tau)/n;
    const double k=std::cbrt(3.*pi*pi*n);
    const double kth=std::cbrt(3.*pi*pi*nth);
    const double v2=uniform ? 0.6*k*k : 2.*t;
    const double a=std::erf(n/nth)*std::sqrt(5./12.)/(pi*std::sqrt(std::max(v2,0.6*kth*kth)));
    return {-a*t,a};
}

// An explicitly differentiable exchange energy-density correction, zero for
// a homogeneous gas. The LMBJ base itself still has no total energy.
struct Value { double energy, dn, dtau; };
inline Value energy_response(double n,double tau)
{
    constexpr double pi=3.14159265358979323846;
    constexpr double nth=3./(4.*pi*7.*7.*7.);
    if(n<=1.e-14) return {0.,0.,0.};
    const double t=tau/n, k=std::cbrt(3.*pi*pi*n);
    const double kth=std::cbrt(3.*pi*pi*nth), vth=std::sqrt(0.6)*kth;
    const double u=0.3*k*k;
    const auto g=[vth](double x){
        return 2*x>vth*vth ? std::sqrt(2*x) : (x/vth+0.5*vth);
    };
    const auto gp=[vth](double x){return 1./std::sqrt(std::max(2*x,vth*vth));};
    const double z=n/nth, C=std::sqrt(5./12.)/pi;
    const double f=C*std::erf(z), nfprime=C*2./std::sqrt(pi)*z*std::exp(-z*z);
    const double delta=g(t)-g(u);
    return {n*f*delta, (f+nfprime)*delta-f*(t*gp(t)+(2./3.)*u*gp(u)), f*gp(t)};
}
inline Operator bj_response(double n, double tau, bool variational)
{
    if (variational)
    {
        const Value v=energy_response(n,tau);
        return {v.dn,v.dtau};
    }
    const double k=std::cbrt(3.*3.14159265358979323846*3.14159265358979323846*std::max(n,0.));
    const double a=bj(n,tau,false).gradient;
    return {-a*0.5*k*k,a};
}
}
