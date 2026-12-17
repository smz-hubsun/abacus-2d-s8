#pragma once
#include "response.h"
namespace x_response {
struct Orbital {double e,dn,ds,dt;};
// Hartree, sigma=|grad n|^2. broad is a flatter response near alpha=1.
inline Orbital orbital(double n,double s,double tau,bool broad,double strength=1.,double eta=1.) {
    if(n<=1e-14) return {};
    constexpr double pi=3.14159265358979323846, n0=3./(4*pi*343);
    const double k=std::cbrt(3*pi*pi*n), U=.3*k*k*n,W=eta*s/(8*n);
    const double x=(tau-W)/U, d=n*n/(n*n+n0*n0);
    const double A=strength*n*k*d/(2*pi);
    const double r=1+std::abs(x), z=(x-1)/2;
    const double h=broad?std::atan(z):2*x/r-1;
    const double hp=broad?.5/(1+z*z):2/(r*r);
    const double a=A*hp/U;
    return {A*h,(A*h*(4./3.+2*(1-d))+a*(W-5./3.*x*U))/n,-eta*a/(8*n),a};
}
// LMBJ: damp added gradient response in high Pauli kinetic regions.
// Optional reference shift from mean to uniform Fermi energy.
inline Operator damped(double n,double s,double tau,double mix,double width) {
    if(n<=1e-14) return {};
    constexpr double pi=3.14159265358979323846;
    const double k=std::cbrt(3*pi*pi*n);
    const double x=(tau-s/(8*n))/(.3*k*k*n);
    const double z=std::max(0.,x-1)/width;
    const double a=bj(n,tau,false).gradient/(1+z*z);
    return {-a*((1-mix)*std::max(0.,tau)/n+mix*.5*k*k),a};
}
}
