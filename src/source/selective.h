#pragma once
#include "orbital.h"
#include <sstream>
#include <array>
namespace x_response {
// weights of the same centered differential operator in different environments
using Weights=std::array<double,5>;
inline Weights coefficients(const std::string& label) {
    if(label=="lmbj-lowgrad") return {0.5,0,0,0,0};
    if(label=="lmbj-highgrad") return {0,0.5,0,0,0};
    if(label=="lmbj-pauli") return {0,0,0.5,0,0};
    if(label=="lmbj-tail") return {0,0,0,0.5,0};
    if(label=="lmbj-inner") return {0,0,0,0,0.5};
    if(label.find("lmbj-test")==0) {
        Weights c{};
        const char* raw=std::getenv("DAMP_WEIGHTS");
        std::istringstream in(raw?raw:"");
        for(double& w:c) if(!(in>>w)||!std::isfinite(w)||std::abs(w)>2)
            throw std::runtime_error("invalid DAMP_WEIGHTS");
        return c;
    }
    return {};
}
inline double gain(double n,double s,double tau,const Weights& w){
    if(n<=1e-14) return 1.;
    constexpr double pi=3.14159265358979323846;
    const double k=std::cbrt(3*pi*pi*n), y=s/(4*k*k*n*n);
    const double x=std::max(0.,(tau-s/(8*n))/(.3*k*k*n));
    const double l=1/(1+y), p=4*x/((1+x)*(1+x)), z=1/(1+k*k);
    return std::max(.25,1+w[0]*l+w[1]*(1-l)+w[2]*p+w[3]*z+w[4]*(1-z));
}
}
