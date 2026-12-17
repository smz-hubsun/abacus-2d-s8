#pragma once
#include <cmath>
#include <cstdlib>
#include <vector>
#include <stdexcept>
#include <iostream>
#include <algorithm>
#include <string>
namespace orx{
inline std::vector<double>& field(){static std::vector<double> f;return f;}
inline double& res(){static double r=1.;return r;}
inline bool active(){return std::getenv("ORX_MODE")!=nullptr;}
inline void update(const double* rho,const double* kin,const std::vector<double>& num,double gap,double vol){
 const std::string mode=std::getenv("ORX_MODE");
 const double pi=std::acos(-1.),K=8*std::sqrt(2.)/(3*pi*pi),nt=3./(4*pi*343.);
 auto& f=field();bool first=f.empty();if(first)f.resize(num.size());
 double den=0,err=0,avg=0;
 for(int i=0;i<int(num.size());++i){
  double d=std::max(0.,rho[i]),inv=1./(d+1.e-14);
  double a=K*num[i]*inv;
  double b=std::sqrt(5./12.*std::max(0.,kin[i])*inv)/pi;
  if(mode=="density") b=std::cbrt(3*pi*pi*d)/(2*pi);
  else if(mode!="tau")throw std::runtime_error("unknown orx mode");
  double next=d/(d+nt)*(a-b);
  if(!std::isfinite(next))throw std::runtime_error("invalid orx");
  err+=d*std::abs(next-f[i]);den+=d;avg+=d*next;
  f[i]=first?next:0.55*next+0.45*f[i];
 }
 res()=first?1.:err/den;
 std::cout<<"ORX "<<mode<<" gap_eV "<<13.605698*gap<<" residual_Ha "<<res()<<" mean_Ha "<<avg/den<<" N "<<den*vol/num.size()<<std::endl;
}
}
