#pragma once
#include <cmath>
#include <cstdlib>
#include <vector>
#include <stdexcept>
#include <iostream>
#include <algorithm>
namespace gsc {
inline bool active(){return std::getenv("ABACUS_GLLBSC_TEST")!=nullptr;}
inline double& get_residual(){static double r=1.;return r;}
inline std::vector<double>& get_response(){static std::vector<double> r;return r;}
constexpr double K=0.3821061121671709; // 8 sqrt(2)/(3 pi^2), Ha
constexpr double RyEV=13.605698;
inline void update(const std::vector<double>& num,const std::vector<double>& dif,const std::vector<double>& cb,const double* rho,double vol,double gap){
 auto& response=get_response();auto& residual=get_residual();
 const int n=num.size();
 const bool first=response.empty();
 if(first) response.assign(n,0.);
 if(response.size()!=n||gap<=0.)throw std::runtime_error("GLLB test requires fixed insulating cell");
 double norm=0.,disc=0.,res=0.,den=0.;
 for(int i=0;i<n;++i){
  const double d=std::max(0.,rho[i]);
  const double inv=1./(d+1.e-10);
  const double next=K*num[i]*inv;
  if(!std::isfinite(next)||!std::isfinite(dif[i]))throw std::runtime_error("invalid GLLB field");
  res+=d*std::abs(next-response[i]);den+=d;
  response[i]=first?next:0.55*next+0.45*response[i];
  disc+=cb[i]*K*dif[i]*inv;
  norm+=cb[i];
 }
 residual=first?1.:res/den;
 if(std::abs(norm*vol/n-1.)>0.005||!std::isfinite(disc))throw std::runtime_error("bad CBM normalization");
 std::cout<<"GSC KS_eV "<<gap*RyEV<<" Delta_eV "<<2*RyEV*disc/norm<<" AtCBM_eV "<<RyEV*(gap+2*disc/norm)<<" norm "<<norm*vol/n<<" residual_Ha "<<residual<<std::endl;
}
}
