#pragma once
#include <cstdio>
#include <vector>
#include <array>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <string>
#include <cstdlib>
#include <stdexcept>
namespace tx {
using Grid=std::array<std::vector<double>,6>;
struct State{
 Grid raw,D,A;
 bool init=false,active=false;
 double residual=1;
 double l=0,u=0,g=0,center=1;
 State(){
  const char* label=std::getenv("ABACUS_X_RESPONSE");
  active=label&&std::string(label).find("lmbj-tx")==0;
  if(active){
   const char* p=std::getenv("TENSOR_CFG");
   if(!p || std::sscanf(p,"%lf %lf %lf %lf",&l,&u,&g,&center)!=4) throw std::runtime_error("TENSOR_CFG");
  }
 }
 void start(int N){
  for(auto& v:raw)v.assign(N,0.);
 }
 void finish(double* kin){
  int N=raw[0].size();
  double tr=0,err=0,res=0;
  if(!init)for(auto& v:D)v.resize(N);
  for(int i=0;i<N;++i){
   double t=raw[0][i]+raw[1][i]+raw[2][i];
   tr+=std::abs(t);
   err+=std::abs(kin[i]-t);
   for(int j=0;j<6;++j){
    double d=(raw[j][i]-(j<3?t/3.:0.))*(j<3?.5:.25);
    res+=std::abs(d-D[j][i])*(j<3?1:2);
    D[j][i]+= (init?.75:1.)*(d-D[j][i]);
   }
  }
  if(!(tr>0) || err>1.e-9*tr) throw std::runtime_error("tensor trace");
  residual=2*res/tr;
  std::cout<<" TX_TRACE "<<err/tr<<" DTENSOR "<<residual<<std::endl;
  init=true;
 }
 void allocate(int n){
  if(!init || D[0].size()!=size_t(n))throw std::runtime_error("no matched tensor DM");
  for(auto& v:A)v.resize(n);
 }
 void add(int i,double n,double t,double& b,double& a){
  double x[6],r=0;
  for(int j=0;j<6;j++){
   double z=(j<2?-.5:j==2?1.:0.)*D[2][i];
   x[j]=l*D[j][i]+u*z;
   r+=(j<3?1.:2.)*x[j]*x[j];
  }
  const double den=std::max(std::max(t,1.e-16),std::sqrt(r)/.85);
  double db=0;
  for(int j=0;j<6;j++){
   double delta=a*x[j]/den;
   A[j][i]=delta+(j<3?a*(1+g):0.);
   db+=(j<3?1.:2.)*delta*D[j][i];
  }
  b=b*(1+g)-(n>1e-14?center*db/n:0.);
  a*=1+g;
 }
};
inline State& s(){static State one;return one;}
}
