#pragma once
#include <array>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
namespace bond {
using Vec=std::vector<double>;
inline int n(int i){return i==0?std::atoi(std::getenv("FIRST_NAO")):17;}
struct Row {int i,j,x,y,z; Vec b;};
struct Edge {int i,j,x,y,z,kind;Vec p;};
struct Model {
 std::array<std::vector<Row>,3> rows;
 std::vector<Edge> edges;
 bool active=false,ready=false;
 double v[4]={},res=1;
 Model(){
  const char* cfg=std::getenv("BOND_CFG"); if(!cfg)return;
  if(!std::getenv("FIRST_NAO") || (n(0)!=44 && n(0)!=17))throw std::runtime_error("FIRST_NAO"); active=true;
  std::istringstream in(cfg);
  for(auto& c:v) if(!(in>>c)||std::abs(c)>3.)throw std::runtime_error("BOND_CFG");
  std::ifstream f("project.dat");
  int a,b;
  if(!(f>>a>>b)||a<1||b!=6)throw std::runtime_error("project.dat");
  while(a--){
   Row r; f>>r.i>>r.j>>r.x>>r.y>>r.z;
   r.b.resize(n(r.i)*n(r.j));for(auto& t:r.b)f>>t;
   rows[r.i].push_back(r);
  }
  while(b--){
   Edge e;f>>e.i>>e.j>>e.x>>e.y>>e.z>>e.kind;
   if(v[e.kind]!=0.)edges.push_back(e);
  }
  if(!f) throw std::runtime_error("incomplete project.dat");
  if(v[0]!=0.)for(int i=0;i<3;i++)edges.push_back({i,i,0,0,0,0,{}});
 }
 // edge I(0), J(R), left and right projected AO indices in cells a and R+b.
 template<class HC> void contract(HC& h,bool build){
  if(!active)return;
  if(build&&!ready)throw std::runtime_error("missing bond occupations");
  double diff=0,scale=0;
  for(auto& e:edges){
   const int m=n(e.i),q=n(e.j);
   Vec p(m*q);
   for(auto& a:rows[e.i])for(auto& b:rows[e.j]){
    auto* z=h.find_matrix(a.j,b.j,e.x+b.x-a.x,e.y+b.y-a.y,e.z+b.z-a.z);
    const int r=n(a.j),s=n(b.j);
    if(!z||z->get_row_size()!=r||z->get_col_size()!=s) throw std::runtime_error("missing bond matrix block");
    double* d=z->get_pointer();
    Vec t(m*s);
    if(!build){
     for(int i=0;i<m;i++)for(int k=0;k<r;k++)for(int j=0;j<s;j++)t[i*s+j]+=a.b[i*r+k]*d[k*s+j];
     for(int i=0;i<m;i++)for(int j=0;j<q;j++)for(int k=0;k<s;k++)p[i*q+j]+=.5*t[i*s+k]*b.b[j*s+k];
    }else{
     for(int i=0;i<m;i++)for(int k=0;k<q;k++){
      double u=v[e.kind]*((e.kind==0&&i==k?.5:0.)-e.p[i*q+k])/13.605698;
      for(int j=0;j<s;j++)t[i*s+j]+=u*b.b[k*s+j];
     }
     for(int k=0;k<r;k++)for(int i=0;i<m;i++)for(int j=0;j<s;j++)d[k*s+j]+=a.b[i*r+k]*t[i*s+j];
    }
   }
   if(!build){
    if(!ready)e.p=p;
    for(size_t j=0;j<p.size();j++){
     double delta=p[j]-e.p[j];
     diff+=delta*delta;scale+=p[j]*p[j];e.p[j]+=.75*delta;
    }
   }
  }
  if(!build){
   res=std::sqrt(diff/(scale+1.e-30));ready=true;
   std::cout<<" BOND_NORM "<<std::sqrt(scale)<<" DBOND "<<res<<std::endl;
  }
 }
};
inline Model& get(){static Model m;return m;}
}
