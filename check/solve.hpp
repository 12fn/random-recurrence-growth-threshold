// NOT part of the proof: finds approximate solutions h of D=const on an adaptive mesh, in plain double precision.
#pragma once
#include "verify.hpp"
struct Solver{ Vec t,h; double lam=0;
  Solver(){ int M=256; for(int i=0;i<=M;i++) t.push_back(i/(double)M); h.assign(M+1,0.); }
  int cell(double s)const{ int i=int(std::upper_bound(t.begin(),t.end(),s)-t.begin())-1; return std::max(0,std::min(i,(int)t.size()-2)); }
  double ev(double s)const{ int i=cell(s); return h[i]+(h[i+1]-h[i])*(s-t[i])/(t[i+1]-t[i]); }
  static double W(double x,double b){ return .5*std::log((2-(2-b)*x)*(std::fabs(1-x-b*x)+1-x)); }
  static double t1(double x,double b){ return (1-x)/(2-(2-b)*x); } static double t2(double x,double b){ return (1-x)/(std::fabs(1-x-b*x)+1-x); }
  void iterate(double b,double tol){ int n=t.size(); Vec w(n),u(n),v(n),g(n); std::vector<int> p(n),q(n);
    for(int i=0;i<n;i++){ w[i]=W(t[i],b); double s=t1(t[i],b); p[i]=cell(s); u[i]=(s-t[p[i]])/(t[p[i]+1]-t[p[i]]); s=t2(t[i],b); q[i]=cell(s); v[i]=(s-t[q[i]])/(t[q[i]+1]-t[q[i]]); }
    for(int k=0;k<300;k++){ double lo=9,hi=-9; for(int i=0;i<n;i++){ double z=w[i]+.5*(h[p[i]]+u[i]*(h[p[i]+1]-h[p[i]])+h[q[i]]+v[i]*(h[q[i]+1]-h[q[i]])),r=z-h[i]; lo=std::min(lo,r); hi=std::max(hi,r); g[i]=z; }
      double z=g[0]; for(double&x:g) x-=z; h.swap(g); lam=.5*(lo+hi); if(hi-lo<tol) break; } }
  void solve(double b,double eps){ iterate(b,eps*.05); for(int r=0;r<60;r++){ int n=t.size(),sp=0; Vec T,H;
      for(int i=0;i+1<n;i++){ T.push_back(t[i]); H.push_back(h[i]); double m=0; for(int j=1;j<4;j++){ double x=t[i]+(t[i+1]-t[i])*j/4; m=std::max(m,std::fabs(W(x,b)+.5*(ev(t1(x,b))+ev(t2(x,b)))-ev(x)-lam)); }
        if((m>eps||((1+b)*t[i]<=1&&(1+b)*t[i+1]>=1&&t[i+1]-t[i]>eps*.5))&&t[i+1]-t[i]>0x1p-44){ sp++; T.push_back(.5*(t[i]+t[i+1])); H.push_back(.5*(h[i]+h[i+1])); } }
      T.push_back(1); H.push_back(h.back()); if(sp<=(int)(n*.002)) break; t.swap(T); h.swap(H); iterate(b,eps*.05); } }
};
