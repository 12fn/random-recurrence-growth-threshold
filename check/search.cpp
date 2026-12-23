// NOT part of the proof. search FILE SIGN FROM TO : writes boxes from FROM (far end) towards TO (end next to the threshold).
#include "solve.hpp"
#include "data.hpp"
#include <cstdlib>
int main(int c,char**a){ FILE*f=fopen(a[1],"wb"); int sg=atoi(a[2]); double x=atof(a[3]),to=atof(a[4]); const double star=0.702583232; double EF=c>5?atof(a[5]):.6,WF=c>6?atof(a[6]):.24; int bits=c>7?atoi(a[7]):36; 
  x*=1-sg*1e-15*4; to*=1+sg*1e-15*4; long k=0,tot=0; double wf=WF,ec=1; Solver s; 
  while((to-x)*sg>0){ double D=std::fabs(star-x),y=x+sg*wf*D; if((to-y)*sg<=0) y=to; double Dn=std::fabs(star-y); double b=.5*(x+y),e=EF*ec*.4*Dn; if(k%8==0){ s=Solver(); for(double z=1e-2;z>e;z/=2) s.solve(b,z);} s.solve(b,std::min(e,4e-3));
    Vec t=s.t,h=s.h; for(double&v:h) v=std::ldexp(std::round(std::ldexp(v,bits)),-bits); Drift V(t,h); double r=1; fault=false; if(V.mesh_ok()&&V.bound(sg,std::min(x,y),std::max(x,y))) r=V.correct(1000);
    if(!(r<0)){ wf*=.8; ec*=.85; s=Solver(); for(double z=1e-2;z>e;z/=2) s.solve(b,z); if(wf<1e-3){ printf("stuck at %.15f\n",x); return 1; } continue; }
    write_box(f,std::min(x,y),std::max(x,y),bits,t,h); k++; tot+=V.n; if(k%10==0||y==to) printf("%ld [%.10f %.10f] Delta %.2e N %d wf %.3f total cells %ld\n",k,x,y,D,V.n,wf,tot),fflush(stdout); x=y; wf=std::min(WF,wf*1.1); ec=std::min(1.,ec*1.05); }
  fclose(f); }
