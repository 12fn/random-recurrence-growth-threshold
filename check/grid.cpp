// table of rigorous enclosures of lambda=log sigma at single values of beta.   grid EPS beta1 beta2 ...   (beta as decimals; the box is the double next to it, both neighbours included)
#include "enclose.hpp"
#include <cstdio>
#include <cstdlib>
int main(int c,char**a){ double eps=atof(a[1]); printf("beta      lambda in                          sigma in                         cells\n");
  for(int k=2;k<c;k++){ double b=atof(a[k]),L,R; Solver s; for(double z=1e-2;z>eps;z/=2) s.solve(b,z); s.solve(b,eps);
    if(!enclose(s,dn(b),up(b),L,R)){ printf("%s failed\n",a[k]); continue; }
    // sigma=exp(lambda): printed bounds are widened by 1e-12, far above the error of exp (used for display only)
    printf("%-8s [%.8f, %.8f]  [%.7f, %.7f]  %d\n",a[k],std::floor(L*1e8)/1e8,std::ceil(R*1e8)/1e8,std::floor((std::exp(L)-1e-12)*1e7)/1e7,std::ceil((std::exp(R)+1e-12)*1e7)/1e7,(int)s.t.size()-1); fflush(stdout); } }
