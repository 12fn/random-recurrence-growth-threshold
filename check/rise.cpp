// rise FROM TO WIDTH EPS: encloses lambda on consecutive boxes and reports the smallest number of boxes G such that lambda(beta)<lambda(beta')
// is certified for all pairs with beta' at least G+1 boxes later. Boxes [k*WIDTH,(k+1)*WIDTH], WIDTH=1/INTEGER.
#include "enclose.hpp"
#include <cstdio>
#include <cstdlib>
int main(int c,char**a){ double M=atof(a[3]); long k0=std::lround(atof(a[1])*M),k1=std::lround(atof(a[2])*M); double eps=atof(a[4]); Vec lo,hi; Solver s; long cells=0;
  for(long k=k0;k<k1;k++){ double bl=dn(k/M),bh=up((k+1)/M),b=.5*(bl+bh),L,R; if((k-k0)%25==0){ s=Solver(); for(double z=1e-2;z>eps;z/=2) s.solve(b,z);} s.solve(b,eps);
    if(!enclose(s,bl,bh,L,R)){ printf("failed at %f\n",bl); return 1; } lo.push_back(L); hi.push_back(R); cells+=s.t.size()-1;
    if((k-k0)%5000==0){ printf("  beta=%.5f  lambda in [%.6f,%.6f]\n",bl,L,R); fflush(stdout);} }
  long n=lo.size(),G=0; for(long i=0,j;i<n;i++){ for(j=n-1;j>i&&lo[j]>hi[i];j--); G=std::max(G,j-i); }   // j = last box not certified above box i
  double w=0; for(long i=0;i<n;i++) w=std::max(w,hi[i]-lo[i]);
  printf("boxes %ld, cells %ld, widest enclosure %.2e. CERTIFIED: lambda(b)<lambda(b') for all %s<=b<b'<=%s with b'-b >= %ld/%s\n",n,cells,w,a[1],a[2],G+2,a[3]); }
