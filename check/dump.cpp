// Test helper for test_bounds.py: prints random points in random cells with the claimed bound U and the cells of the images.  dump FILE SIGN COUNT
#include "data.hpp"
#include <cstdlib>
static uint64_t state=12345;
static double rnd(){ state=state*6364136223846793005ull+1442695040888963407ull; return std::ldexp((double)(state>>11),-53); }    // in [0,1)
int main(int c,char**a){
  if(c<4) return 2;
  FILE*f=fopen(a[1],"rb"); int sg=atoi(a[2]),m=atoi(a[3]),p; Box b; if(!f) return 2;
  while((p=getc(f))!=EOF){ ungetc(p,f);
    if(!read_box(f,b)) return 1;
    Drift D(b.t,b.h); if(!D.bound(sg,b.bl,b.bh)) return 1;
    int top=int(std::max_element(D.U.begin(),D.U.end())-D.U.begin()),corner=D.cell(1/(1+b.bl));
    for(int k=0;k<m;k++){
      int j=k==0?top:k==1?corner:k==2?0:k==3?D.n-1:std::min(D.n-1,int(rnd()*D.n));
      double be=b.bl+(b.bh-b.bl)*rnd(),x=b.t[j]+(b.t[j+1]-b.t[j])*rnd();
      double q=std::fabs(1-x-be*x)+1-x,s1=(1-x)/(2-(2-be)*x),s2=(1-x)/q; int i1=D.cell(s1),i2=D.cell(s2);
      printf("%d %a %a %a %d %d %d %d %d %d %d",sg,be,x,D.U[j],D.lo[0][j],D.hi[0][j],D.lo[1][j],D.hi[1][j],i1,i2,j);
      for(int i:{i1,i2,j}) printf(" %a %a %a %a",b.t[i],b.t[i+1],b.h[i],b.h[i+1]);
      printf("\n"); } } }
