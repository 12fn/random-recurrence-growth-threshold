// checker FILE SIGN FROM TO [verbose]: verifies that the boxes in FILE cover the interval between FROM and TO without a gap (decimals with
// at most 12 digits) and proves lambda<0 (SIGN=1) or lambda>0 (SIGN=-1) on every box. Nothing about the origin of the data is trusted.
#include "data.hpp"
#include <cstdlib>
int main(int c,char**a){
  if(c<5) return 2;
  FILE*f=fopen(a[1],"rb"); int sg=atoi(a[2]); if(!f||(sg!=1&&sg!=-1)) return 2;
  double E12=1e12,from=std::round(atof(a[3])*E12),to=std::round(atof(a[4])*E12);   // integers = decimals*10^12, exact
  Box b; double x=0,first=0,m0=1e9; long k=0,cells=0,mx=0; int p;
  while((p=getc(f))!=EOF){ ungetc(p,f);
    if(!read_box(f,b)){ printf("REJECTED: bad file\n"); return 1; }
    double in=sg>0?b.bl:b.bh,out=sg>0?b.bh:b.bl;                                    // boxes run towards the threshold: sign +1 upwards, sign -1 downwards
    if(k==0) first=in; else if(in!=x){ printf("REJECTED: gap\n"); return 1; }
    x=out; if(!(b.bl<b.bh)){ printf("REJECTED: empty box\n"); return 1; }
    Drift D(b.t,b.h); double r=1; if(D.mesh_ok()&&D.bound(sg,b.bl,b.bh)) r=D.correct(2000);
    if(!(r<0)){ printf("REJECTED: no proof on [%.12f, %.12f], bound %.1e\n",b.bl,b.bh,r); return 1; }
    k++; cells+=D.n; mx=std::max(mx,(long)D.n); m0=std::min(m0,b.bh-b.bl);
    if(c>5){ printf("box %ld [%.13f, %.13f] cells %d bound %.2e\n",k,b.bl,b.bh,D.n,r); fflush(stdout); } }
  if(!k){ printf("REJECTED: empty file\n"); return 1; }
  I e0=I(first)*I(E12),e1=I(x)*I(E12); bool ok=sg>0?(e0.u<=from&&e1.l>=to):(e0.l>=from&&e1.u<=to);
  if(!ok) printf("REJECTED: not covered. ");
  printf("lambda %s 0 between %s and %s: %s, %ld boxes, %ld cells, largest mesh %ld, narrowest box %.2e\n",sg>0?"<":">",a[3],a[4],ok?"PROVED":"no proof",k,cells,mx,m0);
  return !ok; }
