// Own test function (floating, untrusted) + exact checker.  own beta0 beta1 S N0 iters [refine]
#include "ref.hpp"
#include <cstring>
static double interp(const std::vector<double>&s,const std::vector<double>&h,double u,size_t&x){ size_t N=s.size()-1; if(x>=N)x=N-1; while(x>0&&s[x]>u)x--; while(x+1<N&&s[x+1]<u)x++; double w=(u-s[x])/(s[x+1]-s[x]); return h[x]+w*(h[x+1]-h[x]); }
void make(double b,std::vector<double>&s,std::vector<double>&h,int it,int refine){
 for(int rd=0;;rd++){ size_t N=s.size()-1; std::vector<double> ph(N+1),n(N+1),w1(N+1),w2(N+1); std::vector<int> i1(N+1),i2(N+1); size_t a=0,c=0;
  for(size_t i=0;i<=N;i++){ double t=s[i],m1=2-(2-b)*t,m2=std::fabs(1-t-b*t)+1-t; ph[i]=.5*log(m1)+.5*log(m2);
   auto loc=[&](double u,size_t&x,int&ii,double&w){ if(u>1)u=1; if(x>=N)x=N-1; while(x>0&&s[x]>u)x--; while(x+1<N&&s[x+1]<u)x++; ii=x; w=(u-s[x])/(s[x+1]-s[x]); };
   loc((1-t)/m1,a,i1[i],w1[i]); loc((1-t)/m2,c,i2[i],w2[i]); }
  if(h.size()!=N+1) h.assign(N+1,0);
  for(int k=0;k<(rd==refine?it:60);k++){ double m=0; for(size_t i=0;i<=N;i++){ n[i]=ph[i]+.5*(h[i1[i]]+w1[i]*(h[i1[i]+1]-h[i1[i]])+h[i2[i]]+w2[i]*(h[i2[i]+1]-h[i2[i]])); } m=n[N/2]; for(size_t i=0;i<=N;i++) h[i]=n[i]-m; }
  if(rd==refine) return;
  // refine: split cells whose jump of h exceeds the median-ish level
  std::vector<double> d(N); for(size_t i=0;i<N;i++) d[i]=std::fabs(h[i+1]-h[i]); std::vector<double> e=d; std::nth_element(e.begin(),e.begin()+N*6/10,e.end()); double q=e[N*6/10];
  std::vector<double> s2,h2; for(size_t i=0;i<N;i++){ s2.push_back(s[i]);h2.push_back(h[i]); if(d[i]>q&&s[i+1]-s[i]>1e-11){ s2.push_back(.5*(s[i]+s[i+1])); h2.push_back(.5*(h[i]+h[i+1])); } } s2.push_back(1);h2.push_back(h[N]); s.swap(s2);h.swap(h2);
 }}
int main(int c,char**v){ try{ Box B; B.b0=atof(v[1]);B.b1=atof(v[2]);B.S=atoi(v[3]); size_t N=atoll(v[4]); int it=atoi(v[5]),rf=c>6?atoi(v[6]):0;
 B.s.resize(N+1); for(size_t i=0;i<=N;i++) B.s[i]=(double)i/N; make(.5*(B.b0+B.b1),B.s,B.h,it,rf);
 Prep P; prepare(B,B.b0,B.b1,P); Res r=solve(P,400,false); printf("beta [%.17g,%.17g] S=%d cells %zu  h alone: max SD=%.3e  with corrector: S*D <= %.6e  => %s\n",B.b0,B.b1,B.S,r.cells,r.maxU,r.bound,r.ok?(B.S>0?"DECAY PROVED":"GROWTH PROVED"):"no conclusion");
 }catch(Bad b){printf("reject %s\n",b.w); return 1; } return 0; }
