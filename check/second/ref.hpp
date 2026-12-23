// Second checker, written by the AI referee from the mathematics, not from verify.hpp. Exact integer arithmetic, scale 2^-56, all bounds one
// sided by floor or ceiling. On each cell h is replaced by an affine majorant over the whole image (sweep in t and beta together); then
// the mean value form at the centre of the rectangle cell x box, with an interval gradient. No second derivatives. Own logarithm.
#pragma once
#ifdef __FAST_MATH__
#error "do not compile with -ffast-math"
#endif
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
typedef __int128 I; typedef int64_t L;
const int Q=56; const I ONE=(I)1<<Q; const int PQ=30; // slopes: scale 2^-30
struct Bad{const char*w;};
inline I mul(I a,I b){I r; if(__builtin_mul_overflow(a,b,&r)) throw Bad{"overflow"}; return r;}
inline I shl(I a,int s){return mul(a,(I)1<<s);}
inline I fsh(I a,int s){return a>>s;}            // floor (arithmetic shift)
inline I csh(I a,int s){return -((-a)>>s);}      // ceil
inline I fdiv(I a,I b){ if(b<=0) throw Bad{"div"}; I q=a/b; if(a%b<0) q--; return q;}
inline I cdiv(I a,I b){return -fdiv(-a,b);}
struct Iv{I lo,hi;};
inline Iv operator+(Iv a,Iv b){return{a.lo+b.lo,a.hi+b.hi};}
inline Iv operator-(Iv a,Iv b){return{a.lo-b.hi,a.hi-b.lo};}
inline Iv neg(Iv a){return{-a.hi,-a.lo};}
inline Iv mulsh(Iv a,Iv b,int s){I p=mul(a.lo,b.lo),q=mul(a.lo,b.hi),r=mul(a.hi,b.lo),t=mul(a.hi,b.hi);
  return{fsh(std::min(std::min(p,q),std::min(r,t)),s),csh(std::max(std::max(p,q),std::max(r,t)),s)};}
inline I iabs(Iv a){return std::max(a.hi,-a.lo);}
// ---- logarithm: value scale 62, error proven <16 units, returned at scale 56 outward
struct LogT{ I c[128],ln2; // scale 100
  static I atanh2(I a,I b){ // 2 atanh(a/b), a/b<=1/3, scale 100, truncation error < 80 units
    I t=fdiv(mul((I)1<<100,a),b), s=0; for(int k=0;k<40;k++){ s+=t/(2*k+1); t=fdiv(mul(fdiv(mul(t,a),b),a),b);} return 2*s; }
  LogT(){ ln2=atanh2(1,3); for(int i=0;i<128;i++) c[i]=atanh2(2*i+1,512+2*i+1);} };
static const LogT LT;
inline Iv ilog(I m){ // m>0 integer at scale 56 -> enclosure of log(m/2^56)
  if(m<=0||m>=((I)1<<62)) throw Bad{"log"};
  int e=63-__builtin_clzll((unsigned long long)m); I f=(I)m<<(62-e); // f in [2^62,2^63)
  int i=(int)((f>>55)&127); I c=((I)1<<62)+((I)(2*i+1)<<54);
  I s=((f-c)<<62)/(f+c); I s2=(s*s)>>62, s3=(s2*s)>>62, s5=(s3*s2)>>62;
  I v=2*s+2*s3/3+2*s5/5; // tail 2|s|^7/7 <2^-63 with |s|<2^-9
  I lc=LT.c[i]+(I)(e-56)*LT.ln2; v+=lc>>38;
  return{fsh(v-16,6),csh(v+16,6)}; }
// ---- certificate
struct Box{ double b0,b1; int S; std::vector<double> s,h; };
struct Res{ bool ok; double bound; int iters; size_t cells; const char*why; double maxU; };
inline I toQ(double x){ return (I)llrint(ldexp(x,Q)); }
struct Prep{ std::vector<L> s,k,U; std::vector<int> a1,b1,a2,b2; int S; };
// upper bound of k at u inside cell c
inline I kup(const Prep&P,size_t c,I u){ return (I)P.k[c]+cdiv(mul((I)P.k[c+1]-P.k[c],u-P.s[c]),(I)P.s[c+1]-P.s[c]); }
inline I kdn(const Prep&P,size_t c,I u){ return (I)P.k[c]+fdiv(mul((I)P.k[c+1]-P.k[c],u-P.s[c]),(I)P.s[c+1]-P.s[c]); }
// affine majorant k(u)<=c+p u on [lo,hi]; closed cells met: a..b
inline void major(const Prep&P,I lo,I hi,size_t&hint,int&a,int&b,I&p,I&c,bool flat){
  const L*s=P.s.data(); size_t N=P.s.size()-1; lo=std::max(lo,(I)0); hi=std::min(hi,ONE); if(lo>hi) throw Bad{"range"};
  size_t x=std::min(hint,N-1); while(x>0&&(I)s[x]>=lo) x--; while(x+1<N&&(I)s[x+1]<lo) x++; // s[x]<lo (or x=0), s[x+1]>=lo : touching cell included
  size_t y=x; while(y+1<N&&(I)s[y+1]<=hi) y++; hint=x; a=x; b=y; // s[y]<=hi, s[y+1]>hi or last
  I vl=kup(P,x,lo), vh=kup(P,y,hi); p=0;
  if(!flat&&hi>lo) p=(I)llrint((double)(vh-vl)/(double)(hi-lo)*(double)(1<<PQ));
  c=std::max(vl-fsh(mul(p,lo),PQ),vh-fsh(mul(p,hi),PQ));
  for(size_t z=x+1;z<=y;z++) c=std::max(c,(I)P.k[z]-fsh(mul(p,s[z]),PQ)); }
inline void prepare(const Box&B,double beta0,double beta1,Prep&P){
  size_t N=B.s.size()-1; if(B.s.size()<2||B.h.size()!=B.s.size()) throw Bad{"size"};
  if(B.s[0]!=0||B.s[N]!=1) throw Bad{"ends"}; if(B.S!=1&&B.S!=-1) throw Bad{"sign"};
  P.S=B.S; P.s.resize(N+1);P.k.resize(N+1);P.U.resize(N);P.a1.resize(N);P.b1=P.a1;P.a2=P.a1;P.b2=P.a1;
  for(size_t i=0;i<=N;i++){ if(!(std::fabs(B.h[i])<4)||!(B.s[i]>=0&&B.s[i]<=1)) throw Bad{"value"};
    P.s[i]=toQ(B.s[i]);P.k[i]=toQ(B.h[i])*B.S; if(i&&P.s[i]<=P.s[i-1]) throw Bad{"mesh"}; }
  I bl=toQ(beta0),bh=toQ(beta1); if(ldexp((double)bl,-Q)!=beta0||ldexp((double)bh,-Q)!=beta1||bl>bh||bl<=0||bh>=2*ONE) throw Bad{"beta"};
  I bc=(bl+bh)>>1, rb=std::max(bc-bl,bh-bc); size_t h1=N-1,h2=0; const I T=2*ONE; Iv BB{bl,bh};
  for(size_t j=0;j<N;j++){ I tl=P.s[j],th=P.s[j+1],tc=(tl+th)>>1,r=std::max(tc-tl,th-tc);
    Iv TT{tl,th}, U1{ONE-th,ONE-tl};
    // m1 = 2-(2-b)t : decreasing in t, increasing in b
    Iv m1{T-csh(mul(T-bl,th),Q),T-fsh(mul(T-bh,tl),Q)};
    I m1ll=T-csh(mul(T-bl,tl),Q), m1hh=T-fsh(mul(T-bh,th),Q); // lower of m1(tl,bl); upper of m1(th,bh)
    I t1hi=cdiv(shl(ONE-tl,Q),m1ll), t1lo=fdiv(shl(ONE-th,Q),m1hh);
    I p1,c1,p2,c2; major(P,t1lo,t1hi,h1,P.a1[j],P.b1[j],p1,c1,false);
    // sign of 1-t-bt
    bool left = shl(ONE-th,Q)-mul(bh,th)>=0, right = shl(ONE-tl,Q)-mul(bl,tl)<=0;
    I m1cu=T-fsh(mul(T-bc,tc),Q), m1cl=T-csh(mul(T-bc,tc),Q);
    Iv lg1{ilog(m1cl).lo,ilog(m1cu).hi};
    Iv t1c{fdiv(shl(ONE-tc,Q),m1cu),cdiv(shl(ONE-tc,Q),m1cl)};
    Iv im1{fdiv(ONE<<Q,m1.hi),cdiv(ONE<<Q,m1.lo)}; // 1/m1 on the rectangle
    Iv im1s=mulsh(im1,im1,Q);
    Iv q{fdiv(shl((I)P.k[j+1]-P.k[j],PQ),th-tl),cdiv(shl((I)P.k[j+1]-P.k[j],PQ),th-tl)};
    I kc=kdn(P,j,tc); I S=P.S; Iv p1v{p1,p1};
    Iv d1t=neg(mulsh(BB,im1s,Q)), d1b=neg(mulsh(mulsh(TT,U1,Q),im1s,Q));
    Iv l1t=neg(mulsh(Iv{T-bh,T-bl},im1,Q)), l1b=mulsh(TT,im1,Q);
    if(left||right){ Iv m2,lg2,t2c,d2t,d2b,l2t,l2b; I t2lo,t2hi;
      if(left){ m2={T-csh(mul(T+bh,th),Q),T-fsh(mul(T+bl,tl),Q)};
        I mlu=m2.hi, mhl=m2.lo; t2lo=fdiv(shl(ONE-tl,Q),mlu); t2hi=mhl>0?cdiv(shl(ONE-th,Q),mhl):ONE; if(m2.lo<=0) throw Bad{"m2"};
        Iv mc{T-csh(mul(T+bc,tc),Q),T-fsh(mul(T+bc,tc),Q)}; lg2={ilog(mc.lo).lo,ilog(mc.hi).hi}; t2c={fdiv(shl(ONE-tc,Q),mc.hi),cdiv(shl(ONE-tc,Q),mc.lo)};
        Iv im{fdiv(ONE<<Q,m2.hi),cdiv(ONE<<Q,m2.lo)}, ims=mulsh(im,im,Q);
        d2t=mulsh(BB,ims,Q); d2b=mulsh(mulsh(TT,U1,Q),ims,Q); l2t=neg(mulsh(Iv{T+bl,T+bh},im,Q)); l2b=neg(mulsh(TT,im,Q));
      } else { m2={fsh(mul(bl,tl),Q),csh(mul(bh,th),Q)}; if(m2.lo<=0) throw Bad{"m2"};
        t2hi=cdiv(shl(ONE-tl,Q),m2.lo); t2lo=fdiv(shl(ONE-th,Q),m2.hi);
        Iv mc{fsh(mul(bc,tc),Q),csh(mul(bc,tc),Q)}; lg2={ilog(mc.lo).lo,ilog(mc.hi).hi}; t2c={fdiv(shl(ONE-tc,Q),mc.hi),cdiv(shl(ONE-tc,Q),mc.lo)};
        Iv it{fdiv(ONE<<Q,th),cdiv(ONE<<Q,tl)}, ib{fdiv(ONE<<Q,bh),cdiv(ONE<<Q,bl)};
        d2t=neg(mulsh(mulsh(it,it,Q),ib,Q)); d2b=neg(mulsh(mulsh(U1,it,Q),mulsh(ib,ib,Q),Q)); l2t=it; l2b=ib;
      }
      major(P,t2lo,t2hi,h2,P.a2[j],P.b2[j],p2,c2,false); Iv p2v{p2,p2};
      // twice G at the centre, upper
      Iv lg=lg1+lg2; I G2=(S>0?lg.hi:-lg.lo)+c1+c2+mulsh(p1v,t1c,PQ).hi+mulsh(p2v,t2c,PQ).hi-2*kc;
      Iv lt=l1t+l2t, lb=l1b+l2b; if(S<0){lt=neg(lt);lb=neg(lb);}
      Iv Gt=lt+mulsh(p1v,d1t,PQ)+mulsh(p2v,d2t,PQ)-Iv{2*q.lo*(1<<(Q-PQ)),2*q.hi*(1<<(Q-PQ))};
      Iv Gb=lb+mulsh(p1v,d1b,PQ)+mulsh(p2v,d2b,PQ);
      I u2=G2+csh(mul(iabs(Gt),r),Q)+csh(mul(iabs(Gb),rb),Q);
      if(u2>64*ONE||u2<-64*ONE) throw Bad{"U"}; P.U[j]=(L)csh(u2,1);
    } else { // corner cell: ranges. m2=max(2-(2+b)t, b t)
      Iv m2{fsh(mul(bl,tl),Q),std::max(T-fsh(mul(T+bl,tl),Q),csh(mul(bh,th),Q))}; if(m2.lo<=0) throw Bad{"m2"};
      I ta=fdiv(shl(ONE-tl,Q),T-fsh(mul(T+bl,tl),Q)), tb=fdiv(shl(ONE-th,Q),csh(mul(bh,th),Q));
      major(P,std::min(ta,tb),ONE,h2,P.a2[j],P.b2[j],p2,c2,true);
      Iv lg=Iv{ilog(m1.lo).lo,ilog(m1.hi).hi}+Iv{ilog(m2.lo).lo,ilog(m2.hi).hi};
      I mp=std::max(mulsh(p1v,Iv{t1lo,t1hi},PQ).hi,(I)-ONE*64);
      I u2=(S>0?lg.hi:-lg.lo)+c1+mp+c2-2*std::min((I)P.k[j],(I)P.k[j+1]); if(u2>64*ONE||u2<-64*ONE) throw Bad{"U"}; P.U[j]=(L)csh(u2,1);
    }
  } }
// max over cells a..b of g
inline L rmax(const std::vector<L>&g,int a,int b){ L m=g[a]; for(int i=a+1;i<=b;i++) if(g[i]>m) m=g[i]; return m; }
inline Res solve(const Prep&P,int maxit,bool decide){ // smallest max(Tg-g) seen; exact in integers, twice the value
  size_t N=P.U.size(); std::vector<L> g(N,0),n(N); I best=(I)1<<100; int it; L mu=P.U[0]; for(L u:P.U) mu=std::max(mu,u);
  for(it=0;it<maxit;it++){ I worst=-((I)1<<100);
    for(size_t j=0;j<N;j++){ I v=2*(I)P.U[j]+rmax(g,P.a1[j],P.b1[j])+rmax(g,P.a2[j],P.b2[j]); worst=std::max(worst,v-2*(I)g[j]); n[j]=(L)csh(v,1); }
    if(worst<best) best=worst; if(decide&&best<0) break; g.swap(n); L sh=g[0]; for(auto&x:g){ x-=sh; if(x>((L)1<<61)||x<-((L)1<<61)) throw Bad{"g"}; } }
  return{best<0,ldexp((double)best,-Q-1),it+1,N,"",ldexp((double)mu,-Q)}; }
