// First checker: rigorous drift bound for one closed interval ("box") of beta. Notation of Section 4 of the paper.
// Every operation is IEEE double, rounded to nearest, then pushed outward by at least one unit in the last place.
// Compile with -ffp-contract=off and without -ffast-math.
#pragma once
#ifdef __FAST_MATH__
#error "do not compile with -ffast-math: the proof needs IEEE arithmetic in the written order"
#endif
#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <cfloat>
static_assert(FLT_EVAL_METHOD==0 && FLT_RADIX==2 && DBL_MANT_DIG==53,"plain IEEE double needed");
typedef std::vector<double> Vec;

// ---------------------------------------------------------------- interval arithmetic
static inline double up(double x){ return x+(std::fabs(x)*0x1p-52+0x1p-1000); }   // >= next double above x
static inline double dn(double x){ return x-(std::fabs(x)*0x1p-52+0x1p-1000); }
static bool fault=false;                                                           // set by a division or logarithm outside its domain
struct I{ double l,u; I(double x=0):l(x),u(x){} I(double a,double b):l(a),u(b){} };
static inline I operator+(I a,I b){ return I(dn(a.l+b.l),up(a.u+b.u)); }
static inline I operator-(I a,I b){ return I(dn(a.l-b.u),up(a.u-b.l)); }
static inline I outer(double p,double q,double r,double s){
  return I(dn(std::min(std::min(p,q),std::min(r,s))),up(std::max(std::max(p,q),std::max(r,s)))); }
static inline I operator*(I a,I b){ return outer(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u); }
static inline I operator/(I a,I b){
  if(!(b.l>0)){ fault=true; return I(0); }                                         // only positive divisors are used
  return outer(a.l/b.l,a.l/b.u,a.u/b.l,a.u/b.u); }
static inline I hull(I a,I b){ return I(std::min(a.l,b.l),std::max(a.u,b.u)); }
static inline double mag(I a){ return std::max(std::fabs(a.l),std::fabs(a.u)); }

// log x = e log 2 + 2 (s + s^3/3 + ... + s^23/23) + tail,  x = m 2^e, 0.7 <= m < 1.4, s = (m-1)/(m+1),
// |s| < 0.18, |tail| < 2|s|^25/(25(1-s^2)) < 2^-64
static inline I log1(double x){
  int e; double m=std::frexp(x,&e); if(m<0.7){ m*=2; e--; }                        // exact
  I s=(I(m)-I(1))/(I(m)+I(1)), z=s*s, p=I(1)/I(23);
  for(int k=21;k>=1;k-=2) p=p*z+I(1)/I(k);
  static const I LN2(0x1.62e42fefa39efp-1,0x1.62e42fefa39f0p-1);
  return I(e)*LN2+I(2)*s*p+I(-0x1p-64,0x1p-64); }
static inline I log_(I a){
  if(!(a.l>0)){ fault=true; return I(0); }
  if(a.l==a.u) return log1(a.l);
  return I(log1(a.l).l,log1(a.u).u); }

// ---------------------------------------------------------------- the checker
struct Drift{                       // sg=+1: proves lambda<0 on the box; sg=-1: proves lambda>0
  int n; const Vec &t,&h; double sg,b0,d; I B;                                     // mesh t, values h, B the box, b0 a point in it, d >= |beta-b0|
  std::vector<I> S;                                                                // slopes of h
  std::vector<int> lo[2],hi[2];                                                    // the cells that can meet image 1 or 2 of cell j: lo[i][j]..hi[i][j]
  Vec U;                                                                           // the bounds U_j

  Drift(const Vec&t_,const Vec&h_):n((int)t_.size()-1),t(t_),h(h_){
    S.resize(n); for(int j=0;j<n;j++) S[j]=(I(h[j+1])-I(h[j]))/(I(t[j+1])-I(t[j])); }
  bool mesh_ok()const{
    if(n<2||(int)h.size()!=n+1||t[0]!=0||t[n]!=1) return false;
    for(int j=0;j<n;j++) if(!(t[j]<t[j+1])) return false;
    for(double x:h) if(!(std::fabs(x)<100)) return false;
    return true; }

  // cell that contains s; a mesh point belongs to the cell on its right, the point 1 to the last cell. Nondecreasing in s.
  int cell(double s)const{ int i=int(std::upper_bound(t.begin(),t.end(),s)-t.begin())-1; return std::max(0,std::min(i,n-1)); }
  static I clip(I s){ return I(std::max(0.,s.l),std::min(1.,s.u)); }
  I at(double s,int k)const{ return I(h[k])+S[k]*(I(s)-I(t[k])); }                 // h at s, by the formula of cell k
  I range(I s,int k0,int k1)const{                                                 // values of h on s; k0,k1 the cells of the ends
    I r=hull(at(s.l,k0),at(s.u,k1)); for(int k=k0+1;k<=k1;k++) r=hull(r,I(h[k])); return r; }
  I val(I s)const{ return range(s,cell(s.l),cell(s.u)); }

  // the factors m_1, m_2 and the images t_1, t_2 (left and right of t=1/(1+beta))
  static I m1(I x,I b){ return I(2)-(I(2)-b)*x; }
  static I m2l(I x,I b){ return I(2)-(I(2)+b)*x; }
  static I T1(double x,double b){ return clip((I(1)-I(x))/m1(x,b)); }
  static I T2l(double x,double b){ return clip((I(1)-I(x))/m2l(x,b)); }
  static I T2r(double x,double b){ return clip((I(1)-I(x))/(I(b)*I(x))); }
  bool isl(double x)const{ return (I(1)-(I(1)+I(B.u))*I(x)).l>=0; }                // 1-x-beta x >= 0 for all beta in the box
  bool isr(double x)const{ return (I(1)-(I(1)+I(B.l))*I(x)).u<=0; }                // 1-x-beta x <= 0 for all beta in the box

  // sg*h(t_i(t)) on a cell against its values at the ends: excess of h over the chord between the end images Tp, Tq (values Hp, Hq),
  // plus |slope of the chord| * (w^2/8) * sup|t_i''|
  double bend(I Tp,I Tq,I Hp,I Hq,double w8,double T2)const{
    if(Tp.l>Tq.l){ std::swap(Tp,Tq); std::swap(Hp,Hq); }
    int k0=cell(Tp.l); I den=Tq-Tp;
    if(!(den.l>0)){ I s(Tp.l,std::max(Tp.u,Tq.u)),r=range(s,k0,cell(s.u)); return up(r.u-r.l); }   // images not separated: total variation of the value
    I sl=(Hq-Hp)/den; double E=0;
    for(int k=k0+1,k1=cell(Tq.u);k<=k1;k++){ I e=I(h[k])-(Hp+sl*(I(t[k])-Tp)); E=std::max(E,sg>0?e.u:-e.l); }
    return up(E+up(up(mag(sl)*w8)*T2)); }

  struct Node{ I F1,H1,F2l,H2l,Dl,F2r,H2r,Dr; };                                   // at a mesh point and beta=b0: images, h there, drift of h
  Node node(int j)const{
    Node N; double x=t[j]; I b(b0); N.F1=T1(x,b0); N.H1=val(N.F1);
    I c=I(.5)*log_(m1(x,b))+I(.5)*N.H1-I(h[j]);
    if(isl(x)){ N.F2l=T2l(x,b0); N.H2l=val(N.F2l); N.Dl=c+I(.5)*(log_(m2l(x,b))+N.H2l); }
    if(isr(x)){ N.F2r=T2r(x,b0); N.H2r=val(N.F2r); N.Dr=c+I(.5)*(log_(b*I(x))+N.H2r); }
    return N; }

  // Step 1: U[j] >= sg*D[h](t) for all t in the closed cell j and all beta in the box
  bool bound(double sigma,double bl,double bh){
    sg=sigma; b0=.5*(bl+bh); d=up(std::max(up(b0-bl),up(bh-b0))); B=I(bl,bh);
    if(!(bl>0.01&&bh<1.9&&bl<=bh)) return false;
    U.assign(n,0); for(int i=0;i<2;i++){ lo[i].assign(n,0); hi[i].assign(n,0); }
    Node P,Q=node(0);
    for(int j=0;j<n;j++){
      P=Q; Q=node(j+1); double a=t[j],e=t[j+1]; I x(a,e);
      bool L=isl(a)&&isl(e),R=isr(a)&&isr(e);
      I R1(T1(e,bh).l,T1(a,bl).u),R2,mk=I(0);                                      // images of cell x box; t_1 decreases in t and beta
      if(L) R2=I(T2l(a,bl).l,T2l(e,bh).u);                                         // t_2 increases in t and beta
      else if(R) R2=I(T2r(e,bh).l,T2r(a,bl).u);                                    // t_2 decreases in t and beta
      else { I q=m2l(x,B),r=B*x; mk=I(std::max(q.l,r.l),std::max(q.u,r.u));        // m_2 = max(2-(2+beta)t, beta t)
        R2=I(clip((I(1)-I(e))/I(mk.u)).l,1); }
      lo[0][j]=cell(R1.l); hi[0][j]=cell(R1.u); lo[1][j]=cell(R2.l); hi[1][j]=cell(R2.u);
      I s1=S[lo[0][j]]; for(int k=lo[0][j]+1;k<=hi[0][j];k++) s1=hull(s1,S[k]);
      I M1(m1(e,B).l,m1(a,B).u);
      if(L||R){
        I s2=S[lo[1][j]]; for(int k=lo[1][j]+1;k<=hi[1][j];k++) s2=hull(s2,S[k]);
        double w=up(e-a),w8=up(up(w*w)*.125); I tt=(I(1)-x)*x;
        I db=I(.5)*(x/M1)-I(.5)*s1*(tt/(M1*M1));                                   // dD/dbeta, first image
        I c1=(I(2)-B)/M1,c2; double g2,T21=(I(2)*B*(I(2)-B)/(M1*M1*M1)).u,T22,v;
        if(L){
          I M2(m2l(e,B).l,m2l(a,B).u); db=db-I(.5)*(x/M2)+I(.5)*s2*(tt/(M2*M2));
          c2=(I(2)+B)/M2; T22=(I(2)*B*(I(2)+B)/(M2*M2*M2)).u;
          v=sg>0?std::max(P.Dl.u,Q.Dl.u):-std::min(P.Dl.l,Q.Dl.l);
          v=up(v+up(.5*bend(P.F2l,Q.F2l,P.H2l,Q.H2l,w8,T22))); }
        else {
          db=db+I(.5)/B-I(.5)*s2*((I(1)-x)/(B*B*x));
          c2=I(1)/x; T22=(I(2)/(B*x*x*x)).u;
          v=sg>0?std::max(P.Dr.u,Q.Dr.u):-std::min(P.Dr.l,Q.Dr.l);
          v=up(v+up(.5*bend(P.F2r,Q.F2r,P.H2r,Q.H2r,w8,T22))); }
        g2=(I(.5)*(c1*c1+c2*c2)).u;                                                // bound for the second derivative of the logarithms
        v=up(v+up(.5*bend(P.F1,Q.F1,P.H1,Q.H1,w8,T21)));
        U[j]=up(up(v+up(w8*g2))+up(d*mag(db))); }
      else {                                                                       // 1-t-beta t may vanish: ranges only
        I D=I(.5)*(log_(M1)+log_(mk))+I(.5)*(range(R1,lo[0][j],hi[0][j])+range(R2,lo[1][j],hi[1][j]))-hull(I(h[j]),I(h[j+1]));
        U[j]=sg>0?D.u:-D.l; }
      if(!(U[j]<1e3)) return false; }
    return !fault; }

  // Step 2: looks for g with U_j + (max of g on image 1 + max of g on image 2)/2 - g_j < 0 for every cell j.
  // Returns the smallest certified maximum of the left side. Any g is allowed, so nothing has to be proved about the iteration.
  double mx(const Vec&g,int i,int j)const{ double m=g[lo[i][j]]; for(int k=lo[i][j]+1;k<=hi[i][j];k++) m=std::max(m,g[k]); return m; }
  double correct(int iters,double stop=0){
    Vec g(U),f(n); double best=INFINITY;
    for(int it=0;it<iters;it++){
      double r=-INFINITY,top=-INFINITY;
      for(int j=0;j<n;j++){ double s=up(mx(g,0,j)+mx(g,1,j)); f[j]=up(U[j]+.5*s); r=std::max(r,up(f[j]-g[j])); top=std::max(top,f[j]); }
      best=std::min(best,r); if(best<stop) break;
      for(int j=0;j<n;j++) g[j]=f[j]-top; }
    return best; }
};
