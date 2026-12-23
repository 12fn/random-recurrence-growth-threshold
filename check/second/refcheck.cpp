// refcheck FILE S FROMnum TOnum [split] : ends as integers *10^-12, FROM = far end, TO = end next to the threshold. 
// A box that fails is cut into 2, 4, ... at most split (8) parts. Own decoder, own checker, exact coverage.
#include "ref.hpp"
static bool var(FILE*f,uint64_t&x){ x=0; for(int s=0;s<70;s+=7){ int c=getc(f); if(c<0) return false; if(s==63&&c>1) return false; x|=(uint64_t)(c&127)<<s; if(!(c&128)) return true; } return false; }
int main(int c,char**v){ if(c<5) return 2; FILE*f=fopen(v[1],"rb"); int S=atoi(v[2]); if(!f) return 2; long long F=atoll(v[3]),T=atoll(v[4]); int maxsplit=c>5?atoi(v[5]):8; double prev=0; long k=0,cells=0,sub=0; double weak=-1e9; I first=0,last=0;
 while(1){ Box B; B.S=S; int32_t n,bits; if(fread(&B.b0,8,1,f)!=1) break; if(fread(&B.b1,8,1,f)!=1||fread(&n,4,1,f)!=1||fread(&bits,4,1,f)!=1||n<1||bits<0||bits>52){puts("REJECT header");return 1;}
  B.s.resize(n+1);B.h.resize(n+1); int64_t a=0,h=0; for(int i=0;i<=n;i++){ uint64_t p,z; if(!var(f,p)||!var(f,z)){puts("REJECT truncated");return 1;} a+=(int64_t)p; h+=(z&1)?-(int64_t)(z>>1)-1:(int64_t)(z>>1); B.s[i]=ldexp((double)a,-44);B.h[i]=ldexp((double)h,-bits);} 
  if(!(B.b0<=B.b1)){puts("REJECT box");return 1;} double in=S>0?B.b0:B.b1,out=S>0?B.b1:B.b0; if(k==0) first=toQ(in); else if(in!=prev){puts("REJECT gap");return 1;} prev=out; last=toQ(out);
  bool ok=false; double w=0; int K=1; try{ for(;K<=maxsplit&&!ok;K*=2){ ok=true; w=-1e9; double x=B.b0; for(int i=1;i<=K&&ok;i++){ double y=i==K?B.b1:B.b0+(B.b1-B.b0)*i/K; Prep P; prepare(B,x,y,P); Res r=solve(P,600,true); w=std::max(w,r.bound); ok=r.ok; x=y; sub++; } } }catch(Bad e){ printf("REJECT %s box %ld\n",e.w,k); return 1; }
  if(!ok){ printf("REJECT box %ld [%.12f,%.12f] bound %.3e\n",k,B.b0,B.b1,w); return 1; } if(K>2) printf("  box %ld needed %d sub-boxes\n",k,K/2);
  k++; cells+=n; weak=std::max(weak,w); }
 if(!k){puts("REJECT empty");return 1;} I E=1000000000000LL; bool cov=S>0?(first*E<=(I)F*ONE&&last*E>=(I)T*ONE):(first*E>=(I)F*ONE&&last*E<=(I)T*ONE);
 printf("%s: S=%d on [%lld,%lld]e-12 boxes %ld cells %ld\n",cov?"second checker, CONFIRMED":"second checker, REJECT coverage",S,std::min(F,T),std::max(F,T),k,cells); return !cov; }
