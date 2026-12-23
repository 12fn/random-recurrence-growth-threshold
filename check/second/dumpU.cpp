// prints my bounds U_j with random points (t,beta) of the cell x box, plus the local h data
#include "ref.hpp"
#define main main_unused
#include "refcheck.cpp"
#undef main
int main(int c,char**v){ FILE*f=fopen(v[1],"rb"); int S=atoi(v[2]),m=atoi(v[3]); srand48(77); while(1){ Box B;B.S=S;int32_t n,bits; if(fread(&B.b0,8,1,f)!=1)break; if(fread(&B.b1,8,1,f)!=1||fread(&n,4,1,f)!=1||fread(&bits,4,1,f)!=1)return 1; B.s.resize(n+1);B.h.resize(n+1);int64_t a=0,h=0;for(int i=0;i<=n;i++){uint64_t p,z;if(!var(f,p)||!var(f,z))return 1;a+=p;h+=(z&1)?-(int64_t)(z>>1)-1:(int64_t)(z>>1);B.s[i]=ldexp((double)a,-44);B.h[i]=ldexp((double)h,-bits);}
 Prep P;prepare(B,B.b0,B.b1,P); auto loc=[&](double u){int i=std::upper_bound(B.s.begin(),B.s.end(),u)-B.s.begin()-1;return std::max(0,std::min(i,n-1));}; int jk=loc(1/(1+B.b0)); int jm=std::max_element(P.U.begin(),P.U.end())-P.U.begin();
 for(int k=0;k<m;k++){ int j=k<5?jk-2+k:k<25?jm:k==25?0:k==26?n-1:(int)(drand48()*n); double u=drand48(),w=drand48(); if(k%3==0)u=k%2;if(k%4==0)w=(k/4)%2; double t=B.s[j]+(B.s[j+1]-B.s[j])*u,b=B.b0+(B.b1-B.b0)*w; double q=std::fabs(1-t-b*t)+1-t; int i1=loc((1-t)/(2-(2-b)*t)),i2=loc((1-t)/q);
  printf("%d %a %a %lld %d %d %d %d %d %d",S,b,t,(long long)P.U[j],P.a1[j],P.b1[j],P.a2[j],P.b2[j],i1,i2); for(int i:{i1,i2,j})printf(" %a %a %a %a",B.s[i],B.s[i+1],B.h[i],B.h[i+1]);puts("");}}}
