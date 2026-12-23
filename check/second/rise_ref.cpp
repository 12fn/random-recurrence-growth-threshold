// lambda on 10,000 intervals of length 1/20000 in [0.5,1], with own test functions and the second checker: rise at distance >= 0.0007.
// boxes [k/20000,(k+1)/20000] rounded outward to 2^-52, k=10000..19999
#define main own_main
#include "own.cpp"
#undef main
int main(int c,char**v){ int M=20000; int k0=c>1?atoi(v[1]):10000,k1=c>2?atoi(v[2]):20000; std::vector<double> lo,hi; double w=0; std::vector<double> s,h; long cells=0;
 for(int k=k0;k<k1;k++){ Box B; B.b0=ldexp((double)(long long)((((I)k)<<52)/M),-52); B.b1=ldexp((double)(long long)((((I)(k+1))<<52)/M+1),-52);
  if((k-k0)%50==0){ s.resize(1001);h.clear(); for(int i=0;i<=1000;i++)s[i]=i/1000.; make(.5*(B.b0+B.b1),s,h,100,6);} else make(.5*(B.b0+B.b1),s,h,60,0);
  B.s=s;B.h=h; cells+=s.size()-1; double r[2]; for(int z=0;z<2;z++){ B.S=z?-1:1; Prep P; prepare(B,B.b0,B.b1,P); r[z]=solve(P,60,false).bound; r[z]+=1e-15; }
  hi.push_back(r[0]);lo.push_back(-r[1]); w=std::max(w,r[0]+r[1]); if(k%1000==0){printf("  %.5f [%.6f,%.6f] cells %zu\n",B.b0,-r[1],r[0],s.size()-1);fflush(stdout);} }
 int n=lo.size(),G=0; for(int i=0;i<n;i++) for(int j=n-1;j>i;j--) if(!(lo[j]>hi[i])){ G=std::max(G,j-i); break; }
 printf("boxes %d cells %ld widest %.3e largest uncertified index distance %d => rise certified for distance >= %d/%d = %.5f\n",n,cells,w,G,G+2,M,(G+2.)/M); }
