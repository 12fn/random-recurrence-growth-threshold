// Certificate file = sequence of boxes: double bl, double bh, int32 n, int32 bits, then n+1 pairs of varints:
// increment of t in units 2^-44, increment of h in units 2^-bits (zigzag). All decoded values are exact doubles.
#pragma once
#include "verify.hpp"
#include <cstdio>
struct Box{ double bl,bh; Vec t,h; };
static inline void putv(FILE*f,uint64_t x){ while(x>127){ putc(int(x&127)|128,f); x>>=7; } putc(int(x),f); }
static inline bool getv(FILE*f,uint64_t&x){ x=0; for(int s=0;s<64;s+=7){ int c=getc(f); if(c==EOF) return false; x|=uint64_t(c&127)<<s; if(c<128) return true; } return false; }
static inline bool read_box(FILE*f,Box&b){ int32_t n,bits; if(fread(&b.bl,8,1,f)!=1||fread(&b.bh,8,1,f)!=1||fread(&n,4,1,f)!=1||fread(&bits,4,1,f)!=1||n<2||n>200000000||bits<1||bits>44) return false;
  b.t.resize(n+1); b.h.resize(n+1); int64_t T=0,H=0; uint64_t a,z; for(int i=0;i<=n;i++){ if(!getv(f,a)||!getv(f,z)) return false; T+=(int64_t)a; H+=(int64_t)(z>>1)^-(int64_t)(z&1);
    if(T<0||T>(int64_t(1)<<44)||H>(int64_t(1)<<50)||H<-(int64_t(1)<<50)) return false;
    b.t[i]=std::ldexp((double)T,-44); b.h[i]=std::ldexp((double)H,-bits); }
  return true; }
static inline void write_box(FILE*f,double bl,double bh,int32_t bits,const Vec&t,const Vec&h){ int32_t n=(int32_t)t.size()-1; fwrite(&bl,8,1,f); fwrite(&bh,8,1,f); fwrite(&n,4,1,f); fwrite(&bits,4,1,f);
  int64_t T=0,H=0; for(int i=0;i<=n;i++){ int64_t a=std::llround(std::ldexp(t[i],44)),b=std::llround(std::ldexp(h[i],bits)); putv(f,a-T); int64_t e=b-H; putv(f,((uint64_t)e<<1)^(uint64_t)(e>>63)); T=a; H=b; } }
