import sys
from mpmath import mp,mpf,log
mp.dps=40; F=lambda s:mpf(float.fromhex(s)); n=bad=0; g0=9; g1=0
for l in sys.stdin:
    w=l.split(); S=int(w[0]); b,t=F(w[1]),F(w[2]); U=mpf(int(w[3]))/2**56; a1,b1,a2,b2,i1,i2=map(int,w[4:10]); d=[F(z) for z in w[10:]]
    H=lambda u,k:d[4*k+2]+(d[4*k+3]-d[4*k+2])*(u-d[4*k])/(d[4*k+1]-d[4*k])
    tot=0
    for k,s in enumerate((1,-1)):
        X=abs(1-t+s*b*t); r=X+1-t; tot+=(log(r)+H((1-t)/r,k))/2
    D=tot-H(t,2); g=U-S*D; n+=1; g0=min(g0,g); g1=max(g1,g)
    if g<0 or not(a1<=i1<=b1 and a2<=i2<=b2): bad+=1
print("points",n,"violations",bad,"gap min %.2e max %.2e"%(g0,g1))
