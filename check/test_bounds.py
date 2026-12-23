"""Test, not proof: recomputes the drift D in 40-digit arithmetic, directly from x_(n+1)=x_n±beta x_(n-1), at random points of random cells
and compares with the bound U of verify.hpp; also checks that both images lie in the cells the checker uses.   ./dump FILE SIGN COUNT | python3 test_bounds.py"""
import sys
from mpmath import mp, mpf, log
mp.dps=40; n=bad=0; gap=1e9; F=lambda s: mpf(float.fromhex(s))
for line in sys.stdin:
    w=line.split(); sg=int(w[0]); b,t,U=map(F,w[1:4]); l1,h1,l2,h2,i1,i2,j=map(int,w[4:11]); d=[F(z) for z in w[11:]]
    def H(s,k):
        a,e,p,q=d[4*k:4*k+4]; assert a-mpf(10)**-14<=s<=e+mpf(10)**-14; return p+(q-p)*(s-a)/(e-a)
    x,y=1-t,t; D=-H(t,2)-log(abs(x)+abs(y))
    for k,s in enumerate((1,-1)):
        X,Y=x+s*b*y,x; r=abs(X)+abs(Y); D+=(log(r)+H(abs(Y)/r,k))/2
    n+=1; g=U-sg*D; gap=min(gap,g)
    if g<0 or not(l1<=i1<=h1 and l2<=i2<=h2): bad+=1; print("VIOLATION",line[:120],float(g))
print("points",n,"violations",bad,"smallest gap %.2e"%float(gap)); sys.exit(bad>0)
