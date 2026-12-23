"""A second, much cruder program with a different test function: piecewise CONSTANT in the angle phi, uniform cells, one value of beta.
Double precision, every bound widened by 1e-13 (not interval arithmetic). It is a cross-check of checker.cpp, not part of the proof.
usage: independent.py BETA SIGN N ITERATIONS    proves lambda<0 (SIGN=1) or lambda>0 (SIGN=-1) if the last number is negative."""
import numpy as np, sys, math
b=float(sys.argv[1]); sg=int(sys.argv[2]); N=int(sys.argv[3]); it=int(sys.argv[4]); PAD=1e-13; H=(math.pi/2)/N
g=np.arange(N+1)*H; c,s=np.cos(g),np.sin(g); c[-1]=0.                                # (x_n,x_(n-1))=(c,s)
p,q=c+b*s,c-b*s; W=sg*.25*(np.log(p*p+c*c)+np.log(q*q+c*c))
# |W''| <= 2 K^2 with K=(2+b^2)/b >= |A^(-1)||A| , crude; used only times H^2/8
K=(2+b*b)/b; U=np.maximum(W[:-1],W[1:])+2*K*K*H*H+PAD
def span(f,top=None):
    a=np.minimum(f[:-1],f[1:]); z=np.maximum(f[:-1],f[1:])
    if top is not None: z=np.where(top,math.pi/2,z)
    i=np.clip(np.floor((a-PAD)/H).astype(np.int64),0,N-1); j=np.clip(np.floor((z+PAD)/H).astype(np.int64),0,N-1); return i.astype(np.int32),(j-i).astype(np.int8),int((j-i).max())
A=span(np.arctan2(c,p)); f2=np.arctan2(c,np.abs(q)); B=span(f2,(q[:-1]>-PAD)&(q[1:]<PAD)); del c,s,p,q,g,W,f2
def top(v,S):
    i,m,M=S; r=v[i]
    for k in range(1,M+1): w=np.flatnonzero(m>=k); r[w]=np.maximum(r[w],v[i[w]+k])
    return r
h=np.zeros(N); best=9.
for k in range(it):
    f=U+.5*(top(h,A)+top(h,B)); best=min(best,float((f-h).max())+PAD); h=f-f.max()
    if best<0 and k>20: break
print(f"beta={b} sign={sg} cells={N}: sup of the corrected drift <= {best:.3e} -> {'lambda<0' if sg>0 else 'lambda>0'} {'confirmed' if best<0 else 'NOT shown'} ({k+1} iterations)")
