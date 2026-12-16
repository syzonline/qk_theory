"""Analytic short-time coefficients, null initial condition and finite-time sign tests."""
from fractions import Fraction as R
from trajectory import *
from scipy.optimize import brentq
a=M[:,:4].sum(1); b=M[:,4:].sum(1)
n=np.array([1,1,0,0])
dual=np.all(M[:,:4]==n,axis=1)|np.all(M[:,:4]==1-n,axis=1)
c=((a%2)-4*dual)*((b==1)&(M[:,4]==1))
q=R(int(M[:,0].sum()),4*225)
df51=-R(int((c*M[:,0]*(a+b)).sum()),16*225)
df15=-R(int((c*M[:,4]*(a+b)).sum()),16*225)
coupling=-R(int((M[:,0]*M[:,4]).sum()),16*225)
assert q==R(2,15) and df51==R(-1,1800) and df15==0 and coupling==R(-4,225)
assert df51/(2*q)==R(-1,480) and coupling*df51/(6*q*q)==R(1,10800)
print("Exact early coefficients per gamma: reverse",df51/(2*q),"forward",coupling*df51/(6*q*q))
F=scaled_F(*dataset(.2),np.zeros((8,8)))
U=np.zeros((16,8)); V=U.copy()
assert not (U@F).any() and not (V@F.T).any()
assert np.allclose(F,float(q)*I)
assert ((M[:,[1,5]].sum(axis=1)==2)&(M.sum(axis=1)==2)).sum()==1
print("Zero initialization is stationary. Mask {2,6} has probability 1/225.")
for mode in ['factor','direct']:
    def reverse(a):return simulate(mode,.2,limit=a,tol=2e-13)[-1]['reverse']
    lo,hi=(3.,3.25) if mode=='factor' else (4.,4.25)
    assert reverse(lo)<0<reverse(hi)
    print(mode,"one sign change at alpha",brentq(reverse,lo,hi,xtol=1e-10))
    s=simulate(mode,.2,limit=.001,tol=1e-13)[-1]
    ratio1=s['reverse']/(-.2*.001**2/480)
    ratio2=s['forward']/(.2*.001**3/10800)
    print("ratios to early prediction at 0.001",ratio1,ratio2)
    assert abs(ratio1-1)<.002 and abs(ratio2-1)<.02
