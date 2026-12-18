"""Exhaustive checks for designs A and B, and numerical integration in rescaled time.
Python 3.10+, NumPy, SciPy. Run in this directory to regenerate primary.csv and dynamics.csv.
Indices in the emitted tables start at 1. A and B each have one hard mask per query.
"""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import csv
import numpy as np
from scipy.integrate import solve_ivp
from cycle_check import exact_rank
S=1-2*((np.arange(256)[:,None]>>np.arange(8))%2)
I=np.eye(8,dtype=int)
def pair_A():
    data={}
    for y in range(16):
        bias=dict(zip((3,5,6,7),[(y>>b)&1 for b in range(4)]))
        for x in range(16):
            s=tuple((-1)**(((x&j).bit_count()+bias.get(j,0))%2) for j in range(1,9))
            data[s]=(y%4,4+y//4)
    assert len(data)==256
    return np.array([data[tuple(s)] for s in S])
def pair_B():
    b=(S!=S[:,0,None]).astype(int)
    return np.c_[2*b[:,1]+b[:,4],4+2*b[:,5]+b[:,6]]
A=pair_A();B=pair_B()
def X2(pairs):
    i,j=pairs.T
    assert (np.bincount(4*i+j-4)==16).all()
    return S[:,:,None]*(S*(I[i]+I[j]))[:,None,:]
XA=X2(A); XB=X2(B)
# One of six classes, in order L5,L8,LP,R5,R8,RP.
ii,jj=B.T
classes=(ii>=2)*3+np.where(jj==4,0,np.where(jj==7,1,2))
counts=np.bincount(classes)
def vec(index):
    return I[:,index-1]
e1,e2,e3,e4,e5,e6,e7,e8=I
up=(e1+e2)/np.sqrt(2);um=(e1-e2)/np.sqrt(2)
vp=(e6+e7)/np.sqrt(2);vm=(e6-e7)/np.sqrt(2)
basisL=np.stack((up,um,vp),1);basisR=np.stack((up,vp),1)
def matrix(y):
    R,D,E,Y,Z=y[:5];K=np.array(y[5:]).reshape(3,2)
    return (R*(np.outer(e3,e3)+np.outer(e4,e4))+D*np.outer(e8,e8)+
         E*np.outer(vm,vm)+np.outer(e5,np.sqrt(2)*Y*um+Z*e5)+basisL@K@basisR.T)
def fields(l):
    p,q,r,s,t,u=l;P=p+q+r
    return np.array([(s+t+u)/2,q+t,r+u,P/2,p+s,P,r,0,u,p-q,0])
def margins(y):
    R,D,E,Y,Z,a,b,o,c,delta,f=y
    return np.array([a+Y+delta+Z,a+Y-delta+D,a+Y+b+E,R+Z,R+D,R+c+E])/2
def tests(G):
    return S*(S@G)/2
def direct_bad():
    x=S[:,0]*S[:,1];y=S[:,0]*S[:,4];z=S[:,0]*S[:,5];w=S[:,0]*S[:,6]
    d=np.zeros_like(S,dtype=bool)
    d[:,0]=d[:,1]=(x<0)&(y<0)
    d[:,5]=d[:,6]=(z<0)&(w<0)
    j=d.copy();j[:,0]=y<0;j[:,1]=x*y>0
    return d,j
def check():
    Z8=4*XA-I
    assert np.all(Z8.sum(0)==0)
    assert (exact_rank(Z8),exact_rank(Z8+Z8.transpose(0,2,1)))==(62,34)
    for i in range(16):
        cell=S[4*A[:,0]+A[:,1]-4==i];assert np.array_equal(cell.T@cell,16*I)
    assert np.array_equal(counts,[32,32,64,32,32,64])
    for k in range(6):
        v=np.eye(6)[k]
        assert np.allclose(XB[classes==k].mean(0),matrix(fields(v)),atol=1e-13)
    for y in np.eye(11):
        assert np.allclose((XB*matrix(y)).sum((1,2))/2,margins(y)[classes],atol=1e-13)
    weight=1+4*((ii>=2)&((jj==4)|(jj==7)))
    D192=(XB*weight[:,None,None]).sum(0)
    assert (D192%64==0).all()
    D3=D192//64
    N3=np.zeros_like(I)
    N3[2,2]=N3[3,3]=2;N3[7,7]=4;N3[4,[0,1,4]]=[2,-2,4]
    N3+=2*np.outer(e6-e7,e6-e7)
    assert np.all((XB*D3).sum((1,2))==6) and np.all((XB*N3).sum((1,2))==6)
    assert np.array_equal((XB[weight==5]).sum(0),32*np.diag([0,0,1,1,1,0,0,1]))
    k=np.sqrt(2/3);p=(k-1/3)/2
    cert=matrix(fields([p,p,1/3,k-p,1-p,2/3]))
    assert np.allclose(np.linalg.svd(cert,compute_uv=False)**2,[1]*5+[8/9,1/3,0],atol=1e-12)
    assert abs((cert*N3).sum()/3-(4+2*k))<1e-12
    left=np.stack([e3,e4,e5,e8,e6-e7],axis=1)
    right=np.stack([e3,e4,e1-e2+2*e5,e8,e6-e7],axis=1)
    assert exact_rank(left.T@XB@right)==24
    L=left/np.linalg.norm(left,axis=0);R=right/np.linalg.norm(right,axis=0)
    assert np.allclose(cert@R,L,atol=1e-13)
    T=L.T@XB@R;assert np.linalg.matrix_rank((T+T.transpose(0,2,1)).reshape(256,-1))==15
    badD,badJ=direct_bad()
    assert np.array_equal(badD,tests(D3)<0)
    assert np.array_equal((tests(N3)<0).sum(0),[128,128,0,0,0,0,0,0])
    assert np.array_equal((tests(N3)==0).sum(0),[0,0,0,0,0,128,128,0])
    assert badD.sum()==256 and badJ.sum()==384 and not np.any(badD&~badJ)
    # Section 22, symmetric / skew parts of the same-fit kernel.
    T=np.diag([1]*4+[-1]*4)
    U=e1-e2; V=e6+e7; A0=np.outer(e1+e2,e6-e7)
    assert exact_rank(XB+XB.transpose(0,2,1))==33
    assert exact_rank(XB-XB.transpose(0,2,1))==27
    for K0 in [T,np.outer(U,U),np.outer(V,V),A0-A0.T]:
        assert np.all((XB*K0).sum((1,2))==0)
    added=badJ&~badD
    assert np.all(tests(D3)[added]==.5)
    assert np.all(tests(2*D3-3*T)[added]<0)
    tstar=2*np.sqrt(2)-3
    restricted=D3/3+tstar*(T-np.outer(um,um)+np.outer(vp,vp))
    assert np.allclose((XB*restricted).sum((1,2)),2,rtol=0,atol=1e-13)
    assert np.array_equal(tests(restricted)<0,badD)
    target=11/3+np.sqrt(4+(1+np.sqrt(2))**2/9)
    assert abs(np.linalg.norm(restricted,ord='nuc')-target)<1.e-12
    assert 4+2*k < target < np.linalg.norm(D3/3,ord='nuc')
    # Each part of the unrestricted optimal displacement changes some rows.
    diff=N3-D3
    assert np.any(((diff+diff.T)*XB).sum((1,2))!=0)
    assert np.any(((diff-diff.T)*XB).sum((1,2))!=0)
    print('Symmetric/skew ranks 33 / 27. Restricted nuclear norm:',target)
    flip=np.arange(256)[:,None]^np.array([240]*4+[15]*4)[None,:]
    for d in [badD,badJ]:
        assert not np.any(d&d[flip,np.arange(8)])
    with open('primary.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow([f's{i}' for i in range(1,9)]+['A_i','A_j','B_i','B_j','class','wrong_D','neg_N','ties_N','wrong_J_late'])
        for t,s in enumerate(S):
            w.writerow([*s,*(A[t]+1),*(B[t]+1),['L5','L8','LP','R5','R8','RP'][classes[t]],*[' '.join(map(str,np.where(v[t])[0]+1)) for v in [badD,tests(N3)<0,tests(N3)==0,badJ]]])
    print('A rank 62 / 34, B verified, D errors 256, H_N strict errors 256 and ties 256, J late errors 384.')
def integrate():
    # tau = integral of total unnormalised logistic derivative weight in physical time.
    # PU,PV = sqrt(I+GG^T),sqrt(I+G^TG) block by block. q0=1.
    def unit(x,g):
        u=np.asarray(x); f=np.asarray(g)
        ew,Q=np.linalg.eigh(u@u.T); left=(Q*np.sqrt(1+np.maximum(ew,0)))@Q.T
        ew,Q=np.linalg.eigh(u.T@u); right=(Q*np.sqrt(1+np.maximum(ew,0)))@Q.T
        return (left@f+f@right).ravel()
    def rhs(t,y):
        m=margins(y);w=counts*np.exp(m.min()-np.logaddexp(0,m))
        f=fields(w/(2*w.sum()))
        yz=unit([[np.sqrt(2)*y[3],y[4]]],[[np.sqrt(2)*f[3],f[4]]])
        yz[0]/=np.sqrt(2)
        return np.r_[2*np.hypot(y[:3],1)*f[:3],yz,unit(y[5:].reshape(3,2),f[5:].reshape(3,2))]
    ts=[.01,.1,.5,1,2,3,5,10,15,20,25,30]
    sol=solve_ivp(rhs,(0,ts[-1]),np.zeros(11),method='Radau',t_eval=ts,rtol=2e-9,atol=2e-10)
    assert sol.success
    with open('dynamics.csv','w',newline='') as f:
        out=csv.writer(f);out.writerow('tau R D8 E Y Z a b o c delta f min_margin max_margin errors new_errors ratio_f_c'.split())
        D,J=direct_bad()
        for t,y in zip(ts,sol.y.T):
            m=margins(y);G=matrix(y);wrong=tests(G)<0
            assert np.allclose(m[classes],(XB*G).sum((1,2))/2)
            out.writerow([t,*y,min(m),max(m),wrong.sum(),(wrong&~D).sum(),abs(y[-1])/y[8]])
        print('Numerical illustration at tau',t,'errors',wrong.sum(),'max normalized tie offset',abs(y[-1])/y[8])
        assert np.array_equal(wrong,J)
if __name__=='__main__':check();integrate()
