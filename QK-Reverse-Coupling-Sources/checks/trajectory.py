"""Reproducible numerical checks for the single-direction model. No model weights."""
import os
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
import csv
import numpy as np
from itertools import product
from scipy.integrate import solve_ivp

I=np.eye(8)
T=np.diag([1]*4+[-1]*4)
M=np.array(list(product((0,1),repeat=8)))
M=M[(M[:,:4].sum(1)>0)&(M[:,4:].sum(1)>0)]
S=np.array(list(product((-1,1),repeat=8)))
idx=np.array([4,5,6,7,0,1,2,3])
def dataset(gamma,swap=False,extended=False,dense=False):
    # Average over signs at fixed (mask, s1*s5). This is exact on the invariant
    # subspace. For testing the identity or off-subspace initializations use dense.
    if dense:
        s=np.repeat(S,225,axis=0)
        m=np.tile(M,(256,1))
        X=s[:,:,None]*(s*m)[:,None,:]/2
        signs=s[:,0]*s[:,4]
    else:
        m=np.tile(M,(2,1))
        signs=np.repeat([-1,1],225)
        X=I[None,:,:]*m[:,None,:]/2
        X[:,0,4]=signs*m[:,4]/2
        X[:,4,0]=signs*m[:,0]/2
    a=m[:,:4].sum(1)
    b=m[:,4:].sum(1)
    e5=(b==1)&(m[:,4]==1)
    if extended:
        e56=(b==2)&(m[:,4]==1)&(m[:,5]==1)
        f=np.array([0,1,-2/3,0,0])
        c=e5*f[a]+e56*f[4-a]
    else:
        n=np.array([1,1,0,0])
        chosen=np.all(m[:,:4]==n,axis=1)|np.all(m[:,:4]==1-n,axis=1)
        c=e5*((a%2)-4*chosen)
    p=(1+gamma*signs*c)/len(m)
    assert np.min(p)>=0 and abs(p.sum()-1)<1e-12
    if swap:X=X[:,idx,:][:,:,idx]
    return X.reshape(-1,64),p

def scaled_F(X,p,G):
    M=X@G.ravel()
    return ((np.exp(np.trace(G)/8-np.logaddexp(0.,M))*p)@X).reshape(8,8)

def simulate(mode,gamma,swap=False,extended=False,limit=1280,dense=False,perturb=False,tol=2e-12):
    X,p=dataset(gamma,swap,extended,dense)
    Fmode=mode=='factor'
    U,V=np.eye(16)[:,:8].copy(),np.eye(16)[:,8:].copy()
    if perturb:
        assert dense
        U+=np.random.default_rng(31).normal(0,.01,(16,8))
    G0=U.T@V
    y0=np.stack([U,V]) if Fmode else G0
    def unpack(y):
        if Fmode:
            U,V=y.reshape(2,16,8)
            return U.T@V,U,V
        return y.reshape(8,8),None,None
    def ode(alpha,y):
        G,U,V=unpack(y)
        F=scaled_F(X,p,G)
        if Fmode:
            dU=V@F.T
            dV=U@F
            dG=dU.T@V+U.T@dV
            dy=np.stack([dU,dV])
        else:
            dy=dG=F
        rate=np.trace(dG)/8
        if rate<=0: raise ValueError('nonmonotone stage')
        return dy.ravel()/rate
    grid=np.unique(np.r_[np.arange(0,41,.25),np.arange(41,161),np.arange(162,1281,2),limit])
    grid=grid[(grid>=np.trace(G0)/8)&(grid<=limit)]
    res=solve_ivp(ode,(np.trace(G0)/8,limit),y0.ravel(),t_eval=grid,method='DOP853',
                  rtol=tol,atol=tol/40,max_step=1.0)
    assert res.success
    lam=2*np.arctanh(gamma)
    i,j=(4,0) if swap else (0,4)
    rows=[]
    for alpha,y in zip(res.t,res.y.T):
        G,U,V=unpack(y)
        assert abs(np.trace(G)/8-alpha)<1e-7
        if Fmode:
            assert np.linalg.norm(U@U.T-V@V.T-(y0[0]@y0[0].T-y0[1]@y0[1].T))<1e-7
        diag=np.diag(G)
        min_single=.5*np.min(2*diag-np.abs(G).sum(0))
        rows.append(dict(gamma=gamma,design='extended' if extended else 'original',mode=mode,
                         direction='51' if swap else '15',alpha=alpha,lambda_target=lam,
                         forward=G[i,j],reverse=G[j,i],scaled_fwd=alpha*(G[i,j]-lam),
                         scaled_rev=alpha*G[j,i],predicted=4*lam/5 if Fmode else 0,
                         min_single=min_single,group_difference=np.sum(T*G)/8))
    return rows

def save(path,rows):
    with open(path,'w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':
    rows=[]
    rng=np.random.default_rng(50)
    for g,rev,ext in [(.2,False,False),(-.2,False,False),(.2,True,False),
                      (0.,False,False),(.25,False,False),(.8,False,True)]:
        G=np.diag(rng.normal(size=8))
        G[0,4],G[4,0]=rng.normal(size=2)
        assert np.max(abs(scaled_F(*dataset(g,rev,ext,True),G)-scaled_F(*dataset(g,rev,ext),G)))<2e-13
        for mode in ['factor','direct']:
            temp=simulate(mode,g,rev,ext)
            a=temp[-1]
            print(mode,g,rev,ext,'alpha',a['alpha'],'reverse scaled',a['scaled_rev'],'prediction',a['predicted'],flush=True)
            assert abs(a['scaled_rev']-a['predicted'])<.015
            assert abs(a['scaled_fwd']-a['predicted'])<.015
            rows+=temp
    save('trajectories.csv',rows)
    for mode in ['factor','direct']:
        dense=simulate(mode,.2,limit=40,dense=True)
        usual=[r for r in rows if r['mode']==mode and r['direction']=='15' and r['gamma']==.2 and r['alpha']<=40]
        assert len(dense)==len(usual)
        err=max(abs(p[k]-q[k]) for p,q in zip(dense,usual) for k in ['forward','reverse'])
        print('dense 57600 vs grouped 450',mode,err,flush=True)
        assert err<2e-9
    sample=[r for r in rows if r['alpha'] in (2,4,8,10,20,40,80,160,320,640,1280)]
    save('sample.csv',sample)
