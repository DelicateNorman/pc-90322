"""Independent numerical and small-block checks for PC-90322."""
from itertools import product
from pathlib import Path
from math import comb, log2, sqrt
import json
import sys
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import binom, norm

rng = np.random.default_rng(90322)
def close(x,y,tol=2e-10):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)

def h(q):
    return -q*log2(q)-(1-q)*log2(1-q) if 0<q<1 else 0.

def g(q):
    return (1+q)*log2(1+q) - q*log2(q or 1) - 2*q - log2(3)

G,H,J = log2(9/4),h(1/3),h(1/sqrt(5))
phi = (1+sqrt(5))/2
c = G-H
close(c,log2(3)-4/3)

def power(a):
    if a<=H:
        return G-a
    if a>=J:
        return log2(3/phi**2)
    q = brentq(lambda x:h(x)-a,1/3,1/sqrt(5))
    return -a-g(q)

def one_copy():
    p = (5+sqrt(5))/10
    cols = np.array([[sqrt(p),sqrt(p)],[sqrt(1-p),-sqrt(1-p)]])
    U = np.array([[1,-1],[1,1]])/sqrt(2)
    maps = [cols@np.diag([1,s])/sqrt(2) for s in [1,-1]]
    close(sum(k.T@k for k in maps),np.eye(2))
    init = np.zeros(8)
    init[[0,7]] = 1/sqrt(2)
    w = np.zeros(8)
    w[[1,2,4]] = 1/sqrt(3)
    ops,branches,vecs = [],[],[]
    for i,j in product(range(2),repeat=2):
        k = U@np.diag([1,(-1)**(i+j)])
        close(k.T@k,np.eye(2))
        matrices = [maps[i],maps[j],k]
        branches.append({"K_"+t:M.tolist() for t,M in zip("ABC",matrices)})
        op = np.kron(np.kron(*matrices[:2]),k)
        ops.append(op)
        vecs.append(op@init)
    close(sum(o.T@o for o in ops),np.eye(8))
    close(vecs,[vecs[0]]*4)
    rho = sum(np.outer(v,v) for v in vecs)
    close(np.trace(rho),1)
    close(w@rho@w,phi**2/3)
    err = abs(np.linalg.eigvalsh(rho-np.outer(w,w))).sum()
    close(err,2*sqrt(1-phi**2/3))
    path = Path("submission/candidate.json")
    if "--write" in sys.argv:
        path.write_text(json.dumps(dict(mode="finite_locc",n=1,m=1,branches=branches),indent=2)+"\n")
    cert = json.loads(path.read_text())
    assert (cert["n"],cert["m"],len(cert["branches"]))==(1,1,4)
    for a,b in zip(branches,cert["branches"]):
        for k in a:
            close(a[k],b[k])
    bad = ops[0].T@ops[0]
    assert np.linalg.norm(bad)>0.1
    flipped = np.kron(np.kron(*maps),U)@init
    assert abs(w@flipped)**2<1e-15
    print(f"n=m=1, 4 equal branches; F={w@rho@w:.12f}, trace error={err:.12f}")
    print("Missing branch breaks completeness; a missing parity swap reduces branch overlap to zero.")

def analytic():
    print(f"G={G:.12f}, H={H:.12f}, J={J:.12f}, c={c:.12f}, 1/H={1/H:.12f}")
    grid = list(np.linspace(0,1.5,51))+list(np.linspace(H,J,41))+[H-1e-5,J+1e-5]
    for a in grid:
        # Eliminate the tilt directly, maximize with no crossover built in.
        def f(q):
            p = (1+q)/2
            l = h(q)-log2(3)+2*q*log2(p)+(1-q)*log2(4*p*(1-p))
            return -(l+min(a,h(q)))
        opt = minimize_scalar(f,bounds=(0.00001,0.99999),method="bounded",options={"xatol":1e-14})
        close(power(a),opt.fun,2e-8)
    print(f"{len(grid)} direct type optimizations including both switches OK")
    for a in [0.5,H,0.94,0.98,1.0]:
        print(f"input/target={a:.9f} silent exponent={power(a):.9f}")

def contractions():
    count=0
    for m in range(1,6):
        d = 2**m
        W = np.zeros((d,d,d))
        for w in product([0,1,2],repeat=m):
            W[tuple(sum((p==j)<<i for i,p in enumerate(w)) for j in range(3))]=3**(-m/2)
        weights=np.array([i.bit_count() for i in range(d)])
        def x(u,v):
            return np.einsum("i,j,ijk->k",u.conj(),v.conj(),W)
        for _ in range(12):
            u,v = rng.standard_normal((2,d))+1j*rng.standard_normal((2,d))
            y = x(u/np.linalg.norm(u),v/np.linalg.norm(v))
            for z in [0.,0.73,1.,2/phi,2.]:
                assert sum(z**weights*abs(y)**2)<=(4/(3*(4-z)))**m+1e-11
                count+=1
            for k in range(m+1):
                assert sum(abs(y[weights==k])**2)<=2**(m*g(k/m))+1e-11
        for k in range(m+1):
            q=k/m
            p=(1+q)/2
            ys = []
            for signs in product([-1,1],repeat=m):
                t=np.array([1.])
                for sign in signs:
                    t=np.kron(t,np.array([sqrt(p),sqrt(1-p)*sign]))
                ys.append(x(t,t))
            Z = np.stack(ys,axis=1)
            B = comb(m,k)
            bk = B*2**(m*(g(q)-h(q)))
            Y=Z[weights==k]/sqrt(bk)
            close(np.sum(Y*Y,axis=0),1)
            close(Y@Y.T/d,np.eye(B)/B)
            for n in range(m+1):
                D=2**n
                pool=[rng.integers(d,size=D) for i in range(32)]
                def score(idx):
                    return np.linalg.norm(Y[:,idx].T@Y[:,idx])**2
                idx=min(pool,key=score)
                assert score(idx)<=D+D*(D-1)/B+1e-9
                L=Z[:,idx]/sqrt(D)
                u,s,v=np.linalg.svd(L,full_matrices=False)
                K=u@v
                close(K.T@K,np.eye(D))
                close(np.trace(L.T@K),s.sum())
                f=s.sum()**2
                assert f>=D*bk/(1+(D-1)/B)-1e-10
                assert f<=min(D*(4/9)**m,(phi**2/3)**m)+1e-10
    print(f"{count} complex product/tilt tests; 20 complete sign ensembles; 90 code and polar checks")

def window():
    # Explicit finite split: ensure discarded low types give o(1) in amplitude.
    for s in [-0.3,0,0.3]:
        rows=[]
        for m in (10**5,10**7,10**9):
            ell=int(c*m+s*sqrt(m))
            k=int(m/3-s*sqrt(m)-5*log2(m))
            q=k/m
            logamp=log2(m+1)+(ell+m*(g(q)+h(q)))/2
            assert logamp < -log2(m)
            rows.append((2**logamp+sqrt(binom.sf(k,m,1/3)))**2)
        limit=norm.cdf(3*s/sqrt(2))
        assert abs(rows[-1]-limit)<.005
        print(f"s={s:+.1f}: (9) at 10^5,10^7,10^9: {np.round(rows,6)}; Gaussian bound {limit:.6f}")

if __name__=="__main__":
    one_copy()
    analytic()
    contractions()
    window()
