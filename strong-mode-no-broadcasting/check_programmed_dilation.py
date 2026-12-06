"""Exact regressions for the P262 cross-sector programming identity.
These are checks of finite examples, not the universal theorem proof.
Uses SymPy exact rational/complex arithmetic.
"""
import sympy as s
from itertools import product
R=s.Rational; I=s.I
simp=lambda A:A.applyfunc(s.simplify)
K=s.kronecker_product
# C = label (2) x qutrit (3). Output E = S_out x dephasing env x ref.
# Isometry: swap Q with S, then controlled energy-diagonal sign on S,
# partially dephase the zero-energy label using two nonorthogonal records.
# Valid also for pure and rank-2 input with rotating support.
psi=s.Matrix([R(3,5),0,R(4,5)]); e1=s.Matrix([0,1,0])
Erec=[s.Matrix([1,0]),s.Matrix([R(3,5),R(4,5)])]
zs=[1,-1,I,R(3,5)+I*R(4,5),R(5,13)-I*R(12,13)]

def mkW(z,rank):
    dE=3*2*rank; W=s.zeros(6*dE,6)
    us=s.diag(1,z,z*z)
    progs=[psi] if rank==1 else [R(3,5)*psi,R(4,5)*e1]
    for j,q,a,e,r in product(range(2),range(3),range(3),range(2),range(rank)):
        cp=j*3+a; ep=(q*2+e)*rank+r
        W[cp*dE+ep,j*3+q]=(-1 if j==1 and q==2 else 1)*Erec[j][e]*(us*progs[r])[a]
    return W,progs,dE

def partialC(W,X,dE):
    Y=simp(W*X*W.H)
    return simp(s.Matrix(6,6,lambda i,j:sum(Y[i*dE+k,j*dE+k] for k in range(dE))))

def adj(W,X,dE): return simp(W.H*K(X,s.eye(dE))*W)

checks=0
for rank in [1,2]:
    B=s.Matrix.hstack(psi,*([e1] if rank==2 else [])); Bs=[K(s.eye(2)[:,j],B) for j in range(2)]
    BR=s.Matrix.hstack(*Bs); W0,progs,dE=mkW(1,rank)
    assert W0.H*W0==s.eye(6)
    rho=sum((p*p.H for p in progs),s.zeros(3));
    chi=K(s.diag(R(2,5),R(3,5)),rho)
    assert partialC(W0,chi,dE)==chi
    # Recurrent support equals label x support(rho): all output support is there,
    # and chi is faithful on that subspace.
    assert simp((s.eye(6)-BR*BR.H)*partialC(W0,s.eye(6),dE))==s.zeros(6)
    assert (BR.H*chi*BR).det()>0
    W0r=K(BR.H,s.eye(dE))*W0*BR
    n=2*rank
    def unit(n,i,j): X=s.zeros(n); X[i,j]=1; return X
    F=s.Matrix.hstack(*[simp(W0r.H*K(unit(n,i,j),s.eye(dE))*W0r-unit(n,i,j)).reshape(n*n,1) for i,j in product(range(n),repeat=2)])
    assert n*n-F.rank()==2
    assert simp(W0r.H*K(s.diag(*([1]*rank+[0]*rank)),s.eye(dE))*W0r)==s.diag(*([1]*rank+[0]*rank))
    # Exact off-diagonal fixed-map determinant is nonzero; this is the
    # finite-example version of the abstract spectral exclusion.
    Wj=[K(b.H,s.eye(dE))*W0*b for b in Bs]
    L=s.Matrix.hstack(*[simp(Wj[0].H*K(unit(rank,i,j),s.eye(dE))*Wj[1]).reshape(rank*rank,1) for i,j in product(range(rank),repeat=2)])
    det=s.factor((s.eye(rank*rank)-L).det()); assert det!=0
    print('rank',rank,'recurrent dimension',n,'fixed observable dimension 2; det(I-L_01)=',det,flush=True)
    for z in zs:
        U=s.diag(1,z,z*z); UC=K(s.eye(2),U); W,_,_=mkW(z,rank)
        ct=s.simplify(sum((p.H*U*p)[0] for p in progs))
        assert simp(W0.H*W-ct*s.eye(6))==s.zeros(6)
        Wtilde=K(UC.H,s.eye(dE))*W*UC
        for j,k in product(range(2),repeat=2):
            X=simp(Bs[j].H*UC*Bs[k]); Wk=K(Bs[k].H,s.eye(dE))*Wtilde*Bs[k]
            assert simp(Wj[j].H*K(X,s.eye(dE))*Wk-ct*X)==s.zeros(rank)
            if j!=k: assert X==s.zeros(rank)
            checks+=1
        # verify covariance for a basis of the reduced C channel, independently of proof
        for i,j in [(0,0),(0,1),(0,3),(2,5),(5,5)]:
            X=unit(6,i,j)
            assert partialC(W,X,dE)==simp(UC*partialC(W0,UC.H*X*UC,dE)*UC.H)
        # At z=-1 the input is invariant despite a rotating support elsewhere.
        if z==-1: assert simp(U*rho*U.H)==rho
    assert simp(U*rho*U.H)!=rho # last phase rotates support (rank=1 or rank=2)
    assert simp(U*B*B.H*U.H)!=B*B.H
print('PASS',checks,'exact cross-sector programming identities (incl. nonzero diagonal X); 50 covariance matrix-unit checks; pure and rank-2 rotating supports')
