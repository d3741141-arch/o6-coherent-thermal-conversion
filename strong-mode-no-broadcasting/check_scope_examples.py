"""Exact illustrative checks for the review manuscript.
Neither these examples nor the P262 regressions prove the universal theorem.
"""
import sympy as s
from itertools import product
from math import gcd
R=s.Rational; K=s.kronecker_product; I=s.I
# Positive-free-energy-slack example: integer resonances differ, rational spans agree.
rho=s.Matrix([[R(1,3),0,R(1,6)],[0,R(1,3),0],[R(1,6),0,R(1,3)]])
sigma=s.Matrix([[R(1,3),R(1,12),0],[R(1,12),R(1,3),0],[0,0,R(1,3)]])
H=s.diag(0,1,2)
assert rho.trace()==sigma.trace()==1
assert sorted(rho.eigenvals())==[R(1,6),R(1,3),R(1,2)]
assert sorted(sigma.eigenvals())==[R(1,4),R(1,3),R(5,12)]
# Strict majorization implies strict entropy ordering, without floating-point logs.
r=list(reversed(sorted(rho.eigenvals()))); t=list(reversed(sorted(sigma.eigenvals())))
assert all(sum(r[:i])>sum(t[:i]) for i in [1,2])
assert (H*rho).trace()==(H*sigma).trace()
def generator(a):
    g=0
    for i,j in product(range(3),repeat=2):
        if a[i,j]!=0:g=gcd(g,i-j)
    return g
assert generator(rho)==2 and generator(sigma)==1
P=s.diag(1,-1,1)
assert P*rho*P==rho and P*sigma*P!=sigma
w=s.zeros(3); w[0,1]=w[1,0]=1
assert sorted(w.eigenvals())==[-1,0,1]
assert (w*sigma).trace()==R(1,6)
# eta=I/3 is invariant; this witness is tight for the unconstrained invariant set.
assert sorted((s.eye(3)/3-sigma).eigenvals())==[-R(1,12),0,R(1,12)]
print('PASS: faithful qutrit example; strict majorization, equal energies, generators 2 and 1, trace-distance witness 1/12.')
# Discrete symmetry control: Z2 alone does not imply the continuous-flow theorem.
# Channel discards S, measures C in Z basis, prepares the same classical label in S and C.
# It is covariant under joint X flips, fixes catalyst |0>, and outputs |0> from invariant I/2.
# Kraus K_{i,j}=|jj><ij|, input order S,C.
e=[s.eye(2)[:,j] for j in range(2)]
ks=[K(e[j],e[j])*K(e[i],e[j]).H for i,j in product(range(2),repeat=2)]
assert sum((a.H*a for a in ks),s.zeros(4))==s.eye(4)
def phi(a): return sum((b*a*b.H for b in ks),s.zeros(4))
X=s.Matrix([[0,1],[1,0]]); flip=K(X,X)
for i,j in product(range(4),repeat=2):
    a=s.zeros(4); a[i,j]=1
    assert phi(flip*a*flip.H)==flip*phi(a)*flip.H
chi=e[0]*e[0].H
assert phi(K(s.eye(2)/2,chi))==K(chi,chi)
assert X*chi*X!=chi
# Joint continuous rotation at angle with rational cos,sin: not covariant.
U=R(3,5)*s.eye(2)-I*R(4,5)*X; g=K(U,U)
a=K(s.eye(2)/2,chi)
assert (phi(g*a*g.H)-g*phi(a)*g.H).applyfunc(s.simplify)!=s.zeros(4)
print('PASS: Z2-only counterexample and failure of continuous covariance, all 16 matrix units checked.')
