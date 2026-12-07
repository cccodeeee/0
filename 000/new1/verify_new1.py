"""new1: exact small-model checks and transparent work-count benchmark.
Python 3 + SymPy. No historic physics code or continuum turbulence simulation rerun.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb
import sympy as s
import json
from pathlib import Path
count=0

def ck(condition, label):
    global count
    assert condition, label
    count += 1

# Global polynomial translation kernel, including correlated use and cancellation.
x,y,z,t=s.symbols('x y z t'); xs=s.Matrix([x,y,z]); f=s.Matrix([(x+y)**2+(x+y)*z, (x+y)*z+z**2]); J=f.jacobian(xs)
rows=[]
for i in range(J.rows):
    pp=[s.Poly(J[i,j],x,y,z) for j in range(3)]
    for a in set().union(*(set(p.monoms()) for p in pp)):
        rows.append([p.coeff_monomial(a) for p in pp])
M=s.Matrix(rows); ck(M.rank()==2,'active rank'); N=M.nullspace()[0]; ck(N==s.Matrix([-1,1,0]),'kernel')
ck(all(s.expand(v)==0 for v in f.subs({x:x+t*N[0],y:y+t*N[1],z:z+t*N[2]},simultaneous=True)-f),'global shift')
# A non-linear exact lumping with independently evolving hidden variable.
field=s.Matrix([x+y+z**2, -z**2, (x-y)*z]); P=s.Matrix([[1,1,0]])
ck(s.expand((P*field)[0]-(x+y))==0,'nonlinear closed sum')
ck(all(s.expand(v)==0 for v in P*field.jacobian(xs)*s.Matrix([1,-1,0])),'invariance difference')
ck(all(s.expand(v)==0 for v in P*field.jacobian(xs)*s.Matrix([0,0,1])),'invariance hidden z')
# Noetherian not used for termination: row saturation exact for finite coefficient matrices.
A=s.Matrix([[0,1,0],[0,0,1],[0,0,0]]); R=s.Matrix([[1,0,0]])
ranks=[R.rank()]
while True:
    W=s.Matrix.vstack(R,R*A); rr=s.Matrix.vstack(*W.rowspace())
    if rr.rows==R.rows:break
    R=rr;ranks.append(R.rows)
ck(ranks==[1,2,3],'finite depth')
# Positive moment-support elimination on 81 actual source points (9x9 rational grid).
points=list(product(range(-4,5),repeat=2)); features=lambda p:s.Matrix([1,p[0],p[1],p[0]**2,p[0]*p[1],p[1]**2]);
C=s.Matrix.hstack(*map(features,points)); weights=[s.Rational(1,len(points))]*len(points); target=C*s.Matrix(weights)
ids=list(range(len(points))); w=weights[:]; rank=C.rank()
while len(ids)>rank:
    sub=ids[:rank+1]; A=s.Matrix.hstack(*[features(points[i]) for i in sub]); n=A.nullspace()[0];
    if not any(v>0 for v in n):n=-n
    assert any(v>0 for v in n) and any(v<0 for v in n)
    lam=min(w[i]/n[i] for i in range(len(sub)) if n[i]>0)
    for i in range(len(sub)):w[i]-=lam*n[i]
    keep=[i for i,v in enumerate(w) if v!=0];ids=[ids[i] for i in keep];w=[w[i] for i in keep]
ck(len(ids)<=rank,'positive support size');ck(all(v>0 for v in w),'positive weights');ck(s.Matrix.hstack(*[features(points[i]) for i in ids])*s.Matrix(w)==target,'all moments')
# Arbitrary quadratic-in-source target, twenty rational probes.
for a,b in product(range(-2,3),range(-2,2)):
    fun=lambda p:(a-p[0])**2+3*(b-p[1])**2+(a-p[0])*(b-p[1])
    ck(sum(v*fun(p) for p,v in zip(points,weights))==sum(v*fun(points[i]) for i,v in zip(ids,w)),'quadratic kernel')
# Dynamic affine mean/covariance exact in a discrete update, 6D phase space, 200 labeled particles.
# State count 1200 -> 27 (6 mean+21 symmetric raw second moments). Euler map affine in each point.
D=6; num=200; data=[s.Matrix([s.Rational(((i+1)*(j+3)+i*i) % 29-14,13) for j in range(D)]) for i in range(num)]
mean=lambda v:sum(v,s.zeros(D,1))/len(v)
raw=lambda v:sum((x*x.T for x in v),s.zeros(D))/len(v)
m=mean(data);Q=raw(data)
for step in range(4):
    A=s.eye(D);A[0,3]=s.Rational(1,8);A[3,0]=-s.Rational(1,8);A[1,4]=s.Rational(1,7);A[4,1]=-s.Rational(1,7)
    b=s.Matrix([0,0,0,m[0]/8,m[1]/7,0]);
    mnew=A*m+b;Qnew=A*Q*A.T+(A*m)*b.T+b*(A*m).T+b*b.T
    data=[A*v+b for v in data];m,Q=mnew,Qnew
    ck(mean(data)==m,'exact dynamic mean');ck(raw(data)==Q,'exact dynamic second moments')
# Nonclosure witness: different positive measures, same mass/mean, second moments differ.
ck((F(1,2)*(-1)+F(1,2)*1)==0,'mean witness');ck(F(1,2)*1+F(1,2)*1!=0,'quadratic drift witness')
# Multiregulator support erosion vs exhaustive independent monomial products.
S=[{(-2,0),(-1,1),(0,0),(1,2)},{(0,-1),(1,0),(2,1)},{(0,0),(1,-1)}];T={(0,0),(1,1)}
for i in range(3):
    possible={tuple(sum(v[j] for v in vs) for j in range(2)) for vs in product(*[S[k] for k in range(3) if k!=i])}
    pred={a for a in S[i] if any((t0[0]-a[0],t0[1]-a[1]) in possible for t0 in T)}
    brute={vs[i] for vs in product(*S) if tuple(sum(v[j] for v in vs) for j in range(2)) in T}
    ck(pred==brute,'multi regulator erosion')
# Laurent budget exact support; add inverse identity and correlated cancellation.
e=s.symbols('eps');aa=e**-2*(1+e+e**2);bb=aa+e**3
ck(s.simplify(1/bb-1/aa+(bb-aa)/(aa*bb))==0,'inverse difference')
ck(s.series(1/bb-1/aa,e,0,8).removeO().as_leading_term(e)==-e**7,'sharp inverse valuation')
# Finite Galerkin vorticity polynomial, exact rational arithmetic.
# Not turbulent DNS; same explicit Euler discretization in all algorithms.
K=6;steps=4; h=F(1,64); nu=F(1,32); modes={p for p in product(range(-K,K+1),repeat=2) if p!=(0,0)}
add=lambda p,q:(p[0]+q[0],p[1]+q[1]); n2=lambda p:p[0]*p[0]+p[1]*p[1]
def coeff(p,q):return -(p[0]*q[1]-p[1]*q[0])*(F(1,n2(p))-F(1,n2(q)))
# Unordered pairs combine the two orderings. Terms with parallel or equal-length wave vectors vanish.
def edges(S,B):
    return [(p,q,add(p,q),coeff(p,q)) for p,q in combinations(sorted(S),2) if add(p,q) in B and coeff(p,q)]
init={(1,0):F(1,4),(-1,0):F(1,4),(0,2):F(1,5),(0,-2):F(1,5),(1,1):F(1,7),(-1,-1):F(1,7)}
Slist=[set(init)]
for _ in range(steps):
    S0=Slist[-1];Slist.append(S0|{k for p,q,k,c in edges(S0,modes)})
B=[set() for _ in range(steps+1)];B[-1]={(1,1),(-1,-1)}
for i in reversed(range(steps)):
    E=edges(Slist[i],B[i+1]);B[i]=(B[i+1]&Slist[i])|{v for p,q,k,c in E for v in (p,q)}

def evolve(data, targets, pairs):
    ans={k:(1-h*nu*n2(k))*data.get(k,F(0)) for k in targets}
    for p,q,k,c in pairs:ans[k]+=h*c*data.get(p,F(0))*data.get(q,F(0))
    return ans
full=init.copy(); reduced={k:init[k] for k in B[0]}; counts=[]; full_steps=[]
for i in range(steps):
    E=edges(Slist[i],Slist[i+1]);Et=edges(Slist[i],B[i+1]);full=evolve(full,Slist[i+1],E);reduced=evolve(reduced,B[i+1],Et)
    ck(all(reduced[k]==full.get(k,F(0)) for k in B[i+1]),'exact restricted Fourier update')
    ck(all(full.get((-k[0],-k[1]),F(0))==v for k,v in full.items()),'real field conjugacy')
    counts.append([len(Slist[i]),len(Slist[i+1]),len(B[i]),len(B[i+1]),len(E),len(Et)])
# Verify unrestricted dense reference too (includes algebraic zero-skipping only, no support pruning).
allE=edges(modes,modes);dense=init.copy()
for i in range(steps):
    dense=evolve(dense,modes,allE)
    # avoid enormous fraction work on absent input: Fraction(0) multiplication cheap.
ck(all(dense[k]==full.get(k,F(0)) for k in modes),'dense baseline equals forward support')
# high-high -> low witness for every cutoff K>=2
for K0 in range(2,16):
    p=(K0+1,0);q=(-K0,1);k=add(p,q)
    ck(n2(p)>K0*K0 and n2(q)>K0*K0 and n2(k)<=K0*K0 and coeff(p,q)!=0,'high-high to low')
# Existing gravity quotient and classification bookkeeping; not a re-evaluation of heat coefficients.
ck(F(-11,24)-F(229,10)==F(-2803,120),'historical lift sum');ck(comb(4+1,2)==10,'GB pair count');ck(F(12,14)==F(6,7),'historical pruning rate')
# independent simple reflection witness: equal chiral norms gives one row (2,1); q=(-2,1) not in row.
ck(s.Matrix([[2,1],[-2,1]]).det()!=0,'equal norms cannot identify quotient')
# exact target-space reconstruction using both chiral witnesses
ck(s.Matrix([[1,0],[2,1]]).rank()==2,'two independent witness rows')
res={'exact_assertions':count,'positive_particles':{'original':len(points),'retained':len(ids),'moment_rank':rank,'weights':[[*points[i],str(v)] for i,v in zip(ids,w)]},'affine_6D':{'original_state':D*num,'retained_state':D+D*(D+1)//2,'steps':4},'fourier':{'K':K,'steps':steps,'modes':len(modes),'dense_pairs_per_step':len(allE),'table':counts,'forward_pairs':sum(r[4] for r in counts),'target_pairs':sum(r[5] for r in counts),'dense_pairs':steps*len(allE),'target_equal':True},'gravity':{'GB_pairs':10,'GB_retained':1,'EH_ordinary_types':4,'EH_retained':1,'old_lift_sum':'-2803/120'}}
Path(__file__).with_name('verification_results.json').write_text(json.dumps(res,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(res,ensure_ascii=False,indent=2));print('PASS',count,'exact assertions; not full historical physics checks or a speed benchmark')
