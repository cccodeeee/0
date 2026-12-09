import sympy as S
from collections import Counter
import json
x=S.symbols('x'); I=S.I; K=S.QQ_I
P=lambda f:S.Poly(f,x,domain=K)
roots={'linear':(1,2),'alpha':(-4+7*I,1),'alphabar':(-4-7*I,1),'beta':(8+I,1),'betabar':(8-I,1)}
factors={k:P((x-a)**e) for k,(a,e) in roots.items()}
M=P(1)
for f in factors.values():M*=f
C=Counter()
def ck(a,key):
 assert a,key
 C[key]+=1

def proj(selected):
 U=P(1); N=P(1)
 for k,f in factors.items():
  if k in selected: U*=f
  else:N*=f
 return (N*S.invert(N,U)).rem(M)

def eq(a,b):return (a-b).is_zero

def vgauss(a,b,p,q):
 if a==b==0:return float('inf')
 norm=p*p+q*q; v=0
 while True:
  u=a*p+b*q; w=b*p-a*q
  if u%norm or w%norm:return v
  a,b=u//norm,w//norm;v+=1

def vcoef(c,pi):
 a,b=S.expand_complex(c).as_real_imag();den=int(S.ilcm(a.q,b.q));return vgauss(int(a*den),int(b*den),*pi)-vgauss(den,0,*pi)
D=proj({'linear','alphabar','betabar'}); G=proj({'linear','alphabar','beta'});one=P(1)
for name,T,selected,pi in [('delta',D,{'linear','alphabar','betabar'},(1,2)),('gamma',G,{'linear','alphabar','beta'},(2,3))]:
 ck(eq((T*T).rem(M),T),'idempotent')
 for k,f in factors.items():ck(eq(T.rem(f),P(int(k in selected))),'factor_residue')
 for c in T.all_coeffs():ck(vcoef(c,pi)>=0,'local_integrality')
blocks=[(D*G).rem(M),(D*(one-G)).rem(M),((one-D)*G).rem(M),((one-D)*(one-G)).rem(M)]
ck(eq(sum(blocks,P(0)),one),'partition')
for j,U in enumerate(blocks):
 for k,V in enumerate(blocks):ck(eq((U*V).rem(M),U if j==k else P(0)),'orthogonality')

def u(n):return n+2*roots['alpha'][0]**n+2*roots['alphabar'][0]**n+4*roots['beta'][0]**n+4*roots['betabar'][0]**n
# Precompute exact Gaussian integer sequence without symbolic power expansion.
from functools import lru_cache
@lru_cache(None)
def gpow(a,b,n):
 if n==0:return (1,0)
 c,d=gpow(a,b,n-1);return (a*c-b*d,a*d+b*c)
def z(a,b,n):
 c,d=gpow(a,b,n);return S.Integer(c)+I*S.Integer(d)
seq=[n+4*gpow(-4,7,n)[0]+8*gpow(8,1,n)[0] for n in range(70)]
for n in range(65):
 expected=[n+2*z(-4,-7,n),4*z(8,-1,n),4*z(8,1,n),2*z(-4,7,n)]
 for T,e in zip(blocks,expected):
  ans=sum(T.nth(j)*seq[n+j] for j in range(T.degree()+1))
  ck(S.expand(ans-e)==0,'exact_shift_reconstruction')
for s in range(1,513):
 n=4*s
 # compute powers modulo 3072 without huge integers
 def mp(a,b,n,m):
  c,d=1,0
  while n:
   if n&1:c,d=(a*c-b*d)%m,(a*d+b*c)%m
   a,b=(a*a-b*b)%m,2*a*b%m;n//=2
  return c,d
 v=(n+4*mp(-4,7,n,3072)[0]+8*mp(8,1,n,3072)[0])%3072
 ck(v%3==n%3 and v%1024==(n+12)%1024,'actual_mod')
 for l in range(-2,3):
  q=4*l;cond=(v-q*pow(4225,s,3072))%3072==0
  ck(cond==((n+12-q)%1024==0 and (s-l)%3==0),'quotient_crt')
classes={str(4*l):next(n for n in range(0,3072,4) if (n+12-4*l)%1024==0 and (n//4-l)%3==0) for l in range(-2,3)}
print(json.dumps({'status':'PASS','counts':dict(C),'total':sum(C.values()),'mod3072_classes':classes,'projector_degrees':[D.degree(),G.degree()],'scope':'exact finite control, synthetic quotient congruences; no global Skolem result'},indent=2))
