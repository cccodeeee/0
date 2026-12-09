from math import gcd,lcm
from collections import Counter
import json

def factors(n):
    ans={}; p=2
    while p*p<=n:
        while n%p==0: ans[p]=ans.get(p,0)+1;n//=p
        p+=1
    if n>1:ans[n]=1
    return ans

def mul(a,b,m):return ((a[0]*b[0]-a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0])%m)
def power(a,n,m):
    b=(1%m,0)
    while n:
        if n&1:b=mul(b,a,m)
        a=mul(a,a,m);n//=2
    return b

def F(s,l,m):return (s+power((-2047,3696),s,m)[0]+2*power((3713,2016),s,m)[0]-l*pow(4225,s,m))%m

def crt(a,m,b,n):return a+m*((b-a)*pow(m,-1,n)%n) if n>1 else a

def period(m):
    fs=factors(m)
    return lcm(m,*[p*p-1 for p in fs if p>2])

C=Counter(); examples=[]
def ck(ok,key):
    assert ok,key
    C[key]+=1
# Count all classes in a certified eventual period, not just existence.
for m in range(2,41):
    P=period(m); start=max(factors(m).values()); assert P%m==0
    A=power((-2047,3696),start,m);B=power((3713,2016),start,m);h=pow(4225,start,m); initial=(A,B,h,start%m)
    counts=[[0]*m for _ in range(5)]
    for s in range(start,start+P):
        for j,l in enumerate(range(-2,3)):counts[j][(s+A[0]+2*B[0]-l*h)%m]+=1
        A=mul(A,(-2047,3696),m);B=mul(B,(3713,2016),m);h=h*4225%m
    ck((A,B,h,(start+P)%m)==initial,'period')
    for row in counts:
        for c in row:ck(c==P//m,'uniform_count')
    if m in (5,13,26,35,39):examples.append({'m':m,'P':P,'each_residue_count':P//m,'branches':5})
# Construct by ascending prime; choose an arbitrary target and extra digits zero.
def construct(m,l,y):
    fs=factors(m);P=period(m); E=factors(P); r=0;D=1
    for p,e in sorted(E.items()):
        k=fs.get(p,0);L=1 if p==2 else p*p-1
        if k:
            ck(D%L==0,'dependency');a=r%L; t=0;step=1
            # Make s large enough to remove nonunits; shift by L*p^k*k.
            off=p**k*k
            for j in range(1,k+1):
                mm=p**j
                hits=[t+b*step for b in range(p) if F(a+L*(t+b*step+off),l,mm)==y%mm]
                ck(len(hits)==1,'lift');t=hits[0];step*=p
            v=(a+L*t)%step
        else:v=0;step=1
        r=crt(r,D,v,p**e);D*=p**e
    s=r+P*(max(fs.values())+1)
    ck(F(s,l,m)==y%m,'construction');ck(F(s+P,l,m)==y%m,'progression')
    return s
for m in [2,5,13,65,1024,2**12*5**3*13**2,3**4*7**2*17,2**20*3**5*5**4*13**3*19,31*37*41]:
    for l in range(-2,3):
        for y in [-11,0,1,m//2,m-1]:construct(m,l,y)
# Unit/nonunit split and isometry controls on actual full functions above threshold.
for p in [2,3,5,7,11,13,17]:
    L=1 if p==2 else p*p-1;k=3;mm=p**k
    for r in range(min(L,8)):
        for l in range(-2,3):
            vals=[F(r+L*(t+mm*k),l,mm) for t in range(mm)]
            ck(len(set(vals))==mm,'local_bijection')
            for t in range(0,mm, max(1,mm//25)):
                for h in (1,p,p*p):
                    ck((vals[(t+h)%mm]-vals[t]-L*h)%(min(mm,p*h))==0,'local_isometry')
print(json.dumps({'status':'PASS','counts':dict(C),'total':sum(C.values()),'examples':examples,'scope':'finite tests of period and exact modular distribution, constructive lifts; no Skolem solution'},ensure_ascii=False,indent=2))
