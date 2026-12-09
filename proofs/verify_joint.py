import json
from math import prod
from collections import Counter
C=Counter()
def ck(x,k):
    assert x,k
    C[k]+=1
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def norm(a): return a[0]**2+a[1]**2
def vp(a,p):
    if a==0: return float('inf')
    k=0
    while a%p==0: a//=p;k+=1
    return k
def vg(a,z):
    if a==(0,0): return float('inf')
    p=norm(z);k=0;x,y=z
    while True:
        c,d=a[0]*x+a[1]*y,a[1]*x-a[0]*y
        if c%p or d%p: return k
        a=c//p,d//p;k+=1
def ri(p,k):
    a,m=(2 if p==5 else 8),p
    for j in range(1,k):
        a=next(a+d*m for d in range(p) if ((a+d*m)**2+1)%(m*p)==0);m*=p
    return a
def f(p,r,L,t,k):
    m=p**k;i=ri(p,k);n=r+L*t
    return (n+2*pow(-4-7*i,n,m)+4*pow(8+(-i if p==5 else i),n,m))%m
roots=[];small=[];maxv=[0,0];slacks=[]
a=A=b=B=(1,0)
for n in range(257):
    u=2*(a[0]+A[0])+4*(b[0]+B[0])+n
    ck(u%4==n%4,'gaussian')
    if n<6:small.append(u)
    if n:
        v=[]
        for p,z,h in ((5,(1,2),B),(13,(2,3),b)):
            g=(n+2*A[0]+4*h[0],2*A[1]+4*h[1]);w=vg(g,z);wbar=vg(g,(z[0],-z[1]))
            ck(norm(g)>0,'gaussian');ck(wbar==vp(n,p),'gaussian');ck(w+wbar==vp(norm(g),p),'gaussian');ck(min(w,n)==min(vp(u,p),n),'gaussian');ck(norm(g)<49*65**n,'height');ck(p**(w+wbar)<49*65**n,'height');v.append(w)
        maxv=[max(x,y) for x,y in zip(maxv,v)]
        if n>=6:
            H2=169*65**n;k=(n+1)//2+1;M=5**min(n,v[0])*13**min(n,v[1]);j=0
            while 13**(2*j)<=H2:j+=1
            ck(u*u<H2,'height');ck(k<=n and 65**(2*k)>H2,'height');ck(13**(2*n)>H2,'height');ck((M*M>H2)==(u==0),'height');ck((min(v)>=k)==(u==0),'height');ck(j<=n,'height');ck((v[1]>=j)==(u==0),'height')
            if u!=0:ck(M<=abs(u),'height');ck(v[1]<j,'height')
            slacks.append(n-j)
    a=mul(a,(-4,7));A=mul(A,(-4,-7));b=mul(b,(8,1));B=mul(B,(8,-1))
for p,r,L,k in ((5,0,4,3),(13,0,12,2),(13,4,12,2),(13,8,12,2)):
    fs=[f(p,r,L,t,k) for t in range(p**k)]
    for t in range(len(fs)):
        for s in range(t): ck(vp(fs[t]-fs[s],p)==vp(t-s,p),'isometry')
    a=0;step=1;first=None
    for j in range(1,21):
        hits=[a+d*step for d in range(p) if f(p,r,L,a+d*step,j)==0]
        ck(len(hits)==1,'roots');a=hits[0];step*=p;ck(f(p,r,L,a,j)==0,'roots')
        if j==1:first=a
    ck(first==(1 if p==5 else {0:6,4:5,8:7}[r]),'roots')
    roots.append(dict(p=p,r=r,L=L,modulus=str(step),root=str(a),first=first))
for k in range(1,9):
    for rr in roots[1:]:
        m,q=5**k,13**k;s=((int(roots[0]['root'])-rr['r']//4)*pow(3,-1,m))%m;t=int(rr['root'])%q;z=s+m*((t-s)*pow(m,-1,q)%q)
        ck(0<=z<m*q,'crt')
        for zz in (z,z+m*q):ck(f(5,0,4,3*zz+rr['r']//4,k)==0,'crt');ck(f(13,rr['r'],12,zz,k)==0,'crt')
for a in range(-200,201):
    M=3**min(vp(a+27,3),3)*5**min(vp(a-125,5),3)
    ck((M>200)==(a==0),'generic')
    if a:ck(M<=abs(a),'generic')
ck(15%3==0 and 15%5==0 and 15!=0,'negative')
t0=1;L0=2;t1=t0+6**L0;L1=t1+1;t2=t1+6**L1
for p in (2,3):ck(vp(t2-t0,p)==L0,'negative');ck(vp(t2-t1,p)==L1,'negative')
print(json.dumps(dict(status='PASS',counts=dict(C),total=sum(C.values()),n_range='0..256',small=small,roots=roots,maxObservedValuations5and13=maxv,minSlack13optimized=min(slacks),scope='finite controls; global Skolem bound OPEN'),ensure_ascii=False,indent=2))
