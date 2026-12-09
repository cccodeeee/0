from collections import Counter
import json
C=Counter()
def ck(x,k):
    assert x,k
    C[k]+=1

def depth(x,B):
    assert x != 0
    k=0
    while x%B==0: x//=B;k+=1
    return k

def check_interval(B,R,A,L,D):
    K=0
    while B**(K+1)<=L:K+=1
    assert D>=K
    M=B**D
    ds=[]
    for t in range(A,A+L):
        z=(t-R)%M
        ds.append(D if z==0 else depth(z,B))
    ns=[]
    for k in range(1,K+1):
        b=B**k;r=R%b
        N=(A+L-1-r)//b-(A-1-r)//b
        ck(N==sum(x>=k for x in ds),'counts')
        ck(L//b<=N<=(L+b-1)//b,'discrepancy')
        ns.append(N)
    trimmed=sum(ds)-max(ds)
    ck(trimmed==sum(n-1 for n in ns),'trimmed')
    ck(sum(d>K for d in ds)<=1,'extreme_count')
    ck(trimmed*(B-1)<=L,'upper')
    ck(trimmed*(B-1)>=L-2*K*(B-1)-B,'lower')
    ck(sum(d>=k for d in ds)==((A+L-1-R%(B**k))//(B**k)-(A-1-R%(B**k))//(B**k)),'deep_count') if (k:=K+1)<=D else None

for B in range(2,9):
    D=3
    for R in range(B**2):
        for A in (0,1,7,31,97):
            for L in (1,2,B-1,B,B+1,B**2-1,B**2,B**2+1):
                check_interval(B,R,A,L,D)

def mul(a,b,m):return ((a[0]*b[0]-a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0])%m)
def power(a,n,m):
    b=(1,0)
    while n:
        if n&1:b=mul(b,a,m)
        a=mul(a,a,m);n//=2
    return b

def ip(p,k):
    x=2 if p==5 else 8;m=p
    for j in range(1,k):
        x+=m*((-(x*x+1)//m)*pow(2*x,-1,p)%p);m*=p
    assert (x*x+1)%m==0
    return x

def F(p,r,t,k):
    m=p**k;i=ip(p,k);n=12*t+r
    return (n+2*pow(-4-7*i,n,m)+4*pow(8+(-i if p==5 else i),n,m))%m

def lift(p,r,D):
    a=0;m=1
    for k in range(1,D+1):
        hits=[a+m*d for d in range(p) if F(p,r,a+m*d,k)==0]
        ck(len(hits)==1,'root_lift');a=hits[0];m*=p
    return a

roots=[];D=16
for r in (0,4,8):
    a=lift(5,r,D);b=lift(13,r,D);m=5**D;q=13**D
    R=a+m*((b-a)*pow(m,-1,q)%q)
    ck(R%m==a and R%q==b,'crt')
    roots.append({'r':r,'digits':D,'R':str(R)})
    for L in (1,2,64,65,66,100,512,4224,4225,4226):
        for A in (0,1,max(0,R%65**3-L//2),max(0,R-L//2),R+1):
            check_interval(65,R,A,L,D)
    for t in range(201):
        for k in range(1,5):
            ck(((t-R)%65**k==0)==(F(5,r,t,k)==0 and F(13,r,t,k)==0),'actual_prefix')
for s in range(2,51):
    n=4*s;k=2*s
    for j in (1,2,3,7):
        m=4*(s+j*5**k)
        ck(m-n>=4*5**(n//2)>2**n,'spacing')
for p in (2,5,13,65):
    for k in (1,2,3):
        M=p**k
        for r in (0,1,M-1):
            for a in (0,1,7,M,M+1):
                for L in (1,max(1,M-1),M):
                    first=a+(r-a)%M
                    ans=[first] if first<a+L else []
                    brute=[t for t in range(a,a+L) if t%M==r]
                    ck(ans==brute,'extract')
from math import lcm

def fl(s,l,m):
    return (s+power((-2047,3696),s,m)[0]+2*power((3713,2016),s,m)[0]-l*pow(4225,s,m))%m

for s in range(1,49):
    for p in (5,13):
        k=4*s+1;m=p**k;P=lcm(m,p*p-1);sp=s+P*k
        i=ip(p,k);n=4*s
        g=(n+2*pow(-4-7*i,n,m)+4*pow(8+(-i if p==5 else i),n,m))*pow(4,-1,m)%m
        for l in range(-2,3):
            tail=fl(sp,l,m)
            ck(tail==g,'tail_unit_formula')
            delta=(fl(s,l,m)-tail)%m
            ck(delta!=0 and depth(delta,p)==(4*s if l==0 else 2*s),'tail_lost_depth')
    for p in (2,3,7,17):
        m=p**5;P=lcm(m,1 if p==2 else p*p-1)
        for l in range(-2,3):
            ck(fl(s,l,m)==fl(s+5*P,l,m),'good_prime_continuity')
print(json.dumps({'status':'PASS','counts':dict(C),'total':sum(C.values()),'roots':roots,'scope':'finite truncated-depth controls, synthetic spacing pairs, actual modular tail differences; no true high event claimed'},indent=2))
