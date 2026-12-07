"""Gibbs jump-information reconstruction. Python/numpy/scipy/sympy.
Exact symbolic checks distinguished from floating-point experiments.
"""
import numpy as np
import sympy as sp
from scipy.special import bernoulli
import json
from pathlib import Path
from math import factorial,pi
exact=0

def check(x):
 global exact
 assert x
 exact+=1
# Bernoulli periodic jump carriers and Fourier recurrence.
t=sp.symbols('t'); L=2*sp.pi
for j in range(6):
 b=-L**j*sp.bernoulli(j+1,t/L)/sp.factorial(j+1)
 for m in range(j+2):
  p=sp.diff(b,t,m)
  check(sp.simplify(p.subs(t,0)-p.subs(t,L))==int(m==j))
 check(sp.integrate(b,(t,0,L))==0)
 if j:check(sp.simplify(sp.diff(b,t)+L**(j-1)*sp.bernoulli(j,t/L)/sp.factorial(j))==0)
# Finite unknown jump exponential moment: exact Prony with Gaussian rational nodes.
z=[sp.Integer(1),-sp.Integer(1),sp.I]; a=[2,-3,1]; J=len(z)
y=lambda k:sp.expand(sum(a0*z0**k for a0,z0 in zip(a,z)))
for start in [1,4,9]:
 H=sp.Matrix(J,J,lambda i,j:y(start+i+j)); v=sp.Matrix([-y(start+i+J) for i in range(J)])
 check(sp.simplify(H.det())!=0); c=H.inv()*v
 for zz in z:check(sp.simplify(zz**J+sum(c[i]*zz**i for i in range(J)))==0)
 V=sp.Matrix(J,J,lambda i,j:z[j]**(start+i)); check(all(sp.simplify(v)==0 for v in V.inv()*sp.Matrix([y(start+i) for i in range(J)])-sp.Matrix(a)))
# Exact displacement L2 norm of unit sawtooth, normalized by period (d as fraction of period).
d,u=sp.symbols('d u', positive=True)
check(sp.simplify(sp.integrate((1-d)**2,(u,0,d))+sp.integrate(d**2,(u,d,1))-d*(1-d))==0)

def phi(j,x,xi):
 u=np.mod(x-xi,2*pi)/(2*pi)
 # Bernoulli polynomial via standard coefficients B_l, B_1=-1/2.
 bs=bernoulli(j+1)
 from math import comb
 return -(2*pi)**j/factorial(j+1)*sum(comb(j+1,l)*bs[l]*u**(j+1-l) for l in range(j+2))

def jc(k,jumps):
 k=np.asarray(k,dtype=float)
 return sum(A*np.exp(-1j*k*xi)/(2*pi*(1j*k)**(j+1)) for xi,j,A in jumps)

def evaluate(x,c,mean,fejer=False):
 n=len(c); k=np.arange(1,n+1)
 if fejer:c=c*(1-k/(n+1))
 return mean+2*np.real(np.exp(1j*x[:,None]*k)@c)

def reconstruct(x,c,mean,jumps):
 return evaluate(x,c-jc(np.arange(1,len(c)+1),jumps),mean)+sum(A*phi(j,x,xi) for xi,j,A in jumps)

def prony(c,K,J):
 # K,...,K+2J-1 positive modes, assuming residual absent there.
 k=np.arange(K,K+2*J); y=2*pi*1j*k*c[k-1]
 H=np.array([y[i:i+J] for i in range(J)])
 coeff=np.linalg.solve(H,-y[J:2*J]); roots=np.roots(np.r_[1,coeff[::-1]])
 xi=np.sort(np.mod(-np.angle(roots),2*pi)); z=np.exp(-1j*xi)
 A=np.linalg.lstsq(z[None,:]**k[:,None],y,rcond=None)[0].real
 return [(xx,0,aa) for xx,aa in zip(xi,A)],float(np.linalg.cond(H))

# Shifted uniform grid to avoid assigning arbitrary values at jumps.
x=(np.arange(32768)+.371)*2*pi/32768
out=[]
# square wave, 0 mean; two exactly known jumps.
sq=[(0.,0,2.),(pi,0,-2.)]; f=np.where(x<pi,1.,-1.)
for N in [16,32,64,128]:
 c=jc(np.arange(1,N+1),sq); infer,cond=prony(c,1,2)
 methods={'Fourier':evaluate(x,c,0),'Fejer':evaluate(x,c,0,True),'known_jumps':reconstruct(x,c,0,sq),'inferred_jumps':reconstruct(x,c,0,infer)}
 for name,g in methods.items():
  out.append({'case':'square','N':N,'method':name,'max_error':float(np.max(np.abs(g-f))),'rms':float(np.sqrt(np.mean((g-f)**2))),'overshoot':float(max(0,np.max(np.abs(g))-1))})
 assert np.max(np.abs(methods['known_jumps']-f))<1e-12
 assert np.max(np.abs(methods['inferred_jumps']-f))<1e-11
# smooth finite band + two unknown distinct jumps; with deterministic noisy Fourier samples as separate experiment.
js=[(.731,0,1.4),(3.217,0,-.9)]
sm=.35*np.cos(2*x)+.2*np.sin(5*x); f2=sm+sum(A*phi(j,x,xi) for xi,j,A in js)
for N in [16,32,64]:
 c=jc(np.arange(1,N+1),js);c[1]+=.175;c[4]+=-.1j
 for noise in [0,1e-7]:
  k=np.arange(1,N+1); cn=c+noise*np.exp(1j*1.37*k)
  est,cond=prony(cn,6,2); g=reconstruct(x,cn,0,est)
  delta=max(abs(est[i][0]-js[i][0]) for i in range(2))
  amp=max(abs(est[i][2]-js[i][2]) for i in range(2))
  mids=np.array([(est[i][0]+js[i][0])/2 for i in range(2)])
  fm=.35*np.cos(2*mids)+.2*np.sin(5*mids)+sum(A*phi(j,mids,xi) for xi,j,A in js)
  miderr=float(np.max(np.abs(reconstruct(mids,cn,0,est)-fm))) if noise else None
  out.append({'case':'unknown_two_jumps','N':N,'noise_per_mode':noise,'method':'Prony','max_error':float(np.max(np.abs(g-f2))),'rms':float(np.sqrt(np.mean((g-f2)**2))),'jump_location_error':float(delta),'jump_amplitude_error':float(amp),'condition':cond,'misaligned_midpoint_error':miderr})
  if not noise:assert np.max(np.abs(g-f2))<1e-11
# Higher derivative jumps; analytic smooth part is finite band.
jets=js+[(.731,1,.8),(3.217,1,-.6),(.731,2,1.1),(3.217,2,.5)]
f3=sm+sum(A*phi(j,x,xi) for xi,j,A in jets)
for N in [16,32,64,128]:
 c=jc(np.arange(1,N+1),jets);c[1]+=.175;c[4]+=-.1j
 for r in [-1,0,1,2]:
  g=evaluate(x,c,0) if r<0 else reconstruct(x,c,0,[j for j in jets if j[1]<=r])
  err=float(np.max(np.abs(g-f3)))
  # Exact absolute-tail bound on the unremoved carriers, smooth band already retained.
  bound=None if r<0 else sum(abs(A)/(pi*j*N**j) for xi,j,A in jets if j>r)
  if bound is not None:assert err<=bound+1e-12
  out.append({'case':'higher_jets','N':N,'method':f'r={r}','max_error':err,'rms':float(np.sqrt(np.mean((g-f3)**2))),'tail_bound':bound})
# Non-identifiability: a high-pass carrier has zero observed coefficients, retains unit jump.
# Fourier equality holds by analytic coefficients; check on symbolic moment representation.
for n in range(1,6):
 k=sp.Integer(n);cc=sp.integrate((sp.Rational(1,2)-t/L)*sp.exp(-sp.I*k*t),(t,0,L))/L
 check(sp.simplify(cc-1/(L*sp.I*k))==0)
tol=1e-4
N0=next(n for n in range(1,10000) if 1.4/(pi*n)+1.6/(2*pi*n*n)<=tol)
N1=next(n for n in range(1,10000) if 1.6/(2*pi*n*n)<=tol)
print('Certified N at tolerance 1e-4 (r=0,1):',N0,N1)
print('Exact symbolic assertions:',exact)
for row in out:
 print(json.dumps(row,ensure_ascii=False))
Path(__file__).with_name('gibbs_results.json').write_text(json.dumps({'exact_assertions':exact,'grid_points':len(x),'results':out},ensure_ascii=False,indent=2))
