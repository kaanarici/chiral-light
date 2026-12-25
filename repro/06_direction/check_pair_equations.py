"""Four noncoplanar sites, spinful TR-symmetric hopping, periodic along z.
Atomic units. Direct projection in coordinate space vs Fourier transition densities.
LIMIT is the largest error the test accepts, relative to the largest magnitude of each spectrum. The errors found are printed."""
import sys
if not __debug__: sys.exit("Assertions required")
import numpy as np
from itertools import product
from scipy.linalg import expm
LIMIT=2e-11
rng=np.random.default_rng(412)
r=np.array([[.2,.3,.4],[1.7,.9,1.3],[1.2,2.3,3.5],[.6,1.7,4.7]])
L=np.array([4.,4.,6.]); V=np.prod(L); B=2*np.pi/L
sig=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
bonds=[(i,j,d,rng.uniform(-.21,.21)*np.eye(2)+1j*np.einsum('i,ijk->jk',rng.normal(size=3)*.035,sig)) for i,j,d in [(0,1,0),(1,2,0),(2,3,0),(3,0,1),(0,2,0),(1,3,0)]]
def band(k):
 h=np.diag(np.repeat([-.55,-.31,.25,.48],2)).astype(complex)
 vel=np.zeros((2,8,8),complex)
 for i,j,d,t in bonds:
  delta=r[j]-r[i]+d*L*[0,0,1]
  a,b=slice(2*i,2*i+2),slice(2*j,2*j+2)
  h[a,b]=t*np.exp(1j*k*delta[2]); h[b,a]=h[a,b].conj().T
  vel[:,a,b]=1j*delta[:2,None,None]*h[a,b]; vel[:,b,a]=vel[:,a,b].conj().transpose(0,2,1)
 e,u=np.linalg.eigh(h)
 return e,u,vel
ks=np.arange(-1,2)*B[2]/3; N=len(ks)
G=np.array(list(product(range(-1,2),repeat=3)))*B
Gx=G[np.any(G!=0,axis=1)]
def bare(q):return 4*np.pi/np.sum((Gx+[0,0,q])**2,axis=1)
def screen(d):return 4*np.pi/(.22+np.sum((G+[0,0,d])**2,axis=1))/4
grid=np.linspace(.2,1.2,121); width=.043
def input_states(q):
 states=[]
 for k in ks:
  e,c,_=band(k+q/2); f,v,_=band(k-q/2); op=band(k)[2]+1j*q/2*np.array([np.kron(np.eye(4),s) for s in (sig[1],-sig[0])])
  for i,j in product([4,5],[2,3]):
   states.append((k,e[i]-f[j],c[:,i],v[:,j],op))
 return states
def real(states,q,full=False):
 # Real-space electron times conjugate hole. Exchange acts on coincident, spin-traced amplitudes.
 x=np.exp(1j*r@Gx.T); interaction=(x*bare(q if full else 0))@x.conj().T
 pairs=[np.outer(c,v.conj()) for k,de,c,v,op in states]
 traces=np.array([p.diagonal().reshape(4,2).sum(1) for p in pairs])
 delta=r[:,None]-r[None,:]
 H=np.diag([s[1] for s in states]).astype(complex)
 for a,(ka,_,*_) in enumerate(states):
  for b,(kb,_,*_) in enumerate(states):
   w=np.exp(1j*delta@G.T)@screen(ka-kb)
   H[a,b]+=(np.vdot(traces[a],interaction@traces[b])-np.vdot(pairs[a],np.kron(w,np.ones((2,2)))*pairs[b]))/(V*N)
 assert np.allclose(H,H.conj().T)
 dip=np.array([[np.vdot(p,(s[-1][0]+h*1j*s[-1][1])/np.sqrt(2)) for h in (1,-1)] for s,p in zip(states,pairs)])
 # Matrix function, no exciton eigenvectors in this reference.
 res=[]
 for E in grid:
  u=(H-E*np.eye(len(H)))/width
  res.append(np.diag(dip.conj().T@expm(-u@u/2)@dip).real/(V*N))
 l,rr=np.array(res).T
 return np.array([l-rr,(l+rr)/2])
def fourier(states,q,fault=''):
 H=np.diag([t[1] for t in states]).astype(complex)
 def rho(u,v,g):return (u.conj()*v)@np.exp(1j*r.repeat(2,axis=0)@g.T)
 for i,(k,_,c,v,op) in enumerate(states):
  for j,(p,_,d,w,_) in enumerate(states):
   rep=(rho(c,v,Gx)*bare(q if fault=='dispersion' else 0))@rho(d,w,Gx).conj()
   att=(rho(c,d,G)*screen(k-p))@rho(v,w,G).conj()
   H[i,j]+=((2 if fault=='double exchange' else 1)*rep+(1 if fault=='repulsive direct' else -1)*att)/V/(1 if fault=='omit mesh' else N)
 levels,U=np.linalg.eigh(H)
 t=np.array([[np.vdot(c,a@v) for a in m] for k,_,c,v,m in states])
 a,b=((U.T if fault=='wrong bra' else U.conj().T)@t).T
 lines=np.array([-2*np.imag(a.conj()*b),.5*(abs(a)**2+abs(b)**2)])
 return lines@np.exp(-.5*((levels[:,None]-grid)/width)**2)/(N*V)
def combine(data,q):
 p,m=data
 return np.array([(p[0]-m[0])/(2*q),(p[1]+m[1])/2])
def err(x,y):return abs(x-y).max(1)/abs(y).max(1)
for q in [.005,.0005,.00005]:
 inputs=[(input_states(s),s) for s in [q,-q]]
 ref=combine([real(*t) for t in inputs],q)
 print('q',q,'max |R|,S',abs(ref).max(1))
 for f in ['','repulsive direct','double exchange','omit mesh','wrong bra','dispersion']:
  spec=combine([fourier(*t,f) for t in inputs],q)
  if f=='dispersion':
   corrected=combine([real(*t,True) for t in inputs],q)
   print('v(G+q) real/Fourier errors',err(spec,corrected),'effect vs frozen',err(spec,ref))
   assert max(err(spec,corrected))<LIMIT
  else:
   er=err(spec,ref); print(f or 'frozen exchange',er)
   assert (max(er)>1e-3 if f else max(er)<LIMIT)
