"""Two-angle inequality for any fixed mixture of fixed-axis pairs.
Angles are magnitudes in one quadrant. Fold the measured sign before comparing.
No assumption on throughput, spectral smoothness, or number of paths.
The inequality is derived in Supplementary Note 3 of article 05 and evaluated here.
"""
import numpy as np
from mo_lines import *
DEG=np.pi/180
def fold(x):
    j=x%180
    return np.minimum(j,180-j),np.where(j<=90.,1.,-1.)
def pair_bound(l,h,a,b):
    # l upper of lower folded measurement, h lower of higher.
    # orientation magnitudes within [a,b].
    # a,b are the extreme possible angles brought into the first quadrant.
    co,si=np.cos(2*DEG*a),np.sin(2*DEG*a)
    ce,se=np.cos(2*DEG*b),np.sin(2*DEG*b)
    k=(1-co*ce)/(si*se)
    g=(1-l*h*np.where(l*h>=0,k,1.))/np.sqrt((1-l*l)*(1-h*h))
    u=2*si*se*np.maximum(0,g-k)/np.maximum((co-ce)**2,1.e-30)
    # u is the required (2p/(1-p^2))^2. If u=0 no exclusion.
    return np.sqrt(u)/(np.sqrt(1+u)+1)
def combinations0(ang,Lo,Hi,offset,e=1.,return_all=False):
    # Bound under any shared origin in an interval around offset.
    ang=np.array(ang);Lo=np.array(Lo);Hi=np.array(Hi)
    g=np.asarray(offset)
    a,sg=fold(g[...,None]+ang)
    l=np.where(sg>0,Lo,-Hi)
    h=np.where(sg>0,Hi,-Lo)
    i,j=np.triu_indices(len(ang),k=1)
    L=np.minimum(h[...,i],h[...,j])
    H=np.maximum(l[...,i],l[...,j])
    A=np.minimum(a[...,i],a[...,j])-e
    B=np.maximum(a[...,i],a[...,j])+e
    ok=(A>0)&(B<90.)&(H>L)&(L>-1)&(H<1)
    q=pair_bound(np.where(ok,L,0),np.where(ok,H,0),np.where(ok,A,25.),np.where(ok,B,50.))
    if return_all:return (i,j),q,L,H,A,B
    return np.max(q,-1)
def summary(y,t,e,ang):
    M=np.arange(-4499,4500,2)*.01
    u=combinations0(ang,y-t,y+t,M,e+.01)
    v,w=combinations0(ang,y-t,y+t,0.,e,True)[:2]
    jj=np.argmax(w)
    return [u.min(),M[u.argmin()],w[jj],ang[v[0][jj]],ang[v[1][jj]]]
