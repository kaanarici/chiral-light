"""Mueller matrices from Jones matrices, and the six parts of a differential Mueller matrix."""
import numpy as np

I=np.eye(2)
J=np.array([[0.,-1],[1.,0.]])
P=np.array([[[1,0],[0,1]],[[1,0],[0,-1]],[[0,1],[1,0]],[[0,-1j],[1j,0]]])

def mueller(A):
    return np.einsum('iab,...bc,jcd,...ad->...ij',P,A,P,A.conj(),optimize=True).real/2

def project(L):
    """CD, CB, LD, LD', LB, LB'."""
    return np.stack([(L[...,0,3]+L[...,3,0])/2,(L[...,1,2]-L[...,2,1])/2,
          -(L[...,0,1]+L[...,1,0])/2,-(L[...,0,2]+L[...,2,0])/2,
          (L[...,3,2]-L[...,2,3])/2,(L[...,1,3]-L[...,3,1])/2],-1)
