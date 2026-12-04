"""Particle-hole form of the FeS six-electron M_S=2 sector and spin projection."""
from fractions import Fraction
from cluster import np


def hole_integrals(z,exact=False):
    if exact:
        values=[float(x).as_integer_ratio() for a in (z['h'],z['g']) for x in a.ravel()]
        den=max(d for _,d in values)
        t=np.array([n*(den//d) for n,d in values],dtype=object)
        h=t[:36].reshape(6,6);g=t[36:].reshape((6,)*4)
    else: h,g=z['h'],z['g']
    j=sum(g[i,i,:,:] for i in range(6))
    k=sum(g[:,i,i,:] for i in range(6))
    eye=np.eye(6,dtype=int)
    v=-np.kron((h+j-k).T,eye)+np.kron(eye,h+j)-g.transpose(1,2,0,3).reshape(36,36)
    # Full-alpha reference plus core. Keep its denominator independent of the matrix.
    twice=2*h.trace()+sum(g[i,i,l,l]-g[i,l,l,i] for i in range(6) for l in range(6))
    if exact: return (v+v.T,2*den),Fraction(twice,2*den)+Fraction(z['e'])
    return (v+v.T)/2,(z['e']+twice/2)


def spin_leak(exact):
    h,d=exact
    identity=np.eye(6,dtype=int).ravel()
    w=np.outer(identity,identity)
    # W/6 is the septet projector. The rest of this sector is pure quintet.
    cross=6*(h@w+w@h)-2*w@h@w
    return Fraction(max(abs(cross).sum(1)),36*d)


def distance(a,b,offset):
    h,ad=a;k,bd=b
    delta=(h*bd-k*ad)*offset.denominator
    delta-=offset.numerator*ad*bd*np.eye(36,dtype=object)
    return Fraction(max(abs(delta).sum(1)),ad*bd*offset.denominator)
