"""Bound the spectral error of exact reflected blocks on the published binary64 integrals."""
from fractions import Fraction
from math import lcm
import numpy as np
from lab_audit import spectral_bounds

TOL=Fraction(1,10**10)
SCALE=1<<48


def integer_h(case):
    # A common power-of-two denominator retains even the smallest input coefficient.
    terms=[float(x).as_integer_ratio() for a in (case['h'],case['g']) for x in a.ravel()]
    den=max(d for n,d in terms)
    values=np.array([n*(den//d) for n,d in terms],dtype=object)
    h=values[:36].reshape(6,6)
    g=values[36:].reshape(6,6,6,6)
    eye=np.eye(6,dtype=int)
    two=np.kron(h,eye)+np.kron(eye,h)+g.transpose(0,2,1,3).reshape(36,36)
    # The omitted core energy contributes a scalar and cancels from both commutators.
    return two+two.T,2*den


def integers(v):
    return np.rint(v*SCALE).astype(np.int64).astype(object)


def cofactor(a):
    if len(a)==1: return a[0,0]
    if len(a)==2: return a[0,0]*a[1,1]-a[0,1]*a[1,0]
    return sum((-1)**j*a[0,j]*cofactor(np.delete(a[1:],j,axis=1)) for j in range(len(a)))


def plane_fraction(v):
    v=integers(v)
    gram=v.T@v
    det=cofactor(gram)
    assert det>0
    adj=np.array([[(-1)**(i+j)*cofactor(np.delete(np.delete(gram,i,axis=0),j,axis=1))
                   for j in range(len(gram))] for i in range(len(gram))],dtype=object).T
    reflection=det*np.eye(6,dtype=object)-2*v@adj@v.T
    return reflection,det


def certify(exact,fit):
    h,den=exact
    r,d=plane_fraction(fit['v'])
    big=np.kron(r,r)
    product=h@big
    numerator=product-product.T
    divisor=2*den*d*d
    upper=Fraction(max(abs(numerator).sum(1)),divisor)
    lower=Fraction(max(abs(numerator).ravel()),divisor)
    accepted=upper<=TOL
    record=dict(accepted=accepted,upper=float(upper),lower=float(lower))
    if lower<=TOL<upper:
        refined=spectral_bounds(numerator*Fraction(1,divisor))
        record.update(accepted=refined['accepted'],upper=min(float(upper),refined['upper']),
                      lower=max(float(lower),refined['lower']),power=refined)
    if fit['j'] is not None:
        j=integers(fit['j'])
        assert np.array_equal(j,-j.T)
        eye=np.eye(6,dtype=int)
        big_j=np.kron(j,eye)+np.kron(eye,j)
        term=h@big_j-big_j@h
        rate=Fraction(max(abs(term).sum(1)),den*SCALE)
        # Triangle inequality and orthogonality give B(t) <= B(0)+|t|*rate.
        # Use the exact row bound here, independently of any power refinement.
        cap=upper+Fraction(11,7)*rate
        record.update(familyAccepted=cap<=TOL,familyUpper=float(cap),rate=float(rate))
    return record
