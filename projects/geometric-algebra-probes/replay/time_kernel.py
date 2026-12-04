"""Certify stochastic simulations of every two-leaf read time from one finite experiment."""
from fractions import Fraction as F
from math import ceil, lcm

import numpy as np
from finite_readout import PHI, UNIT, time_nets
from leakage_box import DEG_T, HT, factor, raw_node, time_moment, weights
from reference_readout import ATT


KDEN = 10**12
BIAS = UNIT//200


def control_curve(fields, hypothesis):
    """Bound the entire curve by Bernstein polynomials with control-specific errors."""
    net, _ = time_nets(fields,hypothesis)
    _,err,edges,g,masks = raw_node(*fields,'both',False)
    _,mat,den,_ = weights(DEG_T)
    radii = []
    for mask,a in zip(masks,ATT):
        # The two nearest node factors give u(1-u). The three outer
        # symmetric pairs attain their largest products at the center.
        analytic = 4*factor(DEG_T,HT)*time_moment(edges,g,mask)
        radii.append([ceil(UNIT*a*(err*F(sum(abs(v) for v in row),den)
                         +analytic*F(k*(DEG_T-k),DEG_T*(DEG_T-1))))+1
                      for k,row in enumerate(mat)])
    return net,np.array(radii,dtype=np.int64)


def propose(laws, center, pad):
    """Find a kernel by maximizing bias headroom, with a feasible slack basis."""
    # Each input row has three free output probabilities. Its last entry is
    # one minus their sum. The thirteenth variable improves on an initial
    # uniform error radius of 3, so the all-zero initial solution is feasible.
    effect = (laws[:,None,:,None]*(PHI[:3]-PHI[3]).T[None,:,None,:]).reshape(6,12)
    target = (center-PHI[3]).ravel()
    upper = np.vstack((effect,-effect))
    A = np.zeros((16,13))
    A[:12,:12] = upper
    A[:12,12] = 1
    A[12:,:12] = np.repeat(np.eye(4),3,axis=1)
    rhs = np.r_[3+target-pad.ravel(),3-target-pad.ravel(),np.ones(4)]
    table = np.zeros((17,30))
    table[:16,:13],table[:16,13:29],table[:16,-1] = A,np.eye(16),rhs
    table[-1,12] = -1
    basis = list(range(13,29))
    for _ in range(1000):
        entering = np.flatnonzero(table[-1,:-1]<-1e-10)
        if not len(entering):
            break
        col = int(entering[0])
        rows = np.flatnonzero(table[:-1,col]>1e-10)
        ratio = table[rows,-1]/table[rows,col]
        tied = rows[ratio<=ratio.min()+1e-11]
        row = min(tied,key=basis.__getitem__)
        table[row] /= table[row,col]
        factors = table[:,col].copy()
        factors[row] = 0
        table -= factors[:,None]*table[row]
        basis[row] = col
    else:
        raise ArithmeticError('kernel proposal did not converge')
    sol = np.zeros(29)
    sol[basis] = table[:-1,-1]
    x = np.maximum(0,sol[:12].reshape(4,3))
    raw = np.column_stack((x,np.maximum(0,1-x.sum(axis=1))))
    integer = np.floor(raw/raw.sum(axis=1)[:,None]*KDEN).astype(np.int64)
    integer[np.arange(4),integer.argmax(axis=1)] += KDEN-integer.sum(axis=1)
    return integer


class KernelProof:
    def __init__(self,laws):
        self.laws = np.array(laws,float)
        self.den = lcm(*(v.denominator for row in laws for v in row))
        self.mass = np.array([[int(v*self.den) for v in row] for row in laws],dtype=object)

    def error(self,kernel,center,pad):
        assert 0<=kernel.min() and kernel.max()<=KDEN and np.all(kernel.sum(axis=1)==KDEN)
        values = self.mass @ kernel @ PHI
        den = self.den*KDEN
        errors = (abs(values*UNIT-center.astype(object)*den)+den-1)//den
        return int((errors+pad).max())

    def control(self,center,pad):
        identity = np.eye(4,dtype=np.int64)*KDEN
        err = self.error(identity,center,pad)
        if err<=BIAS:
            return identity,err
        k = propose(self.laws,center/UNIT,pad/UNIT)
        return k,self.error(k,center,pad)
