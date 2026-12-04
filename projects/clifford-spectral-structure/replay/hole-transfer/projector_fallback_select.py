"""Choose a certified global five-snapshot model or a locally certified Hermite model."""
from fractions import Fraction as F
from random import Random
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx,dsyevr
from balanced_inputs import methylene,chains
from projector_bench import grid,axial_dipole
from projector_bernstein import Bernstein
from projector_bernstein_bench import cases,snapshot_reference
from projector_bernstein_origin import origins
from projector_lazy_bench import benchmark,archive
from projector_origin_bench import Lapack
from projector_response import CLUSTERS,SPAN,root_anchor,orth_output,probe
from projector_transfer import ABSCISSA,INV
from projector_fast_audit import fast_bounds


def trial(h,v,verify=False):
    a=root_anchor(h,v,0.,SPAN)
    training=[(a['d'],a['u']) if z==0 else np.linalg.eigh(h+(z*SPAN)*v) for z in ABSCISSA]
    models=[]
    for sl in CLUSTERS:
        ys,bs=[],[]
        for z,(d,u) in zip(ABSCISSA,training,strict=True):
            q=u[:,sl]
            rot=np.eye(q.shape[1])
            if z!=0:
                left,_,right=np.linalg.svd(q.T@a['u'][:,sl],full_matrices=False)
                rot=left@right
            ys.append(q@rot)
            bs.append(rot.T@(d[sl,None]*rot)-z*SPAN*a['shift']*np.eye(len(rot)))
        def coeff(values):
            return [values[2],*np.tensordot(INV[1:],np.array(values)-values[2],axes=1)]
        models.append((coeff(ys),coeff(bs)))
    bounds=fast_bounds((a,models,-SPAN,SPAN),verify)
    return models,bounds


class Selector:
    def __init__(self,h,v,o):
        self.o=o
        models,bounds=trial(h,v)
        self.root=bounds is not None and max(bounds)<F(1,10**6)
        self.bounds=bounds
        if self.root:
            self.coeff=tuple(np.column_stack(c) for c in zip(models[0][0],models[1][0],strict=True))
            self.route='global'
        else:
            self.bank=Bernstein(h,v,o,4,True)
            self.route='direct'

    def values(self,t):
        if self.root:
            z=t/SPAN
            y=self.coeff[-1].copy()
            for term in reversed(self.coeff[:-1]):
                y*=z
                y+=term
            return orth_output(y[:,:1],y[:,1:],self.o)
        out=self.bank.values(t)
        self.route=self.bank.route
        return out


def select_cases():
    yield from ((n,p,o) for n,p,o,_ in cases())
    yield from ((n,p,axial_dipole(p,n)[0]) for n,p in origins() if '@five-eighths' in n)
    for n,p,_ in methylene():
        yield n,p,probe(p)
    for n,p,_ in chains(True):
        if any(x+'@' in n for x in ('1.7','2.5')):
            yield n,p,axial_dipole(p,n)[0]


def main():
    assert pyscf.lib.num_threads()==1
    rounds=5
    seed=58019
    ts=grid()*10
    off=np.random.default_rng(97144).uniform(-SPAN,SPAN,193)
    raw,details={},{}
    rng=Random(seed)
    methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                 fixed4=lambda h,v,o:Bernstein(h,v,o,4,True),snap5=snapshot_reference,select=Selector)
    for n,p,o in select_cases():
        raw[n],details[n]=benchmark(n,p,o,ts,off,methods,rng,rounds)
    archive('projector-fallback-select',ts,off,rounds,seed,raw,details)


if __name__=='__main__':
    main()

