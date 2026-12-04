"""Search all sign masks with the exact moment screen, then verify survivors on the interval."""
from hashlib import sha256
import json
import sys
from dispatch import BUDGET, WIDTH, np, selected_sector
from experiment import HERE, Solver, cistring, matrix, save
from fes_exclusion import BUDGET as EXACT_BUDGET, dyadic, moment_lower, transfer_cases
from model import Sector, inputs
from coverage import Certified
sys.path.append(str(HERE.parent/'cluster-study'))
from hole_matrix import fast_hole


class AffineHole:
    def __init__(self,p,*,direction=None):
        assert (p['a'],p['b'])==(len(p['h'])-1,1)
        self.h,self.offset = fast_hole(dict(p,e=0.))
        self.v,self.slope = fast_hole(dict(p,e=0.,h=p['h'] if direction is None else direction,
                                           g=np.zeros_like(p['g'])))

    def values(self,t,e):
        return np.linalg.eigvalsh(self.h+t*self.v)+(self.offset+t*self.slope+e)


class MomentSearch(Solver):
    def __init__(self,p):
        self.base = matrix(p,p['h'],p['g'])
        self.slope = matrix(p,p['h'],np.zeros_like(p['g']))
        self.parts = [(self.base,self.slope)]
        n = len(p['h'])
        a,b = [cistring.make_strings(range(n),p[key]) for key in ('a','b')]
        state = (a[:,None]^b).ravel()
        raw,k = dyadic(self.base)
        candidates = []
        for mask in range(1,1<<(n-1)):
            tag = np.bitwise_count(state & mask)%2
            if tag.min()==tag.max():
                continue
            lower = moment_lower(raw,k,tag[:,None]!=tag)
            if lower<=EXACT_BUDGET:
                candidates.append((lower,mask,tag))
        self.attempts = []
        self.kept = None
        for _,mask,tag in sorted(candidates,key=lambda c:(c[0],c[1])):
            order = np.argsort(tag,kind='stable')
            tag = tag[order]
            h,v = [m[np.ix_(order,order)] for m in (self.base,self.slope)]
            parts = [(h[np.ix_(tag==j,tag==j)],v[np.ix_(tag==j,tag==j)]) for j in (0,1)]
            sector = Sector(h,v,parts,tag)
            row,nodes = selected_sector(sector,WIDTH,BUDGET)
            self.attempts.append((mask,row['route']))
            if row['route']!='rejected':
                self.parts = parts
                self.kept = order,sector,row,nodes
                break


def archive(name,w,native,sectors,rows,nodes):
    sys.path.insert(0,str(HERE.parent/'eight-block-study'))
    from audit import verify
    arrays = dict(w=w,native0=native[0],native1=native[1])
    manifest = []
    for i,(s,row,cache) in enumerate(zip(sectors,rows,nodes,strict=True)):
        for key in ('h','slope','d','ds'):
            arrays[f's{i}_{key}'] = getattr(s,key)
        times = sorted(cache)
        manifest.append(dict(row,times=times))
        for j,t in enumerate(times):
            arrays[f's{i}_q{j}'] = cache[t]
    path = HERE/name
    path.mkdir(exist_ok=True)
    np.savez_compressed(path/'proof.npz',**arrays)
    result = dict(width=WIDTH,sectors=manifest,sha256=sha256((path/'proof.npz').read_bytes()).hexdigest())
    (path/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    verify(path)


def main():
    from dispatch_timing import timed,summary
    from random import Random
    fes = {k:p for k,p in transfer_cases() if p['family']=='FeS'}
    recovered = {}
    for k,p in fes.items():
        bank = MomentSearch(p)
        recovered[k] = dict(attempts=bank.attempts,sizes=[len(h) for h,v in bank.parts])
        if bank.kept is not None and '--timing-only' not in sys.argv:
            order,s,row,nodes = bank.kept
            archive('dispatch-fes',np.eye(len(order))[:,order],[bank.base,bank.slope],
                    [s],[row],[nodes])
    names = [k for k,entry in recovered.items() if len(entry['sizes'])>1]
    assert len(names)==1
    p = fes[names[0]]
    x = np.linspace(-WIDTH,WIDTH,2049)
    initial = x[::4]
    grid = np.r_[initial[::16],initial[np.arange(513)%16!=0],x[np.arange(2049)%4!=0]]
    assert len(np.unique(grid))==2049
    factories = dict(selected=lambda:MomentSearch(p),support=lambda:Solver(p,'all-parities'),
                     spin=lambda:Solver(p,'spin'),dense=lambda:Solver(p,'dense'),hole=lambda:AffineHole(p))
    rows = timed(factories,p,p['h'],0.,grid,7,Random(31209))
    save('dispatch-fes-times.json',dict(geometry=names[0],grid=grid.tolist(),decisions=recovered,
                                        trials=rows['trials'],summary=summary([rows],[1,33,129,513,2049])))
    if '--timing-only' in sys.argv:
        return
    p,v,_ = inputs()
    bank = Certified(p,v,sector_check=selected_sector,amplitude=1e-10)
    assert bank.accepted
    archive('dispatch-nitrogen',bank.w,bank.native,bank.model.sectors,bank.sectors,bank.nodes)


if __name__=='__main__':
    main()
