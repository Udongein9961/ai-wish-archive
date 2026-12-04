"""Post-holdout comparison: read the Walsh values already computed for diagonalization."""
import gzip
import json
import random
from collections import Counter
from statistics import median
from time import perf_counter_ns
from scan import (HERE,Layout,Solver,CsrSolver,BlockSpectrum,np,reference,group_ids,sectors)


class Boundary:
    def __init__(self,p,cut):
        mask = cut[p.rows,p.cols]
        self.ix = np.flatnonzero(mask)
        counts = mask.sum(axis=1)
        self.active = np.flatnonzero(counts)
        self.starts = np.cumsum(counts)-counts
        self.starts = self.starts[self.active]
        self.inv = p.inv
        self.rounding = 4*np.finfo(float).eps*p.width
        self.inflate = 1+8*(len(p.words)+1)*np.finfo(float).eps

    def bound(self,c,walsh_values):
        if not len(self.ix):
            return 0.
        peak = np.maximum.reduceat(abs(walsh_values.ravel()[self.ix]),self.starts)
        norm = np.bincount(self.inv,weights=abs(c))[self.active]
        return float(np.nextafter((peak+self.rounding*norm).sum()*self.inflate,np.inf))


class Gather:
    def __init__(self):
        self.plan = self.words = self.groups = self.boundary = None

    def group(self,groups):
        self.groups = groups
        ids = group_ids(groups,self.plan.size)
        self.cut = ids[:,None]!=ids
        self.batch = BlockSpectrum(groups)

    def step(self,s):
        changed = self.words!=s['terms'].keys()
        if changed:
            self.plan = Layout(s)
            self.words = set(s['terms'])
        p = self.plan
        c = p.coefficients(s)
        w = p.synthesize(c)
        h = p.scatter(w)
        if self.groups is not None:
            if changed:
                self.boundary = Boundary(p,self.cut)
            self.b = self.boundary.bound(c,w)
            if self.b<=1e-10:
                return self.batch(h),'bound',changed
        scale = max(1.,abs(h).max())
        self.group(sectors(abs(h)>2**-42*scale/len(h)))
        self.boundary = Boundary(p,self.cut)
        self.b = self.boundary.bound(c,w)
        if self.b>1e-10:
            self.group([p.cols])
            self.boundary = Boundary(p,self.cut)
            self.b = 0.
        return self.batch(h),'build',changed


def run(method,frames):
    t0 = perf_counter_ns()
    solver = Gather() if method=='gather' else CsrSolver() if method=='csr_guard' else Solver(method)
    times = []
    for s in frames:
        start = perf_counter_ns() if times else t0
        solver.step(s)
        times.append((perf_counter_ns()-start)/1e6)
    return times


def main():
    data = json.loads(gzip.decompress((HERE/'scan.json.gz').read_bytes()))
    rng = random.Random(491872)
    out = dict(seed=491872,rounds=9,streams={})
    for mol in dict.fromkeys(s['molecule'] for s in data):
        ss = [s for s in data if s['molecule']==mol]
        gather,forms = Gather(),Solver('forms')
        bounds,errors,events = [],[],[]
        for s in ss:
            v,event,_ = gather.step(s)
            forms.step(s)
            assert np.array_equal(gather.cut,forms.cut)
            p = gather.plan
            c = p.coefficients(s)
            q = [float(x).as_integer_ratio() for x in c]
            den = max(d for _,d in q)
            a = p.scatter(p.synthesize(np.array([b*(den//d) for b,d in q],dtype=object)))
            row = int(np.where(gather.cut,abs(a),0).sum(axis=1).max())
            top,bot = gather.b.as_integer_ratio()
            assert row*bot<=den*top
            oracle = reference(s)[0]
            errors.append(float(np.max(abs(v-oracle))/max(1.,max(oracle))))
            assert errors[-1]<1e-9
            bounds.append(gather.b)
            events.append(event)
        methods = ['gather','forms','float_packed','spin_parity','csr_guard','ties_packed','whole']
        times = {k:[] for k in methods}
        for k in methods:
            run(k,ss)
        for _ in range(9):
            rng.shuffle(methods)
            for k in methods:
                times[k].append(run(k,ss))
        out['streams'][mol] = dict(bounds=bounds,counts=dict(Counter(events)),maxRelative=max(errors),
                                   sameCutsAsForms=True,roundMs=times)
        print(mol,'maxBound',max(bounds),'results',[(k,round(median(r[0] for r in v),3),
                  round(median(sum(r[1:]) for r in v),3),round(median(map(sum,v)),3)) for k,v in times.items()])
    (HERE/'gather-results.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__':
    main()
