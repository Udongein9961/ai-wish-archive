"""Exploratory replay of independent published coefficient vectors on equal supports."""
import json
from collections import defaultdict
from statistics import median
from time import perf_counter_ns
import random

from screen import Worker,check
import numpy as np
from scipy.sparse.csgraph import connected_components
from corpus import HERE,cases,chem_terms,oracle_parts
from routes import walsh,chemical


def sectors(mask):
    n,ids = connected_components(mask,directed=False)
    return [np.flatnonzero(ids==k) for k in range(n)]


class Layout:
    def __init__(self,case):
        self.words = [w for w,c in case['terms'].items() if c]
        self.size = 2**case['n']
        self.labels,_ = chem_terms(case)
        self.z = self.labels//self.size
        self.flips,self.inv = np.unique(self.labels%self.size,return_inverse=True)
        self.phase = np.array([(-1.)**(w.count('Y')//2) for w in self.words])
        self.cols = np.arange(self.size)
        self.rows = self.flips[:,None]^self.cols
        self.width = case['n']

    def coefficients(self,case):
        return self.phase*np.fromiter((case['terms'][w] for w in self.words),float,len(self.words))

    def synthesize(self,c):
        w = np.zeros((len(self.flips),self.size),dtype=c.dtype)
        w[self.inv,self.z] = c
        walsh(w)
        return w

    def scatter(self,w):
        a = np.zeros((self.size,self.size),dtype=w.dtype)
        a[self.rows,self.cols] = w
        return a

    def support(self,c):
        # Signed, fixed-radix limbs. All intermediate Walsh sums fit int64.
        ratios = [float(v).as_integer_ratio() for v in c]
        den = max(d for _,d in ratios)
        nums = [a*(den//b) for a,b in ratios]
        bits = 60-self.width
        base = 1<<bits
        length = max(abs(v).bit_length() for v in nums)
        carry = np.zeros((len(self.flips),self.size),dtype=np.int64)
        nonzero = np.zeros_like(carry,dtype=bool)
        for shift in range(0,length,bits):
            digit = np.fromiter(((1 if v>=0 else -1)*((abs(v)>>shift)&(base-1)) for v in nums),
                                dtype=np.int64,count=len(nums))
            total = self.synthesize(digit)+carry
            nonzero |= (total & (base-1))!=0
            carry = total >> bits
        return self.scatter(nonzero | (carry!=0))


def eig(h,groups):
    # Single full update. No extra zero coefficient plane or multiplication.
    if len(groups)==1:
        return np.sort(abs(np.linalg.eigvalsh(h)))
    vals = []
    by_size = defaultdict(list)
    for g in groups:
        by_size[len(g)].append(g)
    for width,gs in by_size.items():
        ix = np.array(gs)
        if width==1:
            vals.append(h[ix[:,0],ix[:,0]])
        else:
            vals.append(np.linalg.eigvalsh(h[ix[:,:,None],ix[:,None,:]]).ravel())
    return np.sort(abs(np.concatenate(vals)))


def stream(cases_,method,worker,known):
    plan = Layout(cases_[0])
    groups,cut = None,None
    vals,events = [],[]
    miss = False
    for j,s in enumerate(cases_):
        c = plan.coefficients(s)
        if method=='frozen' and not miss:
            res = worker.run(s['n'],plan.labels.tolist(),c,np.zeros_like(c),[(1.,1.)])
            if res['spectra'] is not None:
                vals.append(np.array(res['spectra'][0]))
                continue
            miss = True  # identical support for this entire declared stream
        h = plan.scatter(plan.synthesize(c))
        if method=='whole':
            groups = [np.arange(len(h))]
        elif method=='known':
            groups = known[j]
        elif method in ('exact','exact_flip'):
            mask = plan.support(c)
            h[~mask] = 0
            if groups is None or mask[cut].any():
                if groups is not None and method=='exact_flip' and not mask[cut[::-1,::-1]].any():
                    # An all-bit Pauli X relabels i to (N-1) xor i.
                    groups = [ix^(len(h)-1) for ix in groups]
                    events.append('complement')
                else:
                    events.append('build' if groups is None else 'rebuild')
                    groups = sectors(mask)
                ids = np.empty(len(h),int)
                for k,ix in enumerate(groups):
                    ids[ix] = k
                cut = ids[:,None]!=ids
            else:
                events.append('reuse')
        else:
            scale = max(1.,abs(h).max())
            mask = abs(h)>2**-42*scale/len(h)
            groups = sectors(mask)
        vals.append(eig(h,groups))
    return np.stack(vals),events


def main():
    grouped = defaultdict(list)
    for s in cases()[0]:
        if s['domain']=='chem':
            grouped[tuple(sorted(w for w,c in s['terms'].items() if c))].append(s)
    rows = []
    rng = random.Random(28817)
    with Worker() as worker:
        for cohort in grouped.values():
            if len(cohort)<2:
                continue
            known,ref,stale = [],[],[]
            plan = Layout(cohort[0])
            for s in cohort:
                (a,b),num,den = chemical(s,True)
                mask = plan.support(plan.coefficients(s))
                assert np.array_equal(mask,num!=0)
                known.append(sectors(mask))
                pa,pb = oracle_parts(s)
                ref.append(np.sort(np.linalg.svd(pa+pb,compute_uv=False)))
                approx = eig(a+b,known[0])
                stale.append(float(max(abs(approx-ref[-1]))))
            ref = np.stack(ref)
            methods = ['exact','exact_flip','whole','native','known','frozen']
            raw = {}
            for name in methods:
                out,events = stream(cohort,name,worker,known)
                raw[name] = dict(error=check(out,ref),samples=[],events=events)
            for _ in range(9):
                rng.shuffle(methods)
                for name in methods:
                    start = perf_counter_ns()
                    stream(cohort,name,worker,known)
                    raw[name]['samples'].append((perf_counter_ns()-start)/1e6)
            for d in raw.values():
                d['medianMs'] = median(d['samples'])
            rows.append(dict(names=[s['name'] for s in cohort],methods=raw,
                             stalePartitionAbsErrors=stale))
    result = dict(rows=rows,orderSeed=28817)
    (HERE/'replay-results.json').write_text(json.dumps(result,indent=2)+'\n')
    for row in rows:
        print(row['names'],row['methods']['exact']['events'],row['stalePartitionAbsErrors'])


if __name__=='__main__':
    main()
