"""Online, full-spectrum partition reuse on published molecular geometries."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
import gzip
import hashlib
import json
import platform
import random
import sys
from collections import Counter
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import numpy as np
import scipy
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'public-study'))
from replay import Layout,eig,sectors
from routes import walsh


def group_ids(groups,n):
    ids = np.empty(n,int)
    for g in groups:
        ids[g] = min(g)
    return ids


def compile_equalities(plan,c,cut):
    """Sufficient, exact certificate that all entries crossing cut vanish."""
    active = cut[plan.rows,plan.cols].any(axis=1)[plan.inv]
    classes,first,parents,kids,signs = {},[],[],[],[]
    ids,indices = [],np.flatnonzero(active)
    if np.any(c[indices]==0):
        return None
    for k in indices:
        key = (plan.inv[k],abs(c[k]))
        cls = classes.get(key)
        if cls is None:
            cls = len(first)
            classes[key] = cls
            first.append(k)
        else:
            p = first[cls]
            parents.append(p)
            kids.append(k)
            signs.append(1 if np.signbit(c[k])==np.signbit(c[p]) else -1)
        ids.append(cls)
    if first:
        atoms = np.zeros((len(first),plan.size),dtype=np.int32)
        atoms[ids,plan.z[indices]] = np.sign(c[indices]).astype(int)
        walsh(atoms)
        forbidden = cut[plan.rows[plan.inv[first]],plan.cols]
        if np.any(atoms[forbidden]):
            return None
    return np.array(parents,int),np.array(kids,int),np.array(signs,dtype=np.int8)


def matches(cert,c):
    if cert is None:
        return False
    parents,kids,signs = cert
    return np.array_equal(c[kids],signs*c[parents])


def compile_projection(plan,c,cut):
    """Build exactly block-preserving signed atoms. Uncovered terms project to zero."""
    active_flips = cut[plan.rows,plan.cols].any(axis=1)
    clusters = []
    tolerance = 2**-38*max(1.,np.max(abs(c)))
    for flip in np.flatnonzero(active_flips):
        ix = np.flatnonzero(plan.inv==flip)
        ix = ix[np.argsort(abs(c[ix]),kind='stable')]
        group = []
        for k in ix:
            if group and abs(abs(c[k])-abs(c[group[0]]))>tolerance:
                clusters.append(group)
                group = []
            group.append(k)
        clusters.append(group)
    parents,kids,signs,omit = [],[],[],[]
    if clusters:
        atoms = np.zeros((len(clusters),plan.size),dtype=np.int32)
        for i,g in enumerate(clusters):
            atoms[i,plan.z[g]] = np.where(c[g]<0,-1,1)
        walsh(atoms)
        for row,g in zip(atoms,clusters):
            root = g[0]
            forbidden = cut[plan.rows[plan.inv[root]],plan.cols]
            if np.any(row[forbidden]):
                omit.extend(g)
            else:
                parents.extend([root]*(len(g)-1))
                kids.extend(g[1:])
                signs.extend(np.where(np.signbit(c[g[1:]])==np.signbit(c[root]),1,-1))
    return np.array(parents,int),np.array(kids,int),np.array(signs,np.int8),np.array(omit,int)


def projection_bound(cert,c):
    parents,kids,signs,omit = cert
    error = abs(c[kids]-signs*c[parents]).sum()+abs(c[omit]).sum()
    if error==0:
        return 0.
    # Margin for binary64 subtraction, positive summation, and final rounding.
    return float(np.nextafter(error*(1+8*(len(c)+1)*np.finfo(float).eps),np.inf))


class CutForms:
    """Distinct signed sums on a partition boundary, grouped by Pauli X mask."""
    def __init__(self,p,cut):
        parity = np.array([i.bit_count()%2 for i in range(p.size)],dtype=np.int8)
        cols,vals,ptr,starts,active,counts = [],[],[0],[],[],[]
        self.entries = 0
        for i,rows in enumerate(p.rows):
            js = p.cols[cut[rows,p.cols]]
            if not len(js):
                continue
            ix = np.flatnonzero(p.inv==i)
            bits = parity[js[:,None]&p.z[ix]]
            normal = np.packbits(bits^bits[:,:1],axis=1)
            _,first = np.unique(normal,axis=0,return_index=True)
            self.entries += len(js)
            starts.append(len(ptr)-1)
            active.append(i)
            counts.append(len(ix))
            signs = 1-2*bits[first]
            cols.extend(np.tile(ix,len(signs)))
            vals.extend(signs.ravel())
            ptr.extend((ptr[-1]+np.arange(1,len(signs)+1)*len(ix)).tolist())
        self.matrix = csr_matrix((np.array(vals,float),cols,ptr),shape=(len(ptr)-1,len(p.words)))
        self.starts = np.array(starts,int)
        self.active = np.array(active,int)
        self.counts = np.array(counts,int)
        self.inv = p.inv

    def bound(self,c):
        if not len(self.starts):
            return 0.
        residual = np.maximum.reduceat(abs(self.matrix @ c),self.starts)
        norm = np.bincount(self.inv,weights=abs(c))[self.active]
        eps = np.finfo(float).eps
        rounding = (4*eps*self.counts)*norm
        total = float((residual+rounding).sum())
        return float(np.nextafter(total*(1+8*(len(c)+1)*eps),np.inf))


def physical_groups(n):
    even = sum(1<<i for i in range(0,n,2))
    groups = {}
    for j in range(2**n):
        key = (int(j & even).bit_count(),int(j & ~even).bit_count())
        groups.setdefault(key,[]).append(j)
    return [np.array(g) for g in groups.values()]


def spin_parity_groups(plan):
    # Orbit representatives for the span of the Pauli X masks over F_2.
    coset = plan.cols.copy()
    for x in plan.flips:
        if coset[x]:
            coset = np.minimum(coset,coset[plan.cols^x])
    spin = group_ids(physical_groups(plan.width),plan.size)
    labels = spin*plan.size+coset
    return [np.flatnonzero(labels==key) for key in np.unique(labels)]


class BlockSpectrum:
    def __init__(self,groups):
        batches = {}
        for g in groups:
            batches.setdefault(len(g),[]).append(g)
        self.blocks = []
        for width,group in batches.items():
            ix = np.array(group)
            self.blocks.append((width,ix[:,0] if width==1 else ix[:,:,None],
                                ix[:,0] if width==1 else ix[:,None,:]))

    def __call__(self,h):
        vals = []
        for width,rows,cols in self.blocks:
            block = h[rows,cols]
            vals.append(block if width==1 else np.linalg.eigvalsh(block).ravel())
        return np.sort(abs(np.concatenate(vals)))


class Solver:
    def __init__(self,method):
        self.method = method
        self.groups = self.cut = self.plan = self.words = self.cert = None
        self.packed = None
        self.bound = None

    def set_groups(self,groups,size):
        self.groups = groups
        ids = group_ids(groups,size)
        self.cut = ids[:,None]!=ids
        self.cert = None
        self.packed = None

    def step(self,s):
        method = self.method
        layout_changed = self.plan is None or self.words != s['terms'].keys()
        if layout_changed:
            self.plan = Layout(s)
            self.words = set(s['terms'])
            self.cert = None
        plan = self.plan
        c = plan.coefficients(s)
        h = plan.scatter(plan.synthesize(c))
        # Both NumPy and the independent CSR reference consume the binary64 input.
        event = 'reuse'
        if method=='whole':
            if self.groups is None:
                self.groups = [np.arange(len(h))]
        elif method=='blind':
            if self.groups is None:
                self.set_groups(sectors(plan.support(c)),len(h))
                event = 'build'
        elif method=='spin_parity':
            if layout_changed:
                self.packed = BlockSpectrum(spin_parity_groups(plan))
                event = 'build'
            return self.packed(h),event,layout_changed
        elif method=='physics':
            if self.groups is None:
                self.set_groups(physical_groups(s['n']),len(h))
                event = 'build'
            err = np.where(self.cut,abs(h),0.).sum(axis=1).max()
            scale = max(1.,np.max(abs(h)))
            if err+2*s['n']*np.finfo(float).eps*sum(abs(c))>1e-10*scale:
                return eig(h,[np.arange(len(h))]),'fallback',layout_changed
        elif method in ('projection','forms'):
            self.bound = None
            def learn():
                return CutForms(plan,self.cut) if method=='forms' else compile_projection(plan,c,self.cut)
            def bound():
                return self.cert.bound(c) if method=='forms' else projection_bound(self.cert,c)
            if self.groups is not None:
                if self.cert is None:
                    self.cert = learn()
                b = bound()
                if b<=1e-10:
                    self.bound = b
                    return self.packed(h),'bound',layout_changed
            scale = max(1.,abs(h).max())
            self.set_groups(sectors(abs(h)>2**-42*scale/len(h)),len(h))
            self.cert = learn()
            self.packed = BlockSpectrum(self.groups)
            b = bound()
            if b<=1e-10:
                self.bound = b
            else:
                # The proposed split is unproved. A single block gives exact truncation error zero.
                self.set_groups([np.arange(len(h))],len(h))
                self.cert = learn()
                self.packed = BlockSpectrum(self.groups)
                self.bound = 0.
            return self.packed(h),'build',layout_changed
        elif method in ('float_rebuild','float_guard','float_packed'):
            scale = max(1.,np.max(abs(h)))
            if method!='float_rebuild' and self.cut is not None:
                err = np.where(self.cut,abs(h),0.).sum(axis=1).max()
                if err+2*s['n']*np.finfo(float).eps*sum(abs(c))<=1e-10*scale:
                    v = self.packed(h) if method=='float_packed' else eig(h,self.groups)
                    return v,'guard',layout_changed
            groups = sectors(abs(h)>2**-42*scale/len(h))
            if method=='float_rebuild':
                self.groups = groups
            else:
                self.set_groups(groups,len(h))
            event = 'build'
        elif method in ('ties','ties_packed') and matches(self.cert,c):
            event = 'certificate'
        else:
            mask = plan.support(c)
            if method=='exact_rebuild':
                self.groups = sectors(mask)
                event = 'build'
            elif self.groups is None or mask[self.cut].any():
                self.set_groups(sectors(mask),len(h))
                event = 'build'
            else:
                event = 'integer_check'
            if method in ('ties','ties_packed'):
                self.cert = compile_equalities(plan,c,self.cut)
        if method in ('ties_packed','float_packed'):
            if self.packed is None:
                self.packed = BlockSpectrum(self.groups)
            return self.packed(h),event,layout_changed
        return eig(h,self.groups),event,layout_changed


class CsrSolver:
    """Numerical block solver starting from the provider's published CSR triples."""
    def __init__(self):
        self.cols = self.ptr = self.rows = self.outside = self.packed = self.ids = None

    def step(self,s):
        ptr,cols,values = s['csr']
        ptr = np.asarray(ptr,dtype=np.int32)
        cols = np.asarray(cols,dtype=np.int32)
        values = np.asarray(values,dtype=float)
        n = s['shape'][0]
        changed = not np.array_equal(ptr,self.ptr) or not np.array_equal(cols,self.cols)
        if changed:
            self.ptr,self.cols = ptr,cols
            self.rows = np.repeat(np.arange(n),np.diff(ptr))
            if self.ids is not None:
                self.outside = np.flatnonzero(self.ids[self.rows]!=self.ids[cols])
        a = csr_matrix((values,cols,ptr),shape=(n,n))
        rebuild = self.packed is None
        if not rebuild and len(self.outside):
            # Infinity norm bounds the eigenvalue error for a symmetric cut.
            cut = self.outside
            residual = np.bincount(self.rows[cut],weights=abs(values[cut]),minlength=n).max()
            rebuild = residual > 1e-10*max(1.,np.max(abs(values),initial=0.))
        if rebuild:
            threshold = 2**-42*max(1.,np.max(abs(values),initial=0.))/n
            mask = csr_matrix((np.abs(values)>threshold,cols,ptr),shape=(n,n),copy=True)
            mask.eliminate_zeros()
            groups = sectors(mask)
            self.packed = BlockSpectrum(groups)
            self.ids = group_ids(groups,n)
            self.outside = np.flatnonzero(self.ids[self.rows]!=self.ids[cols])
        return self.packed(a.toarray()),'build' if rebuild else 'guard',changed


def reference(s):
    ptr,ix,values = s['csr']
    a = csr_matrix((values,ix,ptr),shape=s['shape']).toarray()
    assert np.array_equal(a,a.T) or np.max(abs(a-a.T)) < 1e-12
    # Compare matrix elements against the independently stored Pauli expansion.
    plan = Layout(s)
    c = plan.coefficients(s)
    h = plan.scatter(plan.synthesize(c))
    matrix_error = float(abs(a-h).max())
    assert matrix_error<1e-10
    vals = np.sort(np.linalg.svd(a,compute_uv=False))
    groups = physical_groups(s['n'])
    hf = int(''.join(map(str,s['hf'])),2)
    ix = next(g for g in groups if hf in g)
    e = np.linalg.eigvalsh(a[np.ix_(ix,ix)])[0]
    return vals,matrix_error,float(abs(e-s['fci']))


def structural_audit(frames):
    details = []
    old = old_ids = blind = None
    projection,forms = Solver('projection'),Solver('forms')
    for s in frames:
        p = Layout(s)
        c = p.coefficients(s)
        mask = p.support(c)
        gs = sectors(mask)
        ids = group_ids(gs,p.size)
        if blind is None:
            blind = ids[:,None]!=ids
        physical = group_ids(physical_groups(s['n']),p.size)
        spin_parity = group_ids(spin_parity_groups(p),p.size)
        _,action,_ = projection.step(s)
        _,form_action,_ = forms.step(s)
        ratios = [float(v).as_integer_ratio() for v in c]
        den = max(d for _,d in ratios)
        numer = np.array([b*(den//d) for b,d in ratios],dtype=object)
        exact = p.scatter(p.synthesize(numer))
        assert np.array_equal(exact!=0,mask)
        cross = int(np.where(projection.cut,abs(exact),0).sum(axis=1).max())
        b,d = projection.bound.as_integer_ratio()
        assert cross*d<=b*den,(s['molecule'],s['distance'],cross/den,projection.bound)
        form_cross = int(np.where(forms.cut,abs(exact),0).sum(axis=1).max())
        b,d = forms.bound.as_integer_ratio()
        assert form_cross*d<=b*den,(s['molecule'],s['distance'],form_cross/den,forms.bound)
        physical_res = int(np.where(spin_parity[:,None]!=spin_parity,abs(exact),0).sum(axis=1).max())/den
        names = set(s['terms'])
        details.append(dict(distance=s['distance'],terms=len(c),sizes=sorted(map(len,gs)),
            changed=old_ids is not None and not np.array_equal(old_ids,ids),
            previousInvalid=old_ids is not None and bool(mask[old_ids[:,None]!=old_ids].any()),
            initialInvalid=bool(mask[blind].any()),
            physicalInvalid=bool(mask[physical[:,None]!=physical].any()),
            spinParityInvalid=bool(mask[spin_parity[:,None]!=spin_parity].any()),
            spinParityCount=len(np.unique(spin_parity)),spinParityFinest=np.array_equal(spin_parity,ids),
            spinParityLeak=physical_res,projectionBound=projection.bound,projectionRowSum=cross/den,
            projectionBlocks=len(projection.groups),projectionAction=action,
            formBound=forms.bound,formRowSum=form_cross/den,formBlocks=len(forms.groups),
            formAction=form_action,distinctForms=forms.cert.matrix.shape[0],cutEntries=forms.cert.entries,
            supportChanged=old is not None and names!=old))
        old,old_ids = names,ids
    return details


def trajectory(method,frames):
    first = perf_counter_ns()
    solver = CsrSolver() if method=='csr_guard' else Solver(method)
    vals,events,layouts,times = [],[],[],[]
    for s in frames:
        start = perf_counter_ns() if times else first
        v,event,changed = solver.step(s)
        times.append((perf_counter_ns()-start)/1e6)
        vals.append(v)
        events.append(event)
        layouts.append(changed)
    return vals,events,layouts,times


METHODS = ('whole','physics','spin_parity','csr_guard','float_rebuild','float_guard','float_packed',
           'exact_rebuild','exact_reuse','ties','ties_packed','projection','forms','blind')


def check_witness(s):
    solver = Solver('ties')
    # Audit a deliberately broken tie at one ULP and at a larger perturbation.
    solver.step(s)
    p,c = solver.plan,solver.plan.coefficients(s)
    if not matches(solver.cert,c):
        return None
    for k in solver.cert[1]:
        bad = c.copy()
        bad[k] = np.nextafter(bad[k],np.inf)
        if p.support(bad)[solver.cut].any():
            assert not matches(solver.cert,bad)
            rows = []
            for step in (bad[k]-c[k],0.01):
                terms = s['terms'].copy()
                terms[p.words[k]] += float(step*p.phase[k])
                v,event,_ = solver.step(dict(s,terms=terms))
                assert event=='build'
                other = Solver('exact_rebuild')
                truth = other.step(dict(s,terms=terms))[0]
                np.testing.assert_allclose(v,truth,rtol=1e-12,atol=1e-12)
                naive = Solver('blind')
                naive.step(s)
                blind = naive.step(dict(s,terms=terms))[0]
                approx = Solver('projection')
                approx.step(s)
                approxvals,decision,_ = approx.step(dict(s,terms=terms))
                forms = Solver('forms')
                forms.step(s)
                formvals,formdecision,_ = forms.step(dict(s,terms=terms))
                rows.append(dict(increment=float(step),event=event,blindMaxAbsError=float(abs(blind-truth).max()),
                                 projectionAction=decision,projectionBound=approx.bound,
                                 formAction=formdecision,formBound=forms.bound,
                                 formError=float(abs(formvals-truth).max()),
                                 projectionError=float(abs(approxvals-truth).max())))
                solver = Solver('ties')
                solver.step(s)
            return dict(word=p.words[k],controls=rows)
    return None


def main():
    path = HERE/'scan.json.gz'
    all_frames = json.loads(gzip.decompress(path.read_bytes()))
    order = random.Random(20261202)
    out = dict(dataSHA256=hashlib.sha256(path.read_bytes()).hexdigest(),rounds=9,seed=20261202,
               python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
               platform=platform.platform(),threads=1,streams={})
    for mol in dict.fromkeys(s['molecule'] for s in all_frames):
        frames = [s for s in all_frames if s['molecule']==mol]
        distances = [s['distance'] for s in frames]
        assert distances==sorted(set(distances)) and len({s['n'] for s in frames})==1
        refs,errors,fci = zip(*(reference(s) for s in frames))
        truth = np.array(refs)
        methods = list(METHODS)
        stats = {}
        for method in methods:
            vals,events,layouts,_ = trajectory(method,frames)
            err = np.max(abs(np.array(vals)-truth),axis=1)
            relative = float(np.max(err/np.maximum(1.,truth[:,-1])))
            if method!='blind':
                assert relative<1e-9,(mol,method,relative)
            stats[method] = dict(events=events,layoutBuilds=sum(layouts),maxAbsError=float(err.max()),
                                 relative=relative,roundMs=[])
        for _ in range(9):
            order.shuffle(methods)
            for method in methods:
                _,_,_,times = trajectory(method,frames)
                stats[method]['roundMs'].append(times)
        for v in stats.values():
            rounds = np.array(v['roundMs'])
            v.update(firstMs=median(rounds[:,0]),totalMs=median(rounds.sum(1)),
                     laterMs=median(rounds[:,1:].sum(1)),counts=dict(Counter(v['events'])))
        audit = structural_audit(frames)
        out['streams'][mol] = dict(points=audit,n=frames[0]['n'],referenceMatrixError=max(errors),
                    hfSectorFCIError=max(fci),methods=stats,negativeControl=check_witness(frames[0]))
        print(mol,len(frames),[(k,round(v['totalMs'],2),v['counts']) for k,v in stats.items()],flush=True)
    (HERE/'results.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
