"""Continuous-window weak-field screening and independent all-probe certificates."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"

from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from statistics import median
import json
import math
import platform
import runpy
import sys

import numpy as np
from probe_certificate import audit, hadamard

ROOT = Path(__file__).resolve().parent
previous = runpy.run_path(str(ROOT/'field-crossover.py'))
EPS = F(1,1000)
CUSHION = 0.0021


def graph(kind,n,seed):
    rng = np.random.default_rng(seed)
    if kind=='ladder':
        side=n//2
        pairs=[(0,side)]
        pairs += [(i,i+side) for i in range(1,side)]
        pairs += [(j+i,j+i+1) for j in [0,side] for i in range(side-1)]
    elif kind=='unplanted':
        while True:
            pairs=[(i,j) for i in range(n) for j in range(i+1,n) if rng.random()<0.43]
            if not pairs:
                continue
            seen={0}
            for _ in range(n):
                seen.update(i for e in pairs if seen.intersection(e) for i in e)
            if len(seen)==n:
                break
        rng.shuffle(pairs)
    else:
        pairs=[(0,1),(1,2),(2,3),(0,3)]
        pairs += [(int(rng.integers(i)),i) for i in range(4,n)]
        for i in range(n):
            for j in range(i+1,n):
                if (i,j) not in pairs and rng.random()<0.25:
                    pairs.append((i,j))
        if kind=='bridge':
            pairs=[(n-2,n-1)]+[(i,j) for i,j in pairs if j!=n-1]
    return [(a,b,int(rng.choice([-2,-1,1,2]))) for a,b in pairs]


def fixture(kind,n,seed,regime):
    edges=graph(kind,n,seed)
    rng=np.random.default_rng(seed+20000)
    weak=rng.choice([-2,-1,1,2],size=n)/32
    fields=weak.copy()
    if regime=='mixed':
        fields[seed%n]=1.
    if regime=='strong':
        fields=rng.choice([-.75,-.5,.5,.75],size=n)
    return edges,fields.tolist()


class FullSpectrum:
    """Global spin-flip sectors in the Z basis; cache each needed probe's spectral weights."""
    def __init__(self,n,edges,fields,times,x_basis=False):
        self.size=1<<n
        w=self.size//2
        self.idx=np.arange(w)
        z=[1-2*((self.idx>>i)&1) for i in range(n)]
        self.sectors=[]
        self.times=times
        self.weights={}
        self.kernels={}
        self.point_rows={}
        self.x_basis=x_basis
        self.unitaries=[]
        self.parity=np.array([i.bit_count()%2 for i in range(self.size)])
        for model in (1,-1):
            diag=sum((model if i==0 else 1)*v*z[a]*z[b] for i,(a,b,v) in enumerate(edges))
            for parity in (1,-1):
                if x_basis:
                    states=np.flatnonzero(self.parity==int(parity<0))
                    index=np.empty(self.size,dtype=int)
                    index[states]=self.idx
                    h=np.diag(sum(g*(1-2*((states>>i)&1)) for i,g in enumerate(fields)))
                    for j,(a,b,v) in enumerate(edges):
                        h[self.idx,index[states^(1<<a)^(1<<b)]]+=(model if j==0 else 1)*v
                else:
                    h=np.diag(diag.astype(float))
                    for i,g in enumerate(fields):
                        p=1<<i
                        flip=p if p<w else w-1
                        h[self.idx,self.idx^flip]+=g*(parity if p==w else 1)
                values,vectors=np.linalg.eigh(h)
                left,right=np.triu_indices(w)
                multiplicity=np.where(left==right,1.,2.)*model/self.size
                self.sectors.append((values[left]-values[right],vectors,left,right,multiplicity))
                if x_basis:
                    self.unitaries.append((states,values,vectors,model))
        self.gaps=np.concatenate([s[0] for s in self.sectors])

    def weight(self,mask):
        m=mask if mask<self.size//2 else mask^(self.size-1)
        if m not in self.weights:
            weights=[]
            for j,(_,v,left,right,mult) in enumerate(self.sectors):
                if self.x_basis:
                    signs=1-2*self.parity[self.unitaries[j][0]&m]
                    overlap=v.T @ (signs[:,None]*v)
                else:
                    overlap=v.T @ v[self.idx^m]
                weights.append(mult*overlap[left,right]**2)
            self.weights[m]=np.concatenate(weights)
        return self.weights[m]

    def points(self,mask,indices):
        missing=[i for i in indices if i not in self.point_rows]
        if missing:
            kernel=np.cos(np.outer(self.times[missing],self.gaps))
            self.point_rows.update(zip(missing,kernel))
        w=self.weight(mask)
        return np.array([self.point_rows[i] @ w for i in indices])

    def scores(self,masks,indices):
        key=tuple(indices)
        if key not in self.kernels:
            self.kernels[key]=np.cos(np.outer(self.times[indices],self.gaps))
        cols=[self.weight(mask) for mask in masks]
        return self.kernels[key] @ np.stack(cols,axis=1)


def batch_walsh(spectrum,times,masks):
    """All probes at once, via the displacement distribution in the X basis."""
    size=spectrum.size
    delta=np.zeros((len(times),size))
    for states,eig,v,model in spectrum.unitaries:
        displacements=(states[:,None]^states).ravel()
        for j,t in enumerate(times):
            # Real GEMM twice avoids converting an orthogonal matrix to complex.
            re=(v*np.cos(t*eig)) @ v.T
            im=(v*np.sin(t*eig)) @ v.T
            delta[j]+=model*np.bincount(displacements,weights=(re*re+im*im).ravel(),minlength=size)
    return hadamard(delta)[:,masks]/size


def proxy(n,edges,fields,times,masks,batch=False):
    # Budget one exact strong site; other fields are deleted and paid for in the bound.
    peak=int(np.argmax(np.abs(fields)))
    keep=[g if i==peak and abs(g)>=0.5 else 0. for i,g in enumerate(fields)]
    mass=sum((g-h)**2 for g,h in zip(fields,keep))
    flipped=[(a,b,w if i else -w) for i,(a,b,w) in enumerate(edges)]
    if batch:
        size=1<<n
        x=np.arange(size)
        energies=sum(w*(1-2*(((x>>a)^(x>>b))&1)) for a,b,w in edges)
        a,b,w=edges[0]
        flipped_energy=energies-2*w*(1-2*(((x>>a)^(x>>b))&1))
        t=times[:,None]
        power=np.zeros((len(times),size))
        for sign,energy in [(1,energies),(-1,flipped_energy)]:
            if any(keep):
                other=energy[x^(1<<peak)]
                center=(energy+other)/2
                h=(energy-other)/2
                r=np.hypot(h,keep[peak])
                phase=np.exp(-1j*t*center)
                sine=np.sin(t*r)/r
                a_diag=phase*(np.cos(t*r)-1j*h*sine)
                b_diag=-1j*phase*keep[peak]*sine
                power+=sign*abs(hadamard(b_diag))**2
            else:
                a_diag=np.exp(-1j*t*energy)
            power+=sign*abs(hadamard(a_diag))**2
        scores=hadamard(power)[:,masks]/size**2
    elif any(keep):
        closed=previous['independent_fields']
        scores=(closed(n,edges,keep,masks,times)-closed(n,flipped,keep,masks,times)).T
    else:
        size=1<<n
        x=np.arange(size)
        z=[1-2*((x>>i)&1) for i in range(n)]
        energy=sum(w*z[a]*z[b] for a,b,w in edges)
        a,b,w=edges[0]
        other=energy-2*w*z[a]*z[b]
        width=2*sum(abs(w) for _,_,w in edges)+1
        hist=[]
        for m in masks:
            first=np.bincount(abs(energy-energy[x^m]),minlength=width)
            second=np.bincount(abs(other-other[x^m]),minlength=width)
            hist.append(first-second)
        scores=np.cos(np.outer(times,np.arange(width))) @ np.array(hist).T/size
    return scores,mass


def strongest_sites(fields,budget):
    return sorted(sorted((i for i,g in enumerate(fields) if g),
                         key=lambda i:(-abs(fields[i]),i))[:budget])


def few_field_proxy(n,edges,fields,times,masks,sites,return_models=False,quotient=True):
    """Exact reduced-model correlations for all X probes, plus discarded field mass."""
    sites=list(sites)
    if len(set(sites))!=len(sites) or any(i<0 or i>=n for i in sites):
        raise ValueError("invalid set of retained sites")
    size=1<<n
    width=1<<len(sites)
    order=sites+[i for i in range(n) if i not in sites]
    packed=np.arange(size)
    physical=sum(((packed>>j)&1)<<i for j,i in enumerate(order))
    inverse=np.empty(size,dtype=int)
    inverse[physical]=packed
    probe_index=inverse[masks]
    representatives=size
    if quotient and width<size:
        # U commutes with the simultaneous flip of all spins. The XOR diagonals
        # are functions on a quotient of the Boolean group. Fix a spectator as
        # the upper packed bit; the rest of its coset is obtained by complement.
        representatives=size//2
        physical=physical[:representatives]
        probe_index=np.where(probe_index<representatives,probe_index,probe_index^(size-1))
    energy=sum(w*(1-2*(((physical>>a)^(physical>>b))&1)) for a,b,w in edges)
    a,b,w=edges[0]
    negative=energy-2*w*(1-2*(((physical>>a)^(physical>>b))&1))
    inside=np.arange(width)
    destination=inside[:,None]^inside
    transverse=np.zeros((width,width))
    for j,i in enumerate(sites):
        transverse[inside,inside^(1<<j)]=fields[i]
    models=[]
    for diagonal in (energy,negative):
        h=np.broadcast_to(transverse,(representatives//width,width,width)).copy()
        h[:,inside,inside]+=diagonal.reshape(-1,width)
        values,vectors=np.linalg.eigh(h)
        phases=np.exp(-1j*times[:,None,None]*values)
        evolution=(vectors[None,:,:,:]*phases[:,:,None,:]) @ vectors.swapaxes(1,2)
        # Axes are time, XOR displacement, spectator configuration, active state.
        diagonals=evolution[:,:,inside[None,:],destination].transpose(0,2,1,3)
        transformed=hadamard(diagonals.reshape(len(times),width,representatives))
        models.append((transformed.real**2+transformed.imag**2).sum(axis=1))
    mass=sum(g*g for i,g in enumerate(fields) if i not in sites)
    if return_models:
        return [hadamard(v)[:,probe_index]/representatives**2 for v in models]
    return hadamard(models[0]-models[1])[:,probe_index]/representatives**2,mass


def bridge(edges):
    a,b,_=edges[0]
    adj={}
    for i,j,_ in edges[1:]:
        adj.setdefault(i,[]).append(j)
        adj.setdefault(j,[]).append(i)
    seen={a}
    stack=[a]
    while stack:
        for node in adj.get(stack.pop(),[]):
            if node==b:
                return False
            if node not in seen:
                seen.add(node)
                stack.append(node)
    return True


def sign_symmetry(edges,n):
    if bridge(edges):
        return 'bridge'
    # H' = -Q H Q^*: each non-target ZZ needs one local X sign; the target needs zero.
    adj=[[] for _ in range(n)]
    for i,(a,b,_) in enumerate(edges):
        adj[a].append((b,int(i!=0)))
        adj[b].append((a,int(i!=0)))
    color={}
    for root in range(n):
        if root in color:
            continue
        color[root]=0
        stack=[root]
        while stack:
            a=stack.pop()
            for b,flip in adj[a]:
                value=color[a]^flip
                if b in color:
                    if color[b]!=value:
                        return None
                else:
                    color[b]=value
                    stack.append(b)
    return 'global_sign'


def shared_time_search(spectrum,times,masks,alpha,cuts,coarse,slack):
    """Refine competitive intervals in parallel, using the full Hamiltonians."""
    curves=abs(batch_walsh(spectrum,times[coarse],masks))*alpha
    t,i=np.unravel_index(curves.argmax(),curves.shape)
    best,at,chosen=float(curves[t,i]),int(coarse[t]),int(i)
    work=[(i,int(a),int(b),curves[j,i],curves[j+1,i]) for i in range(len(masks))
          for j,(a,b) in enumerate(zip(coarse,coarse[1:]))]
    while work:
        groups={}
        for i,a,b,left,right in work:
            if b-a>1 and max(left,right)+cuts[i]*alpha[i]*(times[b]-times[a])**2+1e-11>=best+slack:
                groups.setdefault(i,[]).append((a,b,left,right))
        work=[]
        if not groups:
            break
        # Avoid one weight-matrix construction per probe when many survive.
        indices=sorted({(a+b)//2 for group in groups.values() for a,b,_,_ in group})
        lookup={tick:j for j,tick in enumerate(indices)}
        table=abs(batch_walsh(spectrum,times[indices],masks))*alpha if len(groups)>=8 else None
        for i,intervals in groups.items():
            middle=[(a+b)//2 for a,b,_,_ in intervals]
            values=(abs(spectrum.points(masks[i],middle))*alpha[i] if table is None else
                    table[[lookup[t] for t in middle],i])
            for (a,b,left,right),m,v in zip(intervals,middle,values):
                if v>best:
                    best,at,chosen=float(v),int(m),i
                work.extend(((i,a,m,left,v),(i,m,b,v,right)))
    return dict(mask=masks[chosen],tick=at,count=len(times)-1,gap=best,dropped=[],cutoff=None)


def solve(kind,n,k,edges,fields,horizon):
    masks=[i for i in range(1,1<<n) if i.bit_count()<=k]
    alpha=np.array([0.96**(2*i.bit_count()) for i in masks])
    cuts=np.array([sum(w*w for a,b,w in edges if ((p>>a)^(p>>b))&1) for p in masks])
    target=float(horizon)
    needed=target*math.sqrt(max(cuts*alpha)/float(EPS)*1.03)
    count=2**max(4,math.ceil(math.log2(max(needed,1))))
    symmetry=sign_symmetry(edges,n)
    if symmetry:
        return dict(mask=masks[0],tick=0,gap=0.,count=count,dropped=[],cutoff=None,route=symmetry)
    if kind=='routed':
        largest=max(abs(g) for g in fields)
        omitted=sum(g*g for g in fields)-(largest**2 if largest>=0.5 else 0.)
        kind='walsh_adaptive' if 4*target**2*omitted>=2 else 'walsh_proxy'
    if kind in ('few_routed','few_uncompressed'):
        # Use the smallest retained set whose uniform gap error is affordable.
        # This policy only chooses the solver; every route keeps its own gap certificate.
        uncompressed=kind=='few_uncompressed'
        kind='walsh_adaptive'
        for budget in (1,2,3):
            sites=strongest_sites(fields,budget)
            if budget==1 and max(map(abs,fields))<0.5:
                sites=[]
            omitted=sum(g*g for i,g in enumerate(fields) if i not in sites)
            if 4*target**2*omitted<=0.125:
                kind='walsh_proxy' if budget==1 else f'few_{budget}'
                if uncompressed and budget>1:
                    kind+='_raw'
                break
    times=np.linspace(0.,target,count+1)
    ticks=np.arange(count+1)
    coarse=ticks[::count//16]
    all_ids=np.arange(len(masks))
    if kind in ('shared_grid','shared_tol'):
        spectrum=FullSpectrum(n,edges,fields,times,True)
        return shared_time_search(spectrum,times,masks,alpha,cuts,coarse,float(EPS)/3 if kind=='shared_tol' else 0.)
    spectrum=FullSpectrum(n,edges,fields,times,True) if kind.startswith(('walsh','few_')) else None
    def exact(ids,grid):
        nonlocal spectrum
        if spectrum is None:
            spectrum=FullSpectrum(n,edges,fields,times)
        return abs(spectrum.scores([masks[i] for i in ids],grid))*alpha[ids]
    def winner(values,ids):
        it,ix=np.unravel_index(values.argmax(),values.shape)
        return int(ids[ix]),int(it),float(values[it,ix])
    if kind in ('full','walsh'):
        vals=exact(all_ids,ticks) if kind=='full' else abs(batch_walsh(spectrum,times,masks))*alpha
        best,t,gap=winner(vals,all_ids)
        return dict(mask=masks[best],tick=t,gap=gap,count=count,dropped=[],cutoff=None)
    if kind in ('few_2','few_3','few_2_raw','few_3_raw'):
        sites=strongest_sites(fields,int(kind.split('_')[1]))
        curves,mass=few_field_proxy(n,edges,fields,times[coarse],masks,sites,quotient=not kind.endswith('_raw'))
        curves=abs(curves)*alpha
    elif kind in ('weak','weak_adaptive','walsh_proxy'):
        curves,mass=proxy(n,edges,fields,times[coarse],masks,batch=kind=='walsh_proxy')
        curves=abs(curves)*alpha
    elif kind in ('exact_coarse','adaptive'):
        curves=exact(all_ids,coarse)
        mass=0.
    elif kind=='walsh_adaptive':
        curves=abs(batch_walsh(spectrum,times[coarse],masks))*alpha
        mass=0.
    else:
        raise ValueError(kind)
    error=4*mass*np.outer(times[coarse]**2,alpha)
    upper=(curves+error).max(axis=0)+cuts*alpha*(target/16)**2
    seed=int(np.argmax((curves-error).max(axis=0)))
    def refine(i,floor):
        nonlocal spectrum
        if spectrum is None:
            spectrum=FullSpectrum(n,edges,fields,times)
        def points(indices):
            return abs(spectrum.points(masks[i],indices))*alpha[i]
        values=(curves[:,i] if kind in ('adaptive','walsh_adaptive') else points(coarse))
        k0=int(values.argmax())
        best,at=float(values[k0]),int(coarse[k0])
        work=list(zip(coarse[:-1],coarse[1:],values[:-1],values[1:]))
        while work:
            intervals=[(a,b,fa,fb) for a,b,fa,fb in work if b-a>1 and
                       max(fa,fb)+cuts[i]*alpha[i]*((b-a)*target/count)**2+1e-11>=max(best,floor)]
            mid=[(a+b)//2 for a,b,_,_ in intervals]
            work=[]
            for (a,b,fa,fb),m,fm in zip(intervals,mid,points(mid)):
                if fm>best:
                    best,at=float(fm),int(m)
                work.extend(((a,m,fa,fm),(m,b,fm,fb)))
        return i,at,best
    adaptive=kind in ('adaptive','weak_adaptive','walsh_adaptive','walsh_proxy') or kind.startswith('few_')
    start,t0,lower=refine(seed,0.) if adaptive else winner(exact([seed],ticks),[seed])
    dropped=upper+CUSHION<lower
    ids=all_ids[(~dropped)&(all_ids!=start)]
    best,t,gap=start,t0,lower
    if adaptive:
        for i in sorted(ids,key=lambda i:-upper[i]):
            rival,rt,rg=refine(i,gap)
            if rg>gap:
                best,t,gap=rival,rt,rg
    elif len(ids):
        rival,rt,rg=winner(exact(ids,ticks),ids)
        if rg>gap:
            best,t,gap=rival,rt,rg
    return dict(mask=masks[best],tick=t,gap=gap,count=count,
                dropped=[masks[i] for i in all_ids[dropped]],cutoff=[masks[seed],t0],route=kind)


def benchmark():
    rows=[]
    specs=[('ladder',6,1301),('ladder',6,1307),('ladder',8,1319),
           ('random',6,1801),('random',7,1811),('random',8,1823),('bridge',6,1831),
           ('unplanted',7,2707),('unplanted',7,2711),('unplanted',7,2729),
           ('unplanted',7,3001),('unplanted',7,3011),('unplanted',7,3019)]
    # Original holdouts all admit a sign gauge. Include a separate stratum:
    # first three consecutive-stream graphs passing only the topology test.
    extra=0
    seed=3020
    while extra<3:
        if sign_symmetry(graph('unplanted',7,seed),7) is None:
            specs.append(('unplanted',7,seed))
            extra+=1
        seed+=1
    for kind,n,seed in specs:
        for regime,horizon in [('weak',F(3,4)),('mixed',F(3,4)),('strong',F(1)),('mixed',F(1,4))]:
            if kind=='bridge' and (regime!='mixed' or horizon!=F(3,4)):
                continue
            k=3 if n>=7 else 2
            edges,fields=fixture(kind,n,seed,regime)
            methods=['full','walsh','exact_coarse','weak','adaptive','walsh_adaptive','weak_adaptive',
                     'walsh_proxy','routed']
            samples={m:[] for m in methods}
            results={}
            for rep in range(-1,5):
                j=(rep+1)%len(methods)
                for method in methods[j:]+methods[:j]:
                    t=perf_counter()
                    result=solve(method,n,k,edges,fields,horizon)
                    elapsed=(perf_counter()-t)*1000
                    if rep>=0:
                        samples[method].append(elapsed)
                    results[method]=result
            base=results['full']
            assert all(abs(z['gap']-base['gap'])<1e-10 for z in results.values())
            masks=[i for i in range(1,1<<n) if i.bit_count()<=k]
            chosen=results['routed']
            grid=np.linspace(0.,float(horizon),chosen['count']+1)
            direct,mass=proxy(n,edges,fields,grid[::chosen['count']//16],masks)
            batched,mass2=proxy(n,edges,fields,grid[::chosen['count']//16],masks,batch=True)
            proxy_error=float(np.max(abs(direct-batched)))
            assert mass==mass2 and proxy_error<1e-12
            audit_start=perf_counter()
            sampled=FullSpectrum(n,edges,fields,grid).scores(masks,np.arange(len(grid)))
            cert=audit(n,edges,fields,horizon,chosen['count'],masks,chosen['mask'],chosen['tick'],
                       results,EPS,sampled)
            audit_ms=(perf_counter()-audit_start)*1000
            # The independent per-candidate integer intervals enclose every full-model grid winner.
            for v in results.values():
                b=next(row for row in cert['bounds'] if row[0]==v['mask'])
                assert b[1]/cert['units']-1e-10 <= v['gap'] <= b[2]/cert['units']+1e-10
            rows.append(dict(graph=kind,n=n,k=k,seed=seed,regime=regime,T=str(horizon),
                             final_holdout=seed>=3000,stratified_holdout=seed>=3020,proxyDifference=proxy_error,
                             auditMs=audit_ms,
                             edges=edges,fields=fields,masks=len(masks),methods=results,certificate=cert,
                             ms=samples,medians={key:median(v) for key,v in samples.items()}))
            print(kind,n,seed,regime,str(horizon),len(chosen['dropped']),flush=True)
    for row in rows:
        refine_ambiguity(row)
    return dict(eps=float(EPS),cushion=CUSHION,cpu=platform.processor(),python=platform.python_version(),
                numpy=np.__version__,rows=rows)


def refine_ambiguity(row):
    chosen=row['methods']['routed']
    if row['certificate']['unique'] or chosen['route'] in ('bridge','global_sign'):
        return
    n=row['n']
    masks=[m for m in range(1,1<<n) if m.bit_count()<=row['k']]
    count=4*chosen['count']
    start=perf_counter()
    finer=audit(n,row['edges'],row['fields'],F(row['T']),count,masks,chosen['mask'],None,{},EPS)
    row['refined']={'count':count,'certificate':finer,'ms':(perf_counter()-start)*1000}


def verify_stored(path,save_costs=False):
    data=json.loads(path.read_text(encoding='utf8'))
    rows=data['rows']
    for row in rows:
        n,k,edges,fields=row['n'],row['k'],row['edges'],row['fields']
        horizon=F(row['T'])
        stored=row['methods']
        winner=stored['routed']
        count=winner['count']
        masks=[m for m in range(1,1<<n) if m.bit_count()<=k]
        repeated=solve('routed',n,k,edges,fields,horizon)
        assert abs(repeated['gap']-winner['gap'])<1e-10
        grid=np.linspace(0.,float(horizon),count+1)
        start=perf_counter()
        spectrum=FullSpectrum(n,edges,fields,grid)
        checked=audit(n,edges,fields,horizon,count,masks,winner['mask'],winner['tick'],
                      {**stored,'repeat':repeated},EPS,spectrum.scores(masks,np.arange(count+1)))
        row['auditMs']=(perf_counter()-start)*1000
        for field in ('bounds','achieved','globalUpper','unique','taylorDegree','gridCorrelationErrorUpper'):
            assert checked[field]==row['certificate'][field],(row['seed'],row['regime'],field)
        for key,value in row['certificate']['pruneMargins'].items():
            assert value==checked['pruneMargins'][key]
        if 'refined' in row:
            original=row.pop('refined')
            refine_ambiguity(row)
            assert original['count']==row['refined']['count'] and original['certificate']==row['refined']['certificate']
    if save_costs:
        tmp=path.with_suffix('.json.tmp')
        tmp.write_text(json.dumps(data,indent=2),encoding='utf8')
        tmp.replace(path)
    print(f"{len(rows)} stored runs verified against the exact fixed-point envelopes.")


if __name__=='__main__':
    default=ROOT/'probe-screening-results.json'
    if sys.argv[1:2] in (['--verify'],['--time-audit']):
        verify_stored(Path(sys.argv[2]) if len(sys.argv)>2 else default,sys.argv[1]=='--time-audit')
    else:
        output=benchmark()
        path=Path(sys.argv[1]) if len(sys.argv)>1 else default
        path.write_text(json.dumps(output,indent=2),encoding='utf8')
