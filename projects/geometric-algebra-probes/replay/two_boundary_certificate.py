"""Core-only continuous-time certificates for two frozen Ising boundary spins."""
from collections import deque
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, factorial, isqrt, lcm

import numpy as np

from local_field_certificate import UNITS


def _bridges_between(adj,start,end):
    """Iterative DFS low links; retain only interior bridges separating the two terminals."""
    depth={start:0}
    low=depth.copy()
    parent={start:None}
    stack=[(start,iter(adj.get(start,())))]
    while stack:
        v,it=stack[-1]
        w=next(it,None)
        if w is None:
            stack.pop()
            u=parent[v]
            if u is not None:
                low[u]=min(low[u],low[v])
        elif w not in depth:
            parent[w]=v
            depth[w]=low[w]=len(depth)
            stack.append((w,iter(adj[w])))
        elif w!=parent[v]:
            low[v]=min(low[v],depth[w])
    result=[]
    v=end
    while v in parent and parent[v] is not None:
        u=parent[v]
        if low[v]>depth[u] and u!=start and v!=end:
            result.append(abs(adj[u][v]))
        v=u
    return sorted(result)


def prepare(n, edges, fields, private, boundary, k):
    private, boundary=tuple(private),tuple(boundary)
    layout=private+boundary
    if len(boundary)!=2 or len(set(layout))!=len(layout) or any(not 0<=v<n for v in layout):
        raise ValueError("invalid private or boundary sites")
    if not 1<=k<=n or len(fields)!=n or not edges or any(fields[v] for v in boundary):
        raise ValueError("need a probe budget, a target edge and two frozen boundary spins")
    index={v:i for i,v in enumerate(layout)}
    if not all(v in index for v in edges[0][:2]):
        raise ValueError("target must be on the core side")
    inner=[]
    adj={}
    weights=[[],[]]
    pairs=set()
    for a,b,w in edges:
        pair=tuple(sorted((a,b)))
        if pair in pairs or a==b or not 0<=min(a,b)<=max(a,b)<n or not w:
            raise ValueError("need a simple graph with nonzero edge weights")
        pairs.add(pair)
        if a in index and b in index:
            inner.append((index[a],index[b],F(w)))
        else:
            for v in (a,b):
                if v in index and v not in boundary:
                    raise ValueError("private spins must be separated from the exterior")
                if v in boundary:
                    weights[boundary.index(v)].append(abs(F(w)))
            adj.setdefault(a,{})[b]=F(w)
            adj.setdefault(b,{})[a]=F(w)
    distances={(boundary[0],0):0}
    queue=deque(distances)
    while queue:
        x,parity=queue.popleft()
        for y in adj.get(x,()):
            key=(y,1-parity)
            if key not in distances:
                distances[key]=distances[x,parity]+1
                queue.append(key)
    return dict(n=n,k=k,layout=layout,m=len(private),edges=inner,fields=[F(fields[v]) for v in private],
                external=n-len(layout),static=all(not g for v,g in enumerate(fields) if v not in index),
                parityDistances=[distances.get((boundary[1],j)) for j in range(2)],
                bridges=_bridges_between(adj,*boundary),contact=[sum(ws,F(0)) for ws in weights],
                squares=[sum((w*w for w in ws),F(0)) for ws in weights])


def _model_moments(diag,flips,selected,b,degree):
    """Tr(P (H_s · - · H_(s xor b))^j(P)) for both relative boundary signs."""
    d=diag.shape[1]
    ids=np.arange(d)
    probe=np.eye(d,dtype=object)[ids[None,:]^np.asarray(selected)[:,None]]
    out=[]
    for s in (0,1):
        difference=diag[s,:,None]-diag[s^b]
        state=probe.copy()
        row=[]
        for j in range(degree+1):
            row.append(state[np.arange(len(selected))[:,None],ids[None,:],
                             ids[None,:]^np.asarray(selected)[:,None]].sum(axis=1))
            if j<degree:
                following=difference*state
                for flip,g in flips:
                    following+=g*(state[:,flip,:]-state[:,:,flip])
                state=following
        out.append(np.array(row,dtype=object).T)
    return out


def _integer_blocks(model,gap):
    m=model['m']
    d=1<<m
    edges,g=model['edges'],model['fields']
    den=lcm(*(v.denominator for v in g),*(w.denominator for _,_,w in edges))
    states=np.arange(d)
    z=[(1-2*((states>>j)&1)).astype(object) for j in range(m)]
    flips=[(states^(1<<j),int(v*den)) for j,v in enumerate(g) if v]
    models=[]
    for sign in ((1,-1) if gap else (1,)):
        diag=[]
        for s in range(4):
            spins=z+[1-2*(s&1),1-2*((s>>1)&1)]
            diag.append(sum((int(w*den)*(sign if i==0 else 1))*spins[a]*spins[b]
                            for i,(a,b,w) in enumerate(edges))+np.zeros(d,dtype=object))
        models.append(np.asarray(diag,dtype=object))
    return den,models,flips


def _channels(models,flips,qs,b,degree):
    x,y=_model_moments(models[0],flips,qs,b,degree)
    if len(models)==2:
        u,v=_model_moments(models[1],flips,qs,b,degree)
        x,y=x-u,y-v
    return x+y,x-y


def core_controls(model,horizon,pieces=32,*,gap=True):
    """Bernstein controls of the conditional mean and contrast, for a gap or one model."""
    t=F(horizon)
    if t<0 or pieces<1 or pieces&(pieces-1):
        raise ValueError("use a nonnegative window and a power-of-two subdivision")
    m=model['m']
    d=1<<m
    den,models,flips=_integer_blocks(model,gap)
    mass=sum(abs(w) for _,_,w in model['edges'])+sum(map(abs,model['fields']))
    arg=2*mass*t
    degree=1
    variation=2 if gap else 1
    while variation*arg**(degree+1)/factorial(degree+1)>F(1,UNITS):
        degree+=1
    # Degree-D Bernstein coefficients of t^j/j! include (D-j)!/D! times binom(i,j).
    common=2*d*factorial(degree)*(den*t.denominator)**degree
    coefficients=[(-1)**(j//2)*factorial(degree-j)*t.numerator**j*
                  (den*t.denominator)**(degree-j)*UNITS for j in range(degree+1)]
    transform=np.array([[comb(i,j)*coefficients[j] if j<=i else 0 for j in range(degree+1)]
                        for i in range(degree+1)],dtype=object)
    masks=[]
    controls=[]
    zero=[]
    for b in range(4):
        budget=model['k']-b.bit_count()
        if budget<0:
            continue
        qs=[sum(1<<j for j in sites) for size in range(min(m,budget)+1)
            for sites in combinations(range(m),size)]
        mean,contrast=_channels(models,flips,qs,b,degree)
        assert not mean[:,1::2].any()
        parity=b.bit_count()%2
        assert not contrast[:,1-parity::2].any()
        curves=np.stack((mean,contrast),axis=1)@transform.T
        # Each channel contains at most four d^2 distinct real frequencies.
        zero.extend((~np.stack((mean,contrast),axis=1).astype(bool).any(axis=-1)) &
                    (degree+1>=2*variation*d*d))
        centers=(curves+common//2)//common
        masks.extend(q|(b<<m) for q in qs)
        controls.extend(centers)
    cells=np.array(controls,dtype=object)[None,...]
    if np.max(abs(cells))<2**61:
        cells=cells.astype(np.int64)
    radius=2  # Taylor tail <= one unit, plus initial control rounding <= half a unit
    while len(cells)<pieces:
        split=np.empty((2*len(cells),*cells.shape[1:]),dtype=cells.dtype)
        level=cells
        for j in range(degree+1):
            split[::2,...,j]=level[...,0]
            split[1::2,...,degree-j]=level[...,-1]
            if j<degree:
                level=(level[...,:-1]+level[...,1:])//2
        cells=split
        radius+=degree
    return masks,cells,radius,degree,np.array(zero)


def _kappa(model,t,b,exterior_budget,mode):
    if mode=='unrestricted':
        return F(1)
    a,c=model['contact']
    distances=model['parityDistances']
    if distances==[None,None]:
        return F(0)
    mixing=min(1,2*t*a)*min(1,2*t*c)
    if mode=='geometry':
        path=distances[b.bit_count()%2]
        # No walk of this parity: the terminal component is bipartite. Its sublattice
        # Pauli conjugation reverses time and forces the relevant contrast to vanish.
        # Disconnected components not touching either terminal have real autocorrelations.
        if path is None or (model['static'] and path>2*exterior_budget+b.bit_count()):
            return F(0)
        for w in model['bridges']:
            if 2*t*w>=1:
                break
            mixing*=2*t*w
            if 0<mixing<=F(1,UNITS):
                return F(1,UNITS)
    return mixing


def _support(a,b,odd,kappa):
    if not odd:
        return a+ceil(kappa*max(0,b-a))
    squared=a*a+b*b
    root=isqrt(squared)
    return min(root+(root*root<squared),a+ceil(kappa*b))


def rank(model,horizon,polynomials,mode='geometry'):
    """Group all feasible probes by core projection and existence of an exterior flip."""
    if mode not in ('geometry','contacts','unrestricted'):
        raise ValueError("unknown exterior bound")
    masks,cells,rad,degree,zero=polynomials
    t=F(horizon)
    pieces=len(cells)
    caps=abs(cells).max(axis=-1)
    nodes=np.concatenate((cells[...,0],cells[-1:,...,-1]),axis=0)
    rows=[]
    for col,q in enumerate(masks):
        b=q>>model['m']
        physical=sum(1<<v for j,v in enumerate(model['layout']) if (q>>j)&1)
        left=model['k']-q.bit_count()
        for extra in (False,True):
            if (not q and not extra) or (extra and not min(left,model['external'])):
                continue
            count_flips=min(left,model['external']) if extra else 0
            alpha=F(24,25)**(2*(q.bit_count()+extra))
            hit=sum((v for j,v in enumerate(model['squares']) if (b>>j)&1),F(0))
            exact=not extra and not b
            upper=lower=best_tick=0
            if q:
                ra,rd=(0 if flag else rad for flag in zero[col])
                for i in range(pieces):
                    stop=t*(i+1)/pieces
                    mix=_kappa(model,stop,b,count_flips,mode)
                    a,d=int(caps[i,col,0])+ra,int(caps[i,col,1])+rd
                    upper=max(upper,a if exact else _support(a,d,b.bit_count()%2,mix))
                if not extra and (exact or mode!='unrestricted'):
                    for i in range(pieces+1):
                        at=t*i/pieces
                        mix=_kappa(model,at,b,0,mode)
                        a,d=map(lambda x:abs(int(x)),nodes[i,col])
                        loss=0 if exact else 2*at*at*hit
                        # R is exactly one at b=0 for a pure core probe.
                        witness=max(0,1-loss)*max(0,a-ra)-(0 if exact else mix*(d+rd))
                        if witness>lower:
                            lower,best_tick=witness,i
            rows.append(dict(mask=physical,extra=extra,lower=int(alpha*lower),
                             upper=ceil(alpha*min(2*UNITS,upper)),tick=best_tick))
    leader=max((r for r in rows if not r['extra']),key=lambda x:x['lower'])
    alive=[(r['mask'],r['extra']) for r in rows if r['upper']>=leader['lower']]
    others=max((r['upper'] for r in rows if r is not leader),default=0)
    return dict(lower=leader['lower'],upper=max(r['upper'] for r in rows),witness=leader['mask'],
                tick=leader['tick'],pieces=pieces,degree=degree,otherUpper=others,
                unique=leader['mask'] if leader['lower']>others and not leader['extra'] else None,
                survivors=alive,rows=rows)


def _cell_stats(poly):
    masks,cells,rad,degree,zeros=poly
    result={}
    for col,q in enumerate(masks):
        c=cells[:,col].astype(object)
        scale_error=np.array([0 if z else rad for z in zeros[col]],dtype=object)
        first=degree*abs(np.diff(c,axis=-1)).max(axis=-1)
        second=(degree*(degree-1)*abs(np.diff(c,n=2,axis=-1)).max(axis=-1)
                if degree>=2 else np.zeros_like(first))
        result[q]=(c.min(axis=-1)-scale_error,c.max(axis=-1)+scale_error,
                   abs(c).max(axis=-1),first,second,c[...,0],c[...,-1],scale_error)
    return result


def _exterior_model(n,edges,fields,private,boundary,k):
    left=set(private)|set(boundary)
    exterior=[v for v in range(n) if v not in left]
    idx={v:j for j,v in enumerate(exterior+list(boundary))}
    right=[(idx[a],idx[b],F(w)) for a,b,w in edges if a not in left or b not in left]
    return exterior,dict(m=len(exterior),edges=right,fields=[F(fields[v]) for v in exterior],k=k)


def refine(n,edges,fields,private,boundary,k,horizon,core_poly):
    """Use the actual exterior conditional amplitudes when its private space is affordable."""
    m=len(private)
    exterior,bath=_exterior_model(n,edges,fields,private,boundary,k)
    if any(fields[v] for v in boundary) or not exterior or len(core_poly[1])==0:
        raise ValueError("need a nonempty exterior, core controls and frozen boundary sites")
    pieces=len(core_poly[1])
    bath_poly=core_controls(bath,horizon,pieces,gap=False)
    lhs,rhs=_cell_stats(core_poly),_cell_stats(bath_poly)
    rows=[]
    for p,L in lhs.items():
        b=p>>m
        sign=np.array([1,(-1)**b.bit_count()],dtype=object)
        for q,R in rhs.items():
            h=q% (1<<len(exterior))
            if q>>len(exterior)!=b or not (0<p.bit_count()+h.bit_count()<=k):
                continue
            lo,hi,mag,first,second,start,end,eps=L
            rl,rh,rmag,rfirst,rsecond,rstart,rend,reps=R
            # Range product with sign: valid even if a factor crosses zero on the cell.
            corners=[a*c*sign for a in (lo,hi) for c in (rl,rh)]
            hull=np.maximum(abs(np.minimum.reduce(corners).sum(axis=1)),
                            abs(np.maximum.reduce(corners).sum(axis=1)))
            # A second bound preserves cancellation in the signed sum at each endpoint.
            err=(mag*reps+rmag*eps+eps*reps).sum(axis=1)
            curvature=(second*rmag+2*first*rfirst+mag*rsecond).sum(axis=1)
            at0=abs((sign*start*rstart).sum(axis=1))
            at1=abs((sign*end*rend).sum(axis=1))
            cap=np.minimum(hull,np.maximum(at0,at1)+err+(curvature+7)//8)
            samples=np.concatenate((at0-err,[at1[-1]-err[-1]]))
            tick=int(samples.argmax())
            physical=sum(1<<v for j,v in enumerate(list(private)+list(boundary)) if (p>>j)&1)
            physical+=sum(1<<v for j,v in enumerate(exterior) if (h>>j)&1)
            alpha=F(24,25)**(2*physical.bit_count())
            rows.append([physical,int(alpha*max(0,int(samples[tick]))/UNITS),
                         min(ceil(alpha*int(cap.max())/UNITS),ceil(2*alpha*UNITS)),tick])
    lower=max(r[1] for r in rows)
    upper=max(r[2] for r in rows)
    survivors=sorted(r[0] for r in rows if r[2]>=lower)
    return dict(lower=lower,upper=upper,survivors=survivors,rows=rows,
                leftDimension=1<<m,rightDimension=1<<len(exterior))


def prove_tie(n,edges,fields,private,boundary,k,p,q):
    """Sufficient all-time F(p)=+/-F(q) proof by finite-frequency identities on both sides."""
    def projection(mask,sites):
        return sum(((mask>>v)&1)<<j for j,v in enumerate(sites))
    b,c=projection(p,boundary),projection(q,boundary)
    if b.bit_count()%2!=c.bit_count()%2 or p.bit_count()!=q.bit_count():
        return None
    model=prepare(n,edges,fields,private,boundary,k)
    ext,bath=_exterior_model(n,edges,fields,private,boundary,k)
    tables=[]
    for side,sites,is_gap in [(model,private,True),(bath,ext,False)]:
        _,blocks,flips=_integer_blocks(side,is_gap)
        # At most 2 boundary classes x number of signs x d^2 frequencies in each channel.
        degree=4*len(blocks)*(1<<len(sites))**2-1
        tables.append([_channels(blocks,flips,[projection(mask,sites)],border,degree)
                       for mask,border in [(p,b),(q,c)]])
    possible={-1,1}
    for ch in (0,1):
        L,M=tables[0][0][ch],tables[0][1][ch]
        R,S=tables[1][0][ch],tables[1][1][ch]
        if (not L.any() or not R.any()) and (not M.any() or not S.any()):
            continue
        possible&={s*t for s in (-1,1) for t in (-1,1)
                   if np.array_equal(L,s*M) and np.array_equal(R,t*S)}
    return max(possible) if possible else None
