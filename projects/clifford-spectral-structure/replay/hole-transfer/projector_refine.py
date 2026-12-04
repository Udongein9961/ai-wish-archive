"""Train a new endpoint Hermite model only on subintervals which still need a direct solve."""
from bisect import bisect_left
from fractions import Fraction as F
import numpy as np
from scipy.linalg.lapack import dsyevx
from projector_bernstein import RADIUS,bounds_on_mesh,floor_float
from projector_endpoint_batch import Batch,tiled
from projector_fast_audit import up
from projector_origin_bench import Lapack
from projector_response import orth_output,graph_model,CLUSTERS
from projector_two_sided import SPAN,build_moving,gauge_jet,hermite_matrix
from projector_gap_reuse import mesh


def fresh_bounds(h,v,intervals,nodes,slopes=None):
    """Endpoint min-max tests for arbitrary, possibly disjoint, training intervals."""
    times=sorted({t for lr in intervals for t in lr})
    index={t:i for i,t in enumerate(times)}
    left,right=np.array([[index[l],index[r]] for l,r in intervals]).T
    n=len(times)
    d=np.array([nodes[t][0] for t in times])
    u=Batch(np.stack([nodes[t][1] for t in times]))
    hs=tiled(h,n).plus(tiled(v,n).times(times))
    orth=u.T().mul(u).plus(tiled(np.eye(len(h)),n),-1).upper()
    assert max(orth)<1
    du=Batch(u.x*d[:,None,:],8*np.finfo(float).eps*u.mag*np.abs(d).max(axis=1))
    res=hs.mul(u).plus(du,-1).upper()
    err=[F(e)/(1-F(g)) for e,g in zip(res,orth,strict=True)]
    outer=[[{},{}] for _ in intervals]
    for j in (1,5):
        a,b=Batch(u.x[left,:,:j]),Batch(u.x[right,:,:j])
        leak=b.plus(a.mul(a.T().mul(b)),-1).upper()
        for i,pair in enumerate(outer):
            for side,k in enumerate((left[i],right[i])):
                angle=min(F(1),F(orth[k])+(F(leak[i]) if side else 0))
                pair[side][j]=F(d[k,j])-(F(d[k,j])-F(d[k,0]))*angle**2-err[k]
    q=Batch(u.x[left,:,:1])
    norm=q.T().mul(q)
    for side,ix in enumerate((left,right)):
        form=q.T().mul(Batch(hs.x[ix],hs.r[ix]).mul(q))
        for i,pair in enumerate(outer):
            num=F(form.x[i,0,0])+F(form.r[i])
            den=F(norm.x[i,0,0])+F(norm.r[i])*(1 if num<0 else -1)
            assert den>0
            pair[side][0]=num/den
    if slopes is None:
        return outer,()
    alternatives=[]
    for ix in (left,right):
        lines=[]
        for i,k in enumerate(ix):
            pair=[]
            for t in intervals[i]:
                dt=F(t)-F(times[k])
                a,b=slopes if dt>=0 else slopes[::-1]
                pair.append({0:F(d[k,0])+err[k]+b*dt,1:F(d[k,1])-err[k]+a*dt,
                             5:F(d[k,5])-err[k]+a*dt})
            lines.append(pair)
        alternatives.append(lines)
    return outer,alternatives


def velocity_slopes(v):
    off=abs(v).copy()
    np.fill_diagonal(off,0.)
    rad=off.sum(axis=1)
    pad=2**-38*(1+np.max(abs(np.diag(v))+rad))
    return F(float(min(np.diag(v)-rad)-pad)),F(float(max(np.diag(v)+rad)+pad))


def restrict(lr,outer,points):
    l,r=map(F,lr)
    pair=[]
    for t in points:
        alpha=(F(t)-l)/(r-l)
        pair.append({j:(1-alpha)*outer[0][j]+alpha*outer[1][j] for j in (0,1,5)})
    return pair


class JetCache:
    """Store each endpoint's four Taylor coefficients at one reference half-width."""
    def __init__(self,h,v,start):
        self.h,self.v=h,v
        self.width=SPAN/2**start
        self.shift=float(np.rint(np.mean(v.diagonal())))
        self.step=self.width*(v-self.shift*np.eye(len(h)))
        self.cache={}

    def build(self,l,r,nodes):
        mid,width=(l+r)*.5,(r-l)*.5
        reach=max(abs(F(t)-F(mid)) for t in (l,r))
        if reach>RADIUS*F(width):
            width=float(reach)
            if F(width)<reach:
                width=float(np.nextafter(width,np.inf))
        for t in (l,r):
            if t not in self.cache:
                d,u=nodes[t]
                slope=u.T@(self.step@u)
                self.cache[t]=[graph_model(d,u,slope,sl,3) for sl in CLUSTERS]
        left=nodes[l][1]
        a=dict(mid=mid,width=width,shift=self.shift,u=left)
        scale=width/self.width
        hc=self.h+mid*self.v
        step=scale*self.step
        models=[]
        for k,sl in enumerate(CLUSTERS):
            basis=left[:,sl]
            jets=[]
            for t in (l,r):
                model=self.cache[t][k]
                if model is None:
                    return a,None
                jet=gauge_jet(model[0],basis)
                if jet is None:
                    return a,None
                jets.extend(m*scale**j for j,m in enumerate(jet))
            y=list(np.einsum('ab,bij->aij',hermite_matrix(3),np.stack(jets)))
            lh,lv=basis.T@hc,basis.T@step
            b=[lh@y[0]]+[lh@y[j]+lv@y[j-1] for j in range(1,len(y))]+[lv@y[-1]]
            models.append((y,b))
        return a,models


class Refine:
    def __init__(self,h,v,o,start=6,levels=1,inherit=False,reuse=False,weyl=False,polish=False):
        self._initialize(h,v,o)
        for _ in self._train(h,v,start,levels,inherit,reuse,weyl,polish,()):
            pass

    def _initialize(self,h,v,o):
        self.direct=Lapack(h,v,o,dsyevx)
        self.o=o
        self.bank=[]
        self.stages=[]
        self.parts=4
        self.ends=[SPAN]
        self.lookup=[-1]
        self.route='direct'

    @classmethod
    def progressive(cls,h,v,o,stops=(2,4,18)):
        """Return a direct solver and an iterator. Each advance installs the next depth."""
        if not stops or min(stops)<0 or list(stops)!=sorted(set(stops)):
            raise ValueError('depths must be strictly increasing nonnegative integers')
        solver=cls.__new__(cls)
        solver._initialize(h,v,o)
        return solver,solver._train(h,v,4,stops[-1],False,True,True,True,stops)

    def _train(self,h,v,start,levels,inherit,reuse,weyl,polish,stops):
        nodes={}
        jets=JetCache(h,v,start) if reuse else None
        transforms={} if reuse else None
        slopes=velocity_slopes(v) if weyl else None
        pending=[(lr,None) for lr in mesh(-SPAN,SPAN,start)]
        routing=[(SPAN,-1)]
        for depth in range(levels+1):
            if not pending:
                break
            intervals=[lr for lr,_ in pending]
            before=len(nodes)
            for lr in intervals:
                for t in lr:
                    if t not in nodes:
                        nodes[t]=np.linalg.eigh(h+t*v)
            outer,alternatives=(([pair for _,pair in pending],()) if inherit and depth
                                else fresh_bounds(h,v,intervals,nodes,slopes))
            rows=[(jets.build(l,r,nodes) if reuse else build_moving(h,v,l,r,[nodes[l],nodes[r]],3))
                  for l,r in intervals]
            caps=bounds_on_mesh(h,v,[nodes[l] for l,_ in intervals],rows,4,outer,intervals,True,transforms,alternatives)
            ok=up(2*caps[:,:,0]+caps[:,:,1])<1e-6*(1-2**-38)
            polished=[]
            if polish and depth==levels:
                ids=np.flatnonzero(~ok.all(axis=1))
                if len(ids):
                    tighter=bounds_on_mesh(h,v,[nodes[intervals[i][0]] for i in ids],[rows[i] for i in ids],
                                           4,[outer[i] for i in ids],[intervals[i] for i in ids],False,transforms,
                                           [[line[i] for i in ids] for line in alternatives])
                    for i,c in zip(ids,tighter,strict=True):
                        mask=(~ok[i])&(up(2*c[:,0]+c[:,1])<1e-6*(1-2**-38))
                        caps[i,mask]=c[mask]
                        ok[i,mask]=True
                        polished.extend([int(i),int(j)] for j in np.flatnonzero(mask))
            # Build new segments only inside previous unproved segments.
            proposals=[]
            for i,((l,r),(a,m)) in enumerate(zip(intervals,rows,strict=True)):
                coeff=(tuple(np.column_stack(x) for x in zip(m[0][0],m[1][0],strict=True))
                       if ok[i].any() else None)
                idx=len(self.bank)
                self.bank.append((l,r,a,coeff,depth))
                x=[l,*[floor_float(F(a['mid'])+F(a['width'])*RADIUS*F(2*j-4,4)) for j in range(1,4)],r]
                proposals.extend((x[j],x[j+1],idx) for j in range(4) if ok[i,j])
            ends=[r for r,_ in routing]
            proposal_ends=[r for _,r,_ in proposals]
            merged=[]
            for t in sorted(set(ends)|{p for l,r,_ in proposals for p in (l,r) if p>-SPAN}):
                idx=routing[bisect_left(ends,t)][1]
                k=bisect_left(proposal_ends,t)
                if idx<0 and k<len(proposals) and proposals[k][0]<t:
                    idx=proposals[k][2]
                if merged and merged[-1][1]==idx:
                    merged[-1]=(t,idx)
                else:
                    merged.append((t,idx))
            routing=merged
            self.stages.append(dict(intervals=intervals,newNodes=len(nodes)-before,
                                    enabled=ok.tolist(),caps=caps.tolist()))
            if polish and depth==levels:
                self.stages[-1]['polished']=polished
            if depth in stops and depth<levels:
                self.ends=[r for r,_ in routing]
                self.lookup=[idx for _,idx in routing]
                yield depth
            pending=[]
            if depth<levels:
                holes=[(l,r) for l,(r,idx) in zip([-SPAN]+[t for t,_ in routing[:-1]],routing,strict=True) if idx<0]
                for lr,pair in zip(intervals,outer,strict=True):
                    mid=sum(lr)*.5
                    for child in ((lr[0],mid),(mid,lr[1])):
                        if any(max(child[0],l)<min(child[1],r) for l,r in holes):
                            pending.append((child,restrict(lr,pair,child) if inherit else None))
        self.ends=[r for r,_ in routing]
        self.lookup=[idx for _,idx in routing]
        if stops:
            yield len(self.stages)-1

    def values(self,t):
        idx=self.lookup[bisect_left(self.ends,t)]
        if idx<0:
            self.route='direct'
            return self.direct.values(t)
        _,_,a,coeff,depth=self.bank[idx]
        z=(t-a['mid'])/a['width']
        y=coeff[-1].copy()
        for term in reversed(coeff[:-1]):
            y*=z
            y+=term
        self.route='base' if not depth else 'refined'
        return orth_output(y[:,:1],y[:,1:],self.o)

    def certificate_record(self):
        return dict(stages=self.stages,ends=self.ends,lookup=self.lookup)

