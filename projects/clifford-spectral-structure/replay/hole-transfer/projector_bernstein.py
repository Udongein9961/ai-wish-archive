"""Bernstein residual enclosures on a fixed Hermite model, with no new training nodes."""
from bisect import bisect_left
from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.linalg.lapack import dsyevx
from projector_angle_certificate import outer_bounds
from projector_endpoint_batch import Batch,tiled
from projector_fast_audit import Ball,residual_coefficients,UNIT,up
from projector_gap_reuse import PAD
from projector_origin_bench import Lapack
from projector_response import orth_output
from projector_two_sided import INTERVALS,ENDS,CLUSTERS,build_moving

RADIUS=1+PAD


def weights(degree,pieces):
    """Exact blossom of x^j at i right endpoints and d-i left endpoints."""
    result=[]
    scales=[(RADIUS/pieces)**j/F(comb(degree,j)) for j in range(degree+1)]
    for cell in range(pieces):
        left=2*cell-pieces
        right=left+2
        for i in range(degree+1):
            row=[]
            for j in range(degree+1):
                val=sum(comb(i,k)*comb(degree-i,j-k)*right**k*left**(j-k)
                        for k in range(max(0,j-degree+i),min(i,j)+1))
                row.append(float(val*scales[j]))
            result.append(row)
    return np.array(result)


def controls(coeff,transform,pieces):
    """Convert each independent matrix ball polynomial to Bernstein control balls."""
    count=len(coeff[0].x)
    shape=coeff[0].x.shape[1:]
    x=np.stack([q.x.reshape(count,-1) for q in coeff],axis=1)
    r=np.stack([q.r for q in coeff],axis=1)
    mag=np.stack([q.mag for q in coeff],axis=1)
    center=transform@x
    # Dot products of length <=16, including rounding the exact transformation weights.
    err=up((r+8*(len(coeff)+2)*UNIT*(mag+r))@abs(transform).T)
    return (center.reshape(count,pieces,len(coeff),*shape),
            err.reshape(count,pieces,len(coeff)))


def floor_float(x):
    y=float(x)
    return float(np.nextafter(y,-np.inf)) if F(y)>x else y


def fast_residual(h,v,ys,bs):
    """Compute each residual coefficient once and bound aggregate product roundoff."""
    result=[]
    for k in range(len(ys)+len(bs)-1):
        value=np.zeros_like(ys[0].x)
        scale=np.zeros(len(value))
        uncertainty=np.zeros(len(value))
        if k<len(ys):
            value=h.x@ys[k].x
            scale+=h.mag*ys[k].mag
            uncertainty+=h.r*ys[k].mag
        if 0<k<=len(ys):
            value=value+v.x@ys[k-1].x
            scale+=v.mag*ys[k-1].mag
            uncertainty+=v.r*ys[k-1].mag
        for j in range(max(0,k-len(bs)+1),min(k+1,len(ys))):
            b=bs[k-j]
            value-=ys[j].x@b.x
            scale+=ys[j].mag*b.mag
        result.append(Batch(value,up(uncertainty+8*(h.x.shape[1]+len(bs)+3)*UNIT*scale)))
    return result


def bounds_on_mesh(h,v,training,rows,parts,outer,intervals,fast,transforms=None,extra_outer=()):
    count=len(rows)
    valid=[i for i,(_,m) in enumerate(rows) if m is not None]
    caps=np.ones((count,parts,2))
    if not valid:
        return caps
    anchors,models=zip(*(rows[i] for i in valid),strict=True)
    n=len(valid)
    mids,widths,shifts=(np.array([a[k] for a in anchors]) for k in ('mid','width','shift'))
    hv=tiled(v,n)
    hc=tiled(h,n).plus(hv.times(mids))
    step=hv.plus(tiled(np.eye(len(h)),n).times(shifts),-1).times(widths)
    if transforms is None:
        transforms={}
    # Interpolate the proven affine outer lines, including the scalar energy shift.
    edge_sets=[]
    for candidate in (outer,*extra_outer):
        edges=np.empty((n,2,3))
        for j,i in enumerate(valid):
            lo,hi=map(F,intervals[i])
            mid,width,shift=map(F,(mids[j],widths[j],shifts[j]))
            assert max(abs(lo-mid),abs(hi-mid))/width<=RADIUS
            for side,z in enumerate((-RADIUS,RADIUS)):
                dx=z*width
                u=(mid+dx-lo)/(hi-lo)
                for k,idx in enumerate((0,1,5)):
                    edges[j,side,k]=float((1-u)*candidate[i][0][idx]+u*candidate[i][1][idx]-dx*shift)
        edge_sets.append(edges)
    for band,sl in enumerate(CLUSTERS):
        ys,bs=[[Batch(np.stack(x)) for x in zip(*(m[band][part] for m in models),strict=True)] for part in (0,1)]
        residual=(fast_residual(hc,step,ys,bs) if fast else
                  list(residual_coefficients(hc,step,ys,bs,Batch(np.zeros_like(ys[0].x)),
                                             Batch.mul,Batch.plus,lambda a,b:a.plus(b,-1))))
        for length in (len(bs),len(residual)):
            if (length,parts) not in transforms:
                transforms[length,parts]=weights(length-1,parts)
        ball,err=controls(residual,transforms[len(residual),parts],parts)
        num=up(np.sqrt(np.sum(ball**2,axis=(-1,-2)))+err).max(axis=2)
        # The left gauge L^T Y stays close to I even if Y moves far from its center.
        left=Batch(np.stack([training[i][1][:,sl] for i in valid]))
        eye=tiled(np.eye(sl.stop-sl.start),n)
        gram=left.T().mul(left).plus(eye,-1).upper()
        defects=[left.T().mul(y) for y in ys]
        defects[0]=defects[0].plus(eye,-1)
        defect=up(sum(float(RADIUS**j)*a.upper() for j,a in enumerate(defects)))
        floor=(1-defect)/(1+gram)
        floor=floor-2**-38*(1+abs(floor))
        b,err=controls(bs,transforms[len(bs),parts],parts)
        sym=(b+b.swapaxes(-1,-2))*.5
        diag=sym.diagonal(axis1=-1,axis2=-2)
        # Gershgorin bounds on the symmetric part; any skew part drops out of y^T B y.
        off=sym.copy()
        ids=np.arange(sl.stop-sl.start)
        off[...,ids,ids]=0.
        radii=np.sum(abs(off),axis=-1)
        high=(diag+radii).max(axis=-1)+err
        low=(diag-radii).min(axis=-1)-err
        deg=len(bs)-1
        u=(np.arange(parts)[:,None]+np.arange(deg+1)/deg)/parts
        lower,upper=[],[]
        for edges in edge_sets:
            fence=edges[:,0,None,None,:]+u[None,:,:,None]*(edges[:,1]-edges[:,0])[:,None,None,:]
            # Each line must bound the whole cell before choosing between candidates.
            pad=2**-36*(1+np.max(abs(edges),axis=(1,2))[:,None,None]+np.max(abs(b),axis=(-1,-2))+err)
            lower.append((fence[...,band+1]-high-pad).min(axis=2))
            if sl.start:
                upper.append((low-fence[...,0]-pad).min(axis=2))
        gap=np.maximum.reduce(lower)
        if sl.start:
            gap=np.minimum(gap,np.maximum.reduce(upper))
        good=(gap>0)&(floor[:,None]>0)
        val=np.ones((n,parts))
        np.divide(num,gap*floor[:,None],out=val,where=good)
        caps[valid,:,band]=up(val)
    return caps


def root_outer(h,v,edges,training):
    left=training[0][1]
    q=Ball(left[:,:1])
    norm=q.T().mul(q)
    pair=[]
    for t,(d,u) in zip(edges,training,strict=True):
        mat=Ball(h).plus(Ball(v).times(t))
        basis=Ball(u)
        orth=basis.T().mul(basis).plus(Ball(np.eye(len(h))),-1).upper()
        assert orth<1
        err=mat.mul(basis).plus(basis.mul(Ball(np.diag(d))),-1).upper()/(1-orth)
        form=q.T().mul(mat.mul(q))
        num=F(form.x.item())+F(form.r)
        den=F(norm.x.item())+(F(norm.r) if num<0 else -F(norm.r))
        assert den>0
        out={0:num/den}
        for j in (1,5):
            a,b=Ball(left[:,:j]),Ball(u[:,:j])
            leak=b.plus(a.mul(a.T().mul(b)),-1).upper()
            angle=min(F(1),leak+orth)
            out[j]=F(d[j])-(F(d[j])-F(d[0]))*angle**2-err
        pair.append(out)
    return [pair]


class Bernstein:
    def __init__(self,h,v,o,parts=4,fast=False,coarse=False):
        self.direct=Lapack(h,v,o,dsyevx)
        self.o=o
        cache={}
        self.stages=[]
        root=[(INTERVALS[0][0],ENDS[-1])]
        for intervals in ([root,INTERVALS] if coarse else [INTERVALS]):
            edges=[intervals[0][0],*[r for _,r in intervals]]
            for t in edges:
                if t not in cache:
                    cache[t]=np.linalg.eigh(h+t*v)
            training=[cache[t] for t in edges]
            self.rows=[build_moving(h,v,l,r,training[i:i+2],3) for i,(l,r) in enumerate(intervals)]
            outer=(root_outer(h,v,edges,training) if len(intervals)==1 else outer_bounds(h,v,training))
            self.caps=bounds_on_mesh(h,v,training,self.rows,parts,outer,intervals,fast)
            self.enabled=up(2*self.caps[:,:,0]+self.caps[:,:,1])<float(F(1,10**6))*(1-2**-38)
            self.stages.append(dict(parents=len(intervals),enabled=int(self.enabled.sum())))
            if self.enabled.all():
                break
        self.ends=edges[1:]
        self.training_count=len(cache)
        self.coeff=[]
        self.cuts=[]
        for i,(a,m) in enumerate(self.rows):
            self.coeff.append(tuple(np.column_stack(x) for x in zip(m[0][0],m[1][0],strict=True))
                              if self.enabled[i].any() else None)
            self.cuts.append([floor_float(F(a['mid'])+F(a['width'])*RADIUS*F(2*j-parts,parts))
                              for j in range(1,parts)])
        self.route='direct'

    def values(self,t):
        i=bisect_left(self.ends,t)
        c=bisect_left(self.cuts[i],t)
        if not self.enabled[i,c]:
            self.route='direct'
            return self.direct.values(t)
        a=self.rows[i][0]
        z=(t-a['mid'])/a['width']
        coeff=self.coeff[i]
        y=coeff[-1].copy()
        for m in reversed(coeff[:-1]):
            y*=z
            y+=m
        self.route='moving'
        return orth_output(y[:,:1],y[:,1:],self.o)

    def certificate_record(self):
        return dict(enabled=self.enabled.tolist(),caps=self.caps.tolist(),cuts=self.cuts,
                    ends=self.ends,stages=self.stages,training=self.training_count)

