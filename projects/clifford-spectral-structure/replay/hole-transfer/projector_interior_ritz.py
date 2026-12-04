"""Five training nodes per leaf, with an indexed residual test at each Ritz query."""
from bisect import bisect_left
import gc
import gzip
import json
from random import Random
from time import perf_counter_ns
from fractions import Fraction as F
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx,dsyevr
from projector_angle_certificate import outer_bounds
from projector_two_sided import INTERVALS,ENDS,SPAN,Moving,nodes,symmetric
from projector_gap_reuse import mesh
from projector_bench import HERE,grid,axial_dipole,reference,stats
from projector_two_sided_bench import inputs,errors
from projector_origin_bench import Lapack
from projector_response import assemble,orth_output
from projector_fast_audit import up,UNIT


class Interior:
    def __init__(self,h,v,o,rank):
        self.h,self.v,self.o=h,v,o
        self.direct=Lapack(h,v,o,dsyevx)
        n=len(h)
        assert n==64
        self.mag=up(np.linalg.norm(h)+SPAN*np.linalg.norm(v))
        self.rows=[]
        self.used=False
        training=nodes(h,v)
        bounds=outer_bounds(h,v,training)
        endpoints={t:u[:,:5] for t,(_,u) in zip([-SPAN,*ENDS],training,strict=True)}
        for i,(l,r) in enumerate(INTERVALS):
            pts=[l,*[b for _,b in mesh(l,r,2)]]
            us=[]
            for t in pts:
                if t in endpoints:
                    us.append(endpoints[t])
                else:
                    _,u,m,_,info=dsyevx((h+t*v).T,range=b'I',il=1,iu=5,lower=1,overwrite_a=1,
                                         **self.direct.options)
                    assert m==5 and info==0
                    us.append(u)
            q=np.linalg.svd(np.column_stack(us),full_matrices=False)[0][:,:rank]
            bounds_lr=np.array([[float(b[j]) for j in (0,1,5)] for b in bounds[i]])
            # Covers endpoint conversion and normalized affine interpolation (0<=z<=1).
            pad=(1+np.max(abs(bounds_lr)))*2**-38
            self.rows.append((q,symmetric(q.T@(h@q)),symmetric(q.T@(v@q)),bounds_lr,pad))
        self.eye=np.eye(5)
        self.last=None

    def values(self,t):
        i=bisect_left(ENDS,t)
        q,kh,kv,lr,pad=self.rows[i]
        l,r=INTERVALS[i]
        z=(t-l)/(r-l)
        outer=lr[0]+z*(lr[1]-lr[0])
        d,w=np.linalg.eigh(kh+t*kv)
        d=d[:5]
        y=q@w[:,:5]
        # Residual of the actual floating frame using the exact binary input pencil.
        residual=(self.h+t*self.v)@y-y*d
        norm_y=up(np.linalg.norm(y))
        # Frobenius submultiplicativity, dot length 64 and final subtraction.
        noise=up(8*(len(y)+4)*UNIT*(self.mag+np.max(abs(d))+1)*norm_y)
        gram=up(np.linalg.norm(y.T@y-self.eye)+8*(len(y)+4)*UNIT*(1+norm_y**2))
        floor=(1-gram)*(1-2**-38)
        ga=(outer[1]-d[0])-2*pad
        gb=min(d[1]-outer[0],outer[2]-d[4])-2*pad
        self.used=False
        if min(floor,ga,gb)>0:
            a=up((np.linalg.norm(residual[:,:1])+noise)/(floor*ga))
            b=up((np.linalg.norm(residual[:,1:])+noise)/(floor*gb))
            if up(2*a+b)<1.e-6*(1-2**-38):
                self.used=True
                self.last=(i,d.copy(),y,a,b)
                return orth_output(y[:,:1],y[:,1:],self.o)
        self.last=None
        return self.direct.values(t)


def main():
    assert pyscf.lib.num_threads()==1
    ts=10*grid()
    off=np.random.default_rng(88914).uniform(-SPAN,SPAN,193)
    rng=Random(230917)
    raw,results={},{}
    for n,p in inputs():
        if '@seven-eighths' not in n:
            continue
        o,_=axial_dipole(p,n)
        refs=reference(p,ts,o)
        check=reference(p,off,o)
        methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                     angle7=lambda h,v,o:Moving(h,v,o,3,True,True),
                     pod16=lambda h,v,o:Interior(h,v,o,16),pod25=lambda h,v,o:Interior(h,v,o,25))
        runs,detail=[],{}
        for rep in range(5):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for m in order:
                gc.collect()
                begin=perf_counter_ns()
                solver=methods[m](*assemble(p),o)
                prep=(perf_counter_ns()-begin)*1e-6
                times=[]
                accepted=[]
                worst=np.zeros(3)
                high=None
                for i,(t,ref) in enumerate(zip(ts,refs,strict=True)):
                    begin=perf_counter_ns()
                    val=solver.values(t)
                    times.append((perf_counter_ns()-begin)*1e-6)
                    if rep==0:
                        err=errors(val,ref)
                        worst=np.maximum(worst,err)
                        if isinstance(solver,Interior) and solver.used:
                            accepted.append(i)
                            _,_,_,a,b=solver.last
                            assert max(errors(val,ref,True)-np.array([a,b,2*a+b]))<1e-10
                            if high is None or 2*a+b>high[0]:
                                high=[2*a+b,i]
                if rep==0:
                    other=np.max([errors(solver.values(t),ref) for t,ref in zip(off,check,strict=True)],axis=0)
                    assert max(worst)<1e-6 and max(other)<1e-6
                    detail[m]=dict(peak=worst.tolist(),offgrid=other.tolist(),accepted=accepted,limiting=high)
                run[m]=dict(prep=prep,query=times)
            runs.append(run)
        raw[n]=runs
        results[n]=dict(methods=detail,stats=stats([runs]))
        print(n,[(k,len(detail[k]['accepted']),round(v[-1],1)) for k,v in results[n]['stats']['ms'].items()],flush=True)
    (HERE/'projector-interior.json').write_text(json.dumps(dict(cases=results,rounds=5),indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-interior-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()

