"""Reproduce the two-gate policy, the field certificates, and independent probability checks."""
import argparse
import json
from fractions import Fraction as F
from math import ceil,floor,isqrt,lcm
from pathlib import Path

import numpy as np

from finite_readout import binomial_risk
from hinge_readout import predict as previous_predict
from long_leaf_oracle import gaussian_tail,nominal,sqrt_interval
from long_leaf_score import B,CUT,DELTA,KNOT,N,PHI,RHO,ROUTE,UNIT,W,local_risk
from offset_limits import exp_minus_upper
from split_weight_certificate import NE,NL,certify,frontier
from split_weight_witness import affine_witness,local_affine,old_fixed_check


E,A,B2,K = map(F,('.059','.104','.006','.0263'))
C = F('.014629895')
OUT = Path(__file__).with_name('split-weight-results.json')


def decide(counts,e=E,a=A,b=B2,k=K,c=C):
    """Compare two exact integer gates. A missing time group gives a minus decision."""
    x = np.asarray(counts)
    if x.ndim==0 or x.shape[-1]!=6 or x.dtype.kind not in 'iu' or (x<0).any() or (x>N).any():
        raise ValueError('expected six nonnegative integer counts')
    x = x.astype(np.int64)
    if (x.sum(axis=-1)!=N).any():
        raise ValueError('expected one million resets')
    early = x[...,1]-x[...,0]
    joint,short = x[...,2:]@PHI[:,0],x[...,2:]@PHI[:,1]
    ne = x[...,0]+x[...,1]
    nl = N-ne
    sizes,inv = np.unique(ne,return_inverse=True)
    ans = (ne>0)&(nl>0)
    for weight in (a,b):
        den = lcm(e.denominator,weight.denominator)
        ae,aa = int(e*den),int(weight*den)
        assert (den+abs(ae)+abs(aa))*N**2<2**62
        left = (den*joint+aa*short)*ne-ae*early*nl
        cutoff = c-(a-weight)*k
        tab = np.array([ceil(cutoff*den*int(n)*(N-int(n))) for n in sizes],dtype=np.int64)
        ans = ans & (left>=tab[inv].reshape(ne.shape))
    return ans


def replay():
    rng = np.random.default_rng(28008800)
    rows = []
    for pt in [(DELTA,0),(DELTA,DELTA),(F('.8541'),)*2,(0,0)]:
        for h in (0,1):
            early,j,short,long = nominal(pt,h)
            s = 2*h-1
            early -= s*float(RHO)/2
            mean = [j+s*float(B),short+s*float(RHO)/2,long]
            late = (1+PHI@mean)/4
            ep = (1+early)/2
            for fixed in (False,True):
                if fixed:
                    counts = np.c_[rng.multinomial(NE,[1-ep,ep],16384),
                                   rng.multinomial(NL,late,16384)]
                    old = decide(counts,W,W,W-F('.052'),KNOT,CUT)
                else:
                    f = float(ROUTE)
                    counts = rng.multinomial(N,np.r_[f*(1-ep),f*ep,(1-f)*late],16384)
                    old = previous_predict(counts,W,F(0),F('.052'),KNOT,int(CUT*UNIT),ROUTE)
                new = decide(counts)
                for row,test in zip(counts[:16],new[:16]):
                    n = int(row[:2].sum())
                    y = F(int(row[2:]@PHI[:,1]),N-n)
                    val = F(int(row[2:]@PHI[:,0]),N-n)-E*F(int(row[1]-row[0]),n)+A*y
                    assert test==(val>=C+(A-B2)*max(0,y-K))
                rows.append(dict(field=list(map(str,pt)),h=h,fixed=fixed,
                                 newErrors=int(sum(new!=(h==0))),oldErrors=int(sum(old!=(h==0))),
                                 disagreements=int(sum(new!=old))))
    assert not decide(np.array([N,0,0,0,0,0]))
    return dict(seed=28008800,trialsPerLaw=16384,rationalChecks=16*len(rows),rows=rows)


def margin_checks():
    fronts = [frontier(E,A,B2,K,RHO,h,8) for h in (0,1)]
    vertices = [(-B,-B),(-B,-B+RHO),(B-RHO,B),(B,B),(B,B-RHO),(-B+RHO,-B),(0,0)]
    checks = 0
    for field in ((DELTA,0),(DELTA,DELTA),(F('.8541'),)*2,(0,0),
                  (-DELTA/3,DELTA*F(4,7)),(DELTA*F(27,29),-DELTA*F(11,12))):
        for h,front in enumerate(fronts):
            early,j,short,_ = nominal(field,h)
            for bt,bs in vertices:
                for bj in (-B,B):
                    v = j+float(bj)-float(E)*(early+float(bs))
                    y = short+float(bt)
                    actual = (1-2*h)*UNIT*np.array([v+float(A)*y,v+float(B2)*y+float((A-B2)*K)])
                    assert np.any(np.all(front<=actual+1,axis=1))
                    checks+=1
    return checks


def mass_box(n,p):
    """Pointwise binomial mass bounds from mode ratios and a Hoeffding tail."""
    scale = 10**16
    mode = floor((n+1)*p)
    rad = 4*(isqrt(n)+1)
    left,right = mode-rad,mode+rad
    assert 0<left<right<n
    lo,hi = [0]*(2*rad+1),[0]*(2*rad+1)
    lo[rad]=hi[rad]=10**32
    x,y = p.numerator,p.denominator-p.numerator
    for step in (-1,1):
        k = mode
        while left<=k+step<=right:
            a,b = (k*y,(n-k+1)*x) if step<0 else ((n-k)*x,(k+1)*y)
            lo[k+step-left] = lo[k-left]*a//b
            hi[k+step-left] = -(-hi[k-left]*a//b)
            k+=step
    tail = ceil(scale*2*exp_minus_upper(F(2*(rad-1)**2,n)))
    dl,dh = sum(lo),sum(hi)
    return left,[v*(scale-tail)//dh for v in lo],[-(-v*scale//dl) for v in hi],tail


def probability_audit(error):
    scale = 10**16
    pe,pl = F(41,100),F(51,100)
    ke,el,eh,et = mass_box(NE,pe)
    kl,ll,lh,lt = mass_box(NL,pl)
    presums = [np.r_[0,np.cumsum(mass)] for mass in (ll,lh)]
    variance = 4*(E**2*pe*(1-pe)/NE+pl*(1-pl)/NL)
    sl,sh = sqrt_interval(variance)
    rows = []
    for target in ('-.002','-.00174','0','.00174','.002'):
        g = F(target)
        low,high = 0,0
        for idx,(l,u) in enumerate(zip(el,eh)):
            last = floor(NL*(pl+g/2+E*(F(ke+idx,NE)-pe)))
            i = max(0,min(len(ll),last-kl+1))
            low+=l*int(presums[0][i])
            high+=u*int(presums[1][i])
        exact = [floor(F(low*UNIT,scale**2)),ceil(UNIT*(F(high,scale**2)+F(et+lt,scale)))]
        gl,gu = gaussian_tail(abs(g)/sl)[0],gaussian_tail(abs(g)/sh)[1]
        if g>=0:
            gl,gu = 1-gu,1-gl
        gaussian = [floor(UNIT*gl),ceil(UNIT*gu)]
        diff = max(exact[1]-gaussian[0],gaussian[1]-exact[0])
        assert diff<=error
        rows.append(dict(threshold=target,cdfPico=exact,normalPico=gaussian,differenceUpperPico=diff))
    # At e=NE/NL the signed centered sum of fair bits is a single lattice.
    resonant = floor(UNIT*(binomial_risk(N,F(1,2),N//2,F(1))[0]-F(1,2)))
    assert resonant>error
    return dict(rows=rows,resonantCoefficient=str(F(NE,NL)),resonantErrorLowerPico=resonant)


def run():
    details = {}
    for name,rho,spread in [('fixed8800',RHO,0),('random8800',RHO,1400),
                            ('fixed8820',F('.008820'),0),('random8810',F('.008810'),1400),
                            ('random8815',F('.008815'),1400)]:
        details[name] = certify(E,A,B2,K,rho,8,spread,cut=int(C*UNIT))
        assert (max(details[name]['riskUpperPico'])<=UNIT//20)==(name!='random8815')
    return dict(shots=N,delta=str(DELTA),ticks=[54,72],earlyWeight=str(E),
                lateWeights=list(map(str,(A,B2))),knot=str(K),cut=str(C),route=str(ROUTE),
                fieldDepth=8,proof=details,local=local_affine(),allAffine=affine_witness(),
                oldNegativeDiagonal=dict(fixedRiskPico=old_fixed_check(),iidRiskPico=local_risk(1,0,0)),
                audit=probability_audit(details['fixed8800']['conditionalFourier']['errorPico']),
                spectralMarginChecks=margin_checks(),replay=replay())


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    args=cli.parse_args()
    data=run()
    if args.verify:
        assert data==json.loads(OUT.read_text())
        print('Verified both schedules, affine witnesses, lattice convolution and count decisions.')
    else:
        OUT.write_text(json.dumps(data,indent=2)+'\n')
        print(OUT.name)
