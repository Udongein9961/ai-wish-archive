"""Compare unequal early weights, calibrated joint laws, and fixed-quota Bayes limits."""
import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,erfc,floor,sqrt
from pathlib import Path

import numpy as np

from discrete_mixture import evaluate,physical,point_bounds
from correlation_certificate import audit_curvature,interpolation_error,with_long
from likelihood_planes import (LOG,cutoff_function,geometry,log_bounds,nodes,oracle_interval,
                              risk_intervals,shared_early_cutoff,uniform_gap)
from long_leaf_oracle import B,DELTA,ODDS,PHI,nominal
from rounded_probe_experiment import CERTIFIED_CUT,POINT,integer_cutoff
from split_weight_certificate import NE,NL,UNIT


HIGH = F('1.1087')
OUT = Path(__file__).with_name('likelihood-plane-results.json')
SHIFT = F('-.0012')
WEIGHT = F('.83')
RHO = F('.008880')


def family(rho,odds):
    return [physical(rho,F(v),h,odds=odds)[0] for h,v in ((0,'0'),(1,'.849'),(1,'.860'))]


def updated_family(rho):
    return [physical(rho,v,h,odds=F('1.10868'))[0] for h,v in ((0,0),(1,F('.852')),(1,DELTA))]


def fixed_witness():
    return [physical(F('.008892'),v,h,odds=F('1.10868'))[1]
            for h,v in ((0,0),(1,F('.852')),(1,DELTA))]


def odds_control():
    laws = [physical(F('.008892'),v,h,odds=ODDS)[0]
            for h,v in ((0,0),(1,F('.852')),(1,DELTA))]
    return oracle_interval(laws,32,WEIGHT,24)


def adverse_law(rho,pt,h,late_bias,long_sign):
    boxes = point_bounds(pt,h)
    assert all(radius<F(1,10**11) for _,radius in boxes) and long_sign in (-1,1)
    safe = B-F(2,10**9)
    clamp = lambda x: max(-safe,min(safe,x))
    short = clamp(late_bias)
    early = clamp(short+(1-2*h)*(rho-F(4,10**9)))
    biases = (early,(2*h-1)*safe,short,long_sign*safe)
    e,j,a,l = [m+b for (m,r),b in zip(boxes,biases)]
    p = [(1-e)/2,(1+e)/2]
    q = [(1+int(x)*j+int(y)*a+int(z)*l)/4 for x,y,z in PHI]
    bias_cap = max(abs(b)+r for b,(_,r) in zip(biases,boxes))
    drift_cap = abs(early-short)+boxes[0][1]+boxes[2][1]
    assert sum(p)==sum(q)==1 and min(p+q)>0 and bias_cap<=B and drift_cap<=rho
    return (p,q),dict(field=list(map(str,pt)),sign=h,lateBias=str(late_bias),longSign=long_sign,
                      biasUpperPico=ceil(UNIT*bias_cap),driftUpperPico=ceil(UNIT*drift_cap))


def guarded(inner,outer):
    # Both cutoffs are functions of observed counts. Ties at the two guard edges
    # are assigned to the inner rule. Y=(2*k-NL)/NL.
    def cutoff(i,k):
        y = (2*k-NL)*1000
        return np.where((21*NL<=y)&(y<=31*NL),inner(i,k),outer(i,k))
    return cutoff


def long_interval_test(rho,cutoff,pt,h,late_bias):
    law,_ = adverse_law(rho,pt,h,late_bias,1)
    mid,rad = point_bounds(pt,h)[3]
    low,high = mid-B-rad,mid+B+rad
    positions = (low,mid,high)
    risks = risk_intervals([with_long(law,l) for l in positions],cutoff,48,[bool(h)]*3)
    pad = interpolation_error(law,low,high,(high-low)/2)
    return dict(field=list(map(str,pt)),sign=h,lateBias=str(late_bias),longRange=[str(low),str(high)],
                nodeRisksPico=risks,riskUpperPico=max(r[1] for r in risks)+pad['interpolationPadPico'],**pad)


def screen(rho,laws,segments,shift=0.,weight=.5):
    """Floating Gaussian ranking only. Includes fields outside the training prior."""
    fields = {(DELTA,0),(0,0),(DELTA,DELTA)}
    fields.update((DELTA*F(i,12),DELTA*F(j,12)) for i in range(13) for j in range(i+1))
    fields.update((F(i,1000),F(i,1000)) for i in range(720,869))
    fields.update((DELTA,F(i,1000)) for i in range(720,869))
    fields = sorted(pt for pt in fields if max(pt)<=DELTA)
    bias = sorted({B*i/5 for i in range(-5,6)}|{B-rho,rho-B})
    coef = [[np.log(np.array(q,float)/np.array(p,float)) for p,q in zip(laws[0],alt)]
            for alt in laws[1:]]
    early,late = map(np.stack,zip(*coef))
    # Integrate the first likelihood conditional on the difference of both likelihoods.
    z = np.arange(-60,61)/8
    weights = np.exp(-z*z/2)
    weights /= weights.sum()
    axis = np.arange(-8000,8001)/1000
    cdf = np.array([erfc(-x/sqrt(2))/2 for x in axis])
    tangents = np.array(list(map(float,nodes(segments))))
    entropy = np.array([sum(v*np.log(v/w) for v,w in ((t,weight),(1-t,1-weight)) if v) for t in tangents])
    breaks = np.diff(entropy)/np.diff(tangents)
    worst = []
    for h in (0,1):
        best = (-1,None)
        for pt in fields:
            e,j,y,l = nominal(pt,h)
            configs = [(b,s) for b in bias for s in (-1,1)]
            by = np.array([float(b) for b,s in configs])
            be = np.clip(by+(1-2*h)*float(rho),-float(B),float(B))
            pe = (1+e+be)/2
            ea = np.column_stack((1-pe,pe))
            moments = np.c_[np.full(len(pe),j+(2*h-1)*float(B)),y+by,
                            l+np.array([s for b,s in configs])*float(B)]
            la = (1+moments@PHI.T)/4
            em,lm = ea@early.T,la@late.T
            means = NE*em+NL*lm
            def cov(i,j):
                return NE*(ea@(early[i]*early[j])-em[:,i]*em[:,j])+NL*(la@(late[i]*late[j])-lm[:,i]*lm[:,j])
            # Use d = L0-L1 and condition L1 on d.
            v0,v1,c01 = cov(0,0),cov(1,1),cov(0,1)
            sd = np.sqrt(v0+v1-2*c01)
            reg = (c01-v1)/sd
            d = (means[:,0]-means[:,1])[:,None]+sd[:,None]*z
            idx = np.searchsorted(breaks,d)
            edge = shift+entropy[idx]-tangents[idx]*d
            g = (edge-means[:,1,None]-reg[:,None]*z)/np.sqrt(v1-reg*reg)[:,None]
            risk = np.interp((2*h-1)*g,axis,cdf)@weights
            which = int(np.argmax(risk))
            if risk[which]>best[0]:
                best = (float(risk[which]),(pt,h,*configs[which]))
        worst.append(best)
    return worst


def guard_screen(rho,bank,shift=F(0)):
    """Rank admissible corner and diagonal configurations using conditional quadrature."""
    fields = {(DELTA*F(i,10),DELTA*F(j,10)) for i in range(11) for j in range(i+1)}
    fields.update((F(i,1000),F(i,1000)) for i in range(740,869,2))
    fields.update((DELTA,F(i,1000)) for i in range(740,869,2))
    cfg = [(b,s) for b in sorted({B*i/4 for i in range(-4,5)}|{B-rho,rho-B}) for s in (-1,1)]
    by = np.array([float(b) for b,s in cfg])
    bl = np.array([s*float(B) for b,s in cfg])
    # Quadrature only nominates adversaries. Every reported failure is checked discretely.
    ze,we = np.polynomial.hermite.hermgauss(9)
    ze = ze[None,None,:]*sqrt(2)
    zy = np.arange(-24,25)[None,:,None]/4
    w = np.exp(-zy.ravel()**2/2)
    mass = w[:,None]*we/(w.sum()*sqrt(np.pi))
    xs = np.arange(-8000,8001)/1000
    cdf = np.array([erfc(-x/sqrt(2))/2 for x in xs])
    lines = []
    for (c0,ci,c2,ck,cj),cost in bank:
        den = -cj*NL
        co = (2*(NE*c0+NL*c2-cost-5*(NE+NL)-ceil(LOG*shift))+ci*NE+ck*NL)/den-1
        lines.append((co,ci*NE/den,ck*NL/den))
    worst = []
    for h in (0,1):
        best = (-1,None)
        for pt in sorted(fields):
            e0,j0,a0,l0 = nominal(pt,h)
            e = (e0+np.clip(by+(1-2*h)*float(rho),-float(B),float(B)))[:,None,None]
            y = (a0+by)[:,None,None]
            j = j0+(2*h-1)*float(B)
            l = (l0+bl)[:,None,None]
            reg = (l-j*y)/(1-y*y)
            obs_e = e+np.sqrt((1-e*e)/NE)*ze
            obs_y = y+np.sqrt((1-y*y)/NL)*zy
            edge = np.full((len(by),zy.size,ze.size),-np.inf)
            for c,x,v in lines:
                np.maximum(edge,c+x*obs_e+v*obs_y,out=edge)
            old = CERTIFIED_CUT/UNIT+.059*obs_e-.125*obs_y+.079*np.maximum(obs_y-.02535,0)+.029*np.maximum(obs_y-.02769,0)
            edge = np.where((.021<=obs_y)&(obs_y<=.031),edge,old)
            residual = j+reg*(obs_y-y)
            v = (1-(1+obs_y)/2*((j+l)/(1+y))**2-(1-obs_y)/2*((j-l)/(1-y))**2)/NL
            risk = (np.interp((1-2*h)*(edge-residual)/np.sqrt(v),xs,cdf)*mass).sum(axis=(1,2))
            ix = int(np.argmax(risk))
            if risk[ix]>best[0]:
                best = (float(risk[ix]),(pt,h,*cfg[ix]))
        worst.append(best)
    return worst


@lru_cache(None)
def released_bank():
    return geometry(updated_family(RHO),32,WEIGHT)


def decide(counts):
    """Experimental guarded rule. True denotes a positive decision under the fixed read quota."""
    x = np.asarray(counts)
    if x.ndim==0 or x.shape[-1]!=6 or x.dtype.kind not in 'iu' or (x<0).any() or (x>NE+NL).any():
        raise ValueError("expected six nonnegative integer counts")
    x = x.astype(np.int64)
    if (x[...,:2].sum(axis=-1)!=NE).any() or (x[...,2:].sum(axis=-1)!=NL).any():
        raise ValueError("expected the certified read quotas")
    cut = guarded(cutoff_function(released_bank(),SHIFT),integer_cutoff(POINT,CERTIFIED_CUT))
    return x[...,2]+x[...,5]>cut(x[...,1],x[...,4]+x[...,5])


def audit_lines(laws):
    ne,nl = 3,5
    lines = geometry(laws,8,WEIGHT)
    threshold = cutoff_function(lines,ne=ne,nl=nl)
    gap = uniform_gap(8,WEIGHT,ne,nl)
    checks = 0
    for i in range(ne+1):
        for c0 in range(nl+1):
            for c1 in range(nl+1-c0):
                for c2 in range(nl+1-c0-c1):
                    counts = [c0,c1,c2,nl-c0-c1-c2]
                    probs = []
                    for early,late in laws:
                        v = early[1]**i*early[0]**(ne-i)
                        for p,n in zip(late,counts):
                            v *= p**n
                        probs.append(v)
                    ratio = (WEIGHT*probs[1]+(1-WEIGHT)*probs[2])/probs[0]
                    lo = log_bounds(F(floor(10**15*ratio),10**15))[0]
                    hi = log_bounds(F(ceil(10**15*ratio),10**15))[1]
                    k,j = counts[2]+counts[3],counts[0]+counts[3]
                    score = max(F(a*ne+b*i+c*nl+d*k+e*j-p-5*(ne+nl),LOG)
                                for (a,b,c,d,e),p in lines)
                    assert score<=lo<=hi<=score+gap
                    assert (j<=threshold(i,k))==(score>=0)
                    checks+=1
    return dict(smallLikelihoods=checks,cdfDerivativeChecks=audit_curvature())


def weight_controls():
    cases = [((DELTA,0),0,-B,1)]+[((f,f),1,B,1) for f in (F('.849'),F('.852'),F('.860'),DELTA)]
    laws = [adverse_law(RHO,*c)[0] for c in cases]
    bank = released_bank()
    baseline = integer_cutoff(POINT,CERTIFIED_CUT)
    initial = cutoff_function(bank,SHIFT)
    out = {}
    ks = np.linspace(0,NL,129,dtype=np.int64)
    for w in ('.055','.057','.059','.061'):
        fixed = shared_early_cutoff(bank,SHIFT,F(w))
        assert np.array_equal(fixed(20622,ks),initial(20622,ks))
        out[w] = risk_intervals(laws,guarded(fixed,baseline),48)
    out['unequal'] = risk_intervals(laws,guarded(initial,baseline),48)
    out['previous'] = risk_intervals(laws,baseline,48)
    retuned = shared_early_cutoff(bank,SHIFT,F('.059'),joint_count_offset=F(1,2))
    out['.059PlusHalfCount'] = risk_intervals(laws,guarded(retuned,baseline),48)
    return out


def run():
    from guarded_field_certificate import field_cover,threshold_lines
    from overlap_fourier import overlap
    base = family(RHO,HIGH)
    bank = released_bank()
    old = integer_cutoff(POINT,CERTIFIED_CUT)
    inner = cutoff_function(bank,SHIFT)
    hybrid = guarded(inner,old)
    plus = ((DELTA,0),0,-B,1)
    minus = ((DELTA,DELTA),1,B,1)
    far = [((DELTA,DELTA),0,-B,1),((0,0),1,RHO-B,-1)]
    physical_tests = [adverse_law(RHO,*x) for x in [plus,minus,*far]]
    laws,details = map(list,zip(*physical_tests))
    initial = geometry(base,8)
    trouble = risk_intervals(laws[:2],cutoff_function(initial,F('-.015')))
    limit = UNIT//20
    assert min(row[0] for row in trouble)>limit
    signs = [bool(row['sign']) for row in details]
    head_to_head = {name:risk_intervals(laws,cut,48,signs) for name,cut in
                    [('shared',old),('unrestrictedY',inner),('guarded',hybrid)]}
    assert min(row[0] for row in head_to_head['unrestrictedY'][2:])>limit
    assert max(row[1] for row in head_to_head['guarded'])<limit
    slices = [long_interval_test(RHO,hybrid,pt,h,b) for pt,h,b in
              [plus[:3],minus[:3],*(((f,f),1,B) for f in (F('.849'),F('.852'),F('.860')))]]
    assert max(row['riskUpperPico'] for row in slices)<limit
    cover = field_cover(RHO,bank,SHIFT)
    assert len(cover['bySign'])==2 and all(len(row)==28 for row in cover['bySign'])
    hard = {r:oracle_interval(updated_family(F(r)),32,WEIGHT,24) for r in ('.008891','.008892')}
    assert hard['.008891']['riskPico'][1]<limit<hard['.008892']['riskPico'][0]
    control = family(F('.008893'),HIGH)
    reference = evaluate(control,NE,NL,24)['riskPico']
    independent = oracle_interval(control,32,F(1,2),24)['riskPico']
    assert max(reference[0],independent[0])<=min(reference[1],independent[1])
    uniform_laws = [physical(F('.008910'),F('.85330'),h,F(19105,10**9),odds=HIGH)[0] for h in (0,1)]
    uniform = overlap(list(zip(*uniform_laws)))
    assert uniform['riskPico'][0]>limit
    es = [e for _,e,_ in threshold_lines(bank,SHIFT)]
    return dict(quota=[NE,NL],drift=str(RHO),guard=['.021','.031'],logThreshold=str(SHIFT),
                initialOdds=str(HIGH),updatedOdds='1.10868',negativePrior=[str(WEIGHT),str(1-WEIGHT)],
                bank=bank,earlyWeightsRange=list(map(str,(min(es),max(es)))),fixedWitness=fixed_witness(),
                testModels=details,initialAtMinus015Pico=trouble,sameRecordsPico=head_to_head,
                longCalibration=slices,fieldCover=cover,impossibility=hard,
                independentAt008893=dict(previousDiscrete=reference,planes=independent),
                allPreassignedAt008910=uniform,audit=audit_lines(updated_family(RHO)),
                pivotEarlyCount=20622,weightControlsPico=weight_controls())


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    cli.add_argument('--screen',action='store_true',help='only reproduce the exploratory adverse-field search')
    cli.add_argument('--odds-control',action='store_true',help='check the earlier odds at the new witness fields')
    args = cli.parse_args()
    if args.odds_control:
        print(odds_control())
    elif args.screen:
        print(screen(RHO,family(RHO,HIGH),8))
        print(screen(RHO,updated_family(RHO),32,weight=float(WEIGHT)))
        print(guard_screen(RHO,released_bank(),SHIFT))
    else:
        data = json.dumps(run(),indent=2)+'\n'
        if args.verify:
            assert json.loads(data)==json.loads(OUT.read_text())
            print('Verified count rules, physical witnesses, interpolation, field cover and Bayes limits.')
        else:
            OUT.write_text(data)
            print(OUT.name)
