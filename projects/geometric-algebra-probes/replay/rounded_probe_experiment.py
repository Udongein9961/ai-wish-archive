"""Fixed-quota certificate for a short-leaf count rule with two knots."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor,lcm
from pathlib import Path
import argparse
import json

import numpy as np

from discrete_mixture import conditional_errors,evaluate,margins
from mixture_experiment import family
from split_weight_certificate import B,DELTA,NE,NL,UNIT,bound,frontier,setup,tiles
from time_risk import mean_variance,normal_risk,signed_logs


POINT = (59,125,46,17,2535,2769)
ANCHOR_CUT = 15138839556
CERTIFIED_CUT = 15138778900
OLD_POINT = (59,104,55,6,2630,2630)
FAILED_POINT = (58,88,55,3,2642,2654)
OUT = Path(__file__).with_name('rounded-probe-results.json')


def gates(point):
    e,a,m,b = (F(v,1000) for v in point[:4])
    k1,k2 = (F(v,100000) for v in point[4:])
    if not (a>m>b>=0 and k1<=k2):
        raise ValueError("expected ordered slopes and knots")
    k = ((a-m)*k1+(m-b)*k2)/(a-b)
    return e,a,m,b,k1,k2,k,((m-b)/(a-b),(a-m)*(k-k1))


def integer_cutoff(point,cut,ne=NE,nl=NL,*,keep_middle=True):
    """Largest late joint-positive count classified negative for each (early+, late short+)."""
    e,a,m,b,k1,k2,k,_ = gates(point)
    gates_int = []
    lines = [(a,0),(b,(a-b)*k)]
    if keep_middle:
        lines.append((m,(a-m)*k1))
    for w,offset in lines:
        den = lcm(w.denominator,e.denominator)
        early,short = int(e*den)*nl,int(w*den)*ne
        intercept = ceil((F(cut,UNIT)-offset)*den*ne*nl)+den*ne*nl
        assert abs(intercept)+abs(early)*ne+abs(short)*nl+1<2**62
        gates_int.append((intercept,early,short,2*den*ne))
    def cutoff(i,k):
        return np.maximum.reduce([(c+ei*(2*i-ne)-si*(2*k-nl)-1)//d
                                  for c,ei,si,d in gates_int])
    return cutoff


def local_errors(laws,point,cut,*,keep_middle=True):
    cutoff = integer_cutoff(point,cut,keep_middle=keep_middle)
    vals,tails,_ = conditional_errors(list(map(margins,laws)),NE,NL,64,cutoff)
    return [[floor(UNIT*l),ceil(UNIT*(u+tail))] for (l,u),tail in zip(vals,tails)]


def certificate(point,rho,cut,depth=8,iterations=0):
    e,a,m,b,k1,k2,k,middle = gates(point)
    fronts = [frontier(e,a,b,k,rho,h,depth) for h in (0,1)]
    setting = setup(e,a,b)
    for it in range(iterations+1):
        risk = [bound(row,h,cut,setting,middle=middle) for h,row in enumerate(fronts)]
        if it<iterations:
            # Approximate derivative 98 per unit near the 5% tail, used only in search.
            cut+=round((risk[1]-risk[0])/196)
    return dict(cutPico=cut,riskUpperPico=risk,frontCounts=list(map(len,fronts)),
                residualFourier=setting[-1])


@lru_cache(None)
def regional_caps(h,ids):
    def interval(tick,col):
        net,pad = tiles(DELTA,tick)
        values = net[list(ids),h,col]
        return (F(int(values.min())-int(pad[col]),UNIT)-B,
                F(int(values.max())+int(pad[col]),UNIT)+B)
    joint,y,long,early = interval(72,0),interval(72,1),interval(72,2),interval(54,1)
    ymax = max(map(abs,y))
    vmin = 1-ymax*ymax
    products = [j*a for j in joint for a in y]
    sl,sh = long[0]-max(products),(long[1]-min(products))/vmin
    cond = (max(map(abs,joint))+max(map(abs,long)))/(1-ymax)
    assert sl>0 and cond<1
    return vmin,sl,sh,cond,early


def regional_proof(point,rho,cut,iterations=0,depth=9,*,fine=False):
    e,a,m,b,k1,k2,k,middle = gates(point)
    blocks = tiles(DELTA,72)[0].shape[0]
    assert blocks==28
    parts = []
    for h,hard in enumerate((21,27)):
        for ids in ((hard,),tuple(i for i in range(blocks) if i!=hard)):
            hard_tile = ids==(hard,)
            front = frontier(e,a,b,k,rho,h,depth if hard_tile else min(depth,8),
                             bias_slices=1024 if fine and hard_tile else 384,
                             quantum=20000 if fine and hard_tile else 50000,tile_ids=ids)
            setting = setup(e,a,b,region=regional_caps(h,ids))
            parts.append((h,ids,front,setting))
    for it in range(iterations+1):
        rows = [bound(f,h,cut,s,middle=middle,refinement=16) for h,ids,f,s in parts]
        risk = [max(rows[:2]),max(rows[2:])]
        if it<iterations:
            cut+=round((risk[1]-risk[0])/196)
    return dict(cutPico=cut,riskUpperPico=risk,byRegionPico=rows,
                frontCounts=[len(f) for _,_,f,_ in parts])


def decide(counts,point=POINT,cut=CERTIFIED_CUT):
    """True denotes the positive sign; the default rule covers drift through 0.008852."""
    x = np.asarray(counts)
    if x.ndim==0 or x.shape[-1]!=6 or x.dtype.kind not in 'iu' or (x<0).any() or (x>NE+NL).any():
        raise ValueError("expected six nonnegative integer counts")
    x = x.astype(np.int64)
    if (x[...,:2].sum(axis=-1)!=NE).any() or (x[...,2:].sum(axis=-1)!=NL).any():
        raise ValueError("expected the certified fixed read quotas")
    limit = integer_cutoff(point,cut)(x[...,1],x[...,4]+x[...,5])
    return x[...,2]+x[...,5]>limit


def pair_transfer(laws):
    rows = []
    for fit in (1,2):
        risks = []
        for test,law in enumerate(laws):
            sums = [0]*5
            for group,n in enumerate((NE,NL)):
                log = signed_logs([laws[0][group],laws[fit][group]],int(test>0))
                moments = mean_variance(law[group],log)
                sums = [s+n*x for s,x in zip(sums,moments)]
            risks.append(list(normal_risk(sums,5606)))
        rows.append(risks)
    return rows


def decision_audit(laws,point,cut):
    rng = np.random.default_rng(30000885)
    e,a,m,b,k1,k2,_,_ = gates(point)
    def rational(i,k,j,ne,nl):
        y = F(2*k-nl,nl)
        return (F(2*j-nl,nl)-e*F(2*i-ne,ne)+a*y
                -(a-m)*max(0,y-k1)-(m-b)*max(0,y-k2)>=F(cut,UNIT))
    small = integer_cutoff(point,cut,3,7)
    for i in range(4):
        for k in range(8):
            for j in range(8):
                assert (j>small(i,k))==rational(i,k,j,3,7)
    ties = integer_cutoff(point,0,2,2)
    assert ties(1,1)==0  # All three empirical means vanish, an exact positive tie.
    checks = 0
    both = set()
    for early,late in laws:
        x = np.c_[rng.multinomial(NE,np.array(early,float),512),
                  rng.multinomial(NL,np.array(late,float),512)]
        actual = decide(x,point,cut)
        for row,result in zip(x,actual):
            i,k,j = map(int,(row[1],row[4]+row[5],row[2]+row[5]))
            assert result==rational(i,k,j,NE,NL)
            both.add(bool(result))
            checks+=1
    assert len(both)==2
    return dict(smallTriples=256,fullQuotaDecisions=checks,zeroScoreTie=True)


def run():
    rho = F('.008850')
    laws,models = family(rho)
    base = certificate(POINT,rho,ANCHOR_CUT)
    anchor = regional_proof(POINT,rho,ANCHOR_CUT,depth=10)
    old = regional_proof(OLD_POINT,rho,14629677738,depth=10)
    local = local_errors(laws,POINT,ANCHOR_CUT)
    ablated = local_errors(laws,POINT,ANCHOR_CUT,keep_middle=False)
    failed = local_errors(laws,FAILED_POINT,14041612494)
    transfer = pair_transfer(laws)
    oracle = evaluate(laws,NE,NL)
    average = [floor(F(2*local[0][0]+local[1][0]+local[2][0],4)),
               ceil(F(2*local[0][1]+local[1][1]+local[2][1],4))]
    limit = UNIT//20
    assert max(anchor['riskUpperPico'])<limit<max(base['riskUpperPico'])
    assert all(u<=anchor['riskUpperPico'][int(i>0)] for i,(l,u) in enumerate(local))
    assert min(row[0] for row in ablated[1:])>limit and failed[2][0]>limit
    assert transfer[0][2][0]>limit and transfer[1][1][0]>limit
    assert oracle['riskPico'][1]<average[0]
    refined = {}
    for drift in ('.008852','.008853','.008854','.008855','.008856'):
        refined[drift] = regional_proof(POINT,F(drift),ANCHOR_CUT,iterations=2,depth=11,fine=True)
    passed = [v for v,r in refined.items() if max(r['riskUpperPico'])<limit]
    best = max(passed,default='.008850')
    return dict(shots=NE+NL,earlyQuota=NE,lateQuota=NL,delta=str(DELTA),times=['27/16','9/4'],
                rule=POINT,anchorDrift=str(rho),anchor=anchor,unpartitioned=base,
                oldRule=OLD_POINT,oldRetuned=old,refined=refined,bestDrift=best,
                bestCutPico=(refined.get(best) or anchor)['cutPico'],models=models,
                conditionalRiskPico=local,sameCutWithoutMiddlePico=ablated,
                candidatePriorRiskPico=average,optimalPriorRisk=oracle,
                misspecifiedCandidate=dict(point=FAILED_POINT,cutPico=14041612494,riskPico=failed),
                pairTransferPico=transfer,audit=decision_audit(laws,POINT,ANCHOR_CUT))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    args = cli.parse_args()
    result = json.dumps(run(),indent=2)+'\n'
    if args.verify:
        assert json.loads(result)==json.loads(OUT.read_text())
        print('Verified regional field bounds, conditional count risks, likelihood controls and integer decisions.')
    else:
        OUT.write_text(result)
        print(OUT.name)
