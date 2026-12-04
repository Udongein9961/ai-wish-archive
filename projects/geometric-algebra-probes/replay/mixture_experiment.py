"""Round 29. Reproduce batch-mixture and uniform single-pair impossibility certificates."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import ceil,comb,floor,factorial,sqrt
from pathlib import Path

import numpy as np

from discrete_mixture import anchor,at,evaluate,interp_pad,margins,physical
from finite_readout import binomial_risk
from hinge_lattice import check_transform
from long_leaf_oracle import DELTA,N,ROUTE,UNIT,bayes_interval,nominal
from mixture_pilot import risk as gaussian_mixture_risk
from overlap_fourier import overlap
from split_weight_certificate import NE,NL


OUT = Path(__file__).with_name('mixture-results.json')


def search_witnesses():
    """Rank diagonal field pairs by the existing Gaussian surrogate, outside all proofs."""
    rho = .008905
    base = nominal((DELTA,0),0)+np.array([rho-.005,-.005,-.005,0])
    regression = (base[3]-base[1]*base[2])/(1-base[2]**2)
    residual = 1-base[1]**2-regression**2*(1-base[2]**2)
    fields = [m/1000 for m in range(846,865)]
    shifts = []
    for v in fields:
        d = nominal((v,v),1)+np.array([.005-rho,.005,.005,0])-base
        shifts.append((d[0]*sqrt(NE/(1-base[0]**2)), d[2]*sqrt(NL/(1-base[2]**2)),
                       -(d[1]-regression*d[2])*sqrt(NL/residual)))
    nodes,weights = np.polynomial.hermite.hermgauss(18)
    z = np.stack(np.meshgrid(nodes,nodes),axis=-1).reshape(-1,2)*sqrt(2)
    quad = np.outer(weights,weights).ravel()/np.pi
    score,i,j = max((gaussian_mixture_risk(np.array([shifts[i],shifts[j]]),[.5,.5],z,quad),i,j)
                    for i,j in combinations(range(len(fields)),2))
    return dict(fields=[fields[i],fields[j]],surrogateRisk=float(score),pairsTried=171)


def family(rho):
    rows = [physical(rho,F(x),h) for x,h in [('0',0),('.849',1),('.860',1)]]
    return [law for law,_ in rows],[details for _,details in rows]


def mixture_result(rho):
    laws,model = family(rho)
    p,q,r = laws
    # This product redraws the negative field at every observation.
    fake = [[(a+b)/2 for a,b in zip(x,y)] for x,y in zip(q,r)]
    center = physical(rho,F('.8545'),1)[0]
    controls = [overlap(list(zip(p,n)),[NE,NL]) for n in (q,r,center,fake)]
    return dict(drift=str(rho),physical=model,mixture=evaluate(laws,NE,NL),
                components=controls[:2],centralField=str(F('.8545')),central=controls[2],perReadMixture=controls[3])


def interval_mass(l,h):
    tails = binomial_risk(N,ROUTE,l)[1]+binomial_risk(N,1-ROUTE,N-h)[1]
    return floor(UNIT*(1-tails))


def random_route():
    rho = F('.008910')
    laws,model = family(rho)
    central = (NE-600,NE+600)
    wide = (NE-1600,NE+1600)
    boxes = []
    for l in range(central[0],central[1]+1,241):
        h = min(l+240,central[1])
        # Extra early and late observations can simulate every allocation in this interval.
        more = evaluate(laws,h,N-l,stride=96)
        boxes.append(dict(earlyRange=[l,h],richerExperiment=more))
    central_bound = min(b['richerExperiment']['riskPico'][0] for b in boxes)
    pure = [overlap(list(zip(laws[0],q)),early_range=wide)['riskPico'][0] for q in laws[1:]]
    wide_bound = sum(pure)//2
    assert central_bound>=wide_bound
    pc,pw = interval_mass(*central),interval_mass(*wide)
    lower = (wide_bound*pw+(central_bound-wide_bound)*pc)//UNIT
    return dict(drift=str(rho),lowerPico=lower,centralProbabilityLowerPico=pc,wideProbabilityLowerPico=pw,
                wideRange=wide,wideComponentLowerPico=pure,boxes=boxes,physical=model)


def exhaustive(laws,ne=3,nl=5):
    # Small full records vs the reduced (early+, late short+, late joint+) statistic.
    sums = {}
    full = F(0)
    for i in range(ne+1):
        for c0 in range(nl+1):
            for c1 in range(nl-c0+1):
                for c2 in range(nl-c0-c1+1):
                    counts = (c0,c1,c2,nl-c0-c1-c2)
                    mult = comb(ne,i)*factorial(nl)
                    for c in counts:
                        mult //= factorial(c)
                    masses = []
                    for early,late in laws:
                        x = mult*early[1]**i*early[0]**(ne-i)
                        for a,c in zip(late,counts):
                            x *= a**c
                        masses.append(x)
                    full += min(masses[0],(masses[1]+masses[2])/2)/2
                    key = i,c2+counts[3],c0+counts[3]
                    sums[key] = [a+b for a,b in zip(sums.get(key,[0]*3),masses)]
    assert all(sum(v[h] for v in sums.values())==1 for h in range(3))
    reduced = sum(min(p,(q+r)/2)/2 for p,q,r in sums.values())
    assert reduced==full
    for h,law in enumerate(laws):
        pe,pa,u,v = margins(law)
        for (i,k,j),triple in sums.items():
            conditional = sum(comb(k,s)*u**s*(1-u)**(k-s)*comb(nl-k,j-s)*v**(j-s)*(1-v)**(nl-k-j+s)
                              for s in range(max(0,j-nl+k),min(k,j)+1))
            prob = comb(ne,i)*pe**i*(1-pe)**(ne-i)*comb(nl,k)*pa**k*(1-pa)**(nl-k)
            assert prob*conditional==triple[h]
    return dict(compressedStates=len(sums),exactRiskPico=[floor(UNIT*full),ceil(UNIT*full)])


def audit(laws):
    check_transform()
    exact = exhaustive(laws)
    pe,pa,u,v = margins(laws[0])
    k = round(NL*pa)
    step = 48
    j = np.arange(round(NL*(pa*u+(1-pa)*v))-3200,round(NL*(pa*u+(1-pa)*v))+3201)
    left,right,mid = [at(anchor(NL,n,u,v),j) for n in (k-step//2,k+step//2,k)]
    pad = interp_pad(NL,u,v,step)
    assert np.all((left[0]+right[0])//2-pad<=mid[1])
    assert np.all(-(-(left[1]+right[1])//2)+pad>=mid[0])
    duplicated = evaluate([laws[0],laws[1],laws[1]],NE,NL,stride=96)['riskPico']
    single = overlap(list(zip(laws[0],laws[1])),[NE,NL])['riskPico']
    assert max(duplicated[0],single[0])<=min(duplicated[1],single[1])
    # Independent exact binomial CDF, including half the central tie.
    p = F('.5008225')
    single_coin = overlap([[[p,1-p],[1-p,p]]])['riskPico']
    l,h = binomial_risk(N,p,N//2,F(1,2))
    coin = [floor(UNIT*l),ceil(UNIT*h)]
    assert single_coin[0]<=coin[0]<=coin[1]<=single_coin[1]
    return dict(small=exact,interpolationCDFChecks=len(j),duplicated=duplicated,
                pureFourier=single,coinExact=coin,coinFourier=single_coin)


def run():
    low,high = [mixture_result(F(r)) for r in ('.008900','.008905')]
    assert low['mixture']['riskPico'][1]<UNIT//20<low['perReadMixture']['riskPico'][0]
    assert max(x['riskPico'][1] for x in [*high['components'],high['central']])<UNIT//20<high['mixture']['riskPico'][0]
    random = random_route()
    assert random['lowerPico']>UNIT//20
    rho,field,trim = F('.008917'),F('.85330'),F(12108,10**9)
    choices = [physical(rho,field,h,trim) for h in (0,1)]
    channels = list(zip(choices[0][0],choices[1][0]))
    general = overlap(channels)
    ordinary = bayes_interval(channels)
    assert general['riskPico'][0]>UNIT//20 and ordinary['riskPico'][0]<=UNIT//20
    return dict(shots=N,ticks=[54,72],fixedEarly=NE,fixedLate=NL,negativePrior=['1/2','1/2'],
                fixed=[low,high],randomRoute=random,allSchedules=dict(drift=str(rho),
                negativeField=str(field),trim=str(trim),physical=[x[1] for x in choices],
                early=[[str(p) for p in law] for law in channels[0]],
                late=[[str(p) for p in law] for law in channels[1]],fourier=general,previousMethod=ordinary),
                audit=audit(family(F('.008905'))[0]))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    cli.add_argument('--search',action='store_true',help='run the optional candidate screen only')
    args = cli.parse_args()
    if args.search:
        print(search_witnesses())
        raise SystemExit
    data = run()
    if args.verify:
        # JSON canonicalizes tuples as lists.
        assert json.loads(json.dumps(data))==json.loads(OUT.read_text())
        print('Verified physical laws, batch mixtures, route bounds, and discrete reference calculations.')
    else:
        OUT.write_text(json.dumps(data,indent=2)+'\n')
        print(OUT.name)
