"""Certify an offset to the full-record profile likelihood on saved hard laws."""
import argparse
import json
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from count_risk import FocusedTime, S, integrate_short
from reference_experiment import point_box
from finite_readout import binomial_risk, UNIT


ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'offset-results.json'


def parity_lower(archive):
    # Every equal-prior binary likelihood test is a count threshold. Evaluate
    # at the most widely separated parameters allowed by propagation errors.
    p = (1+F(archive['momentIntervals'][0][0][1]))/2
    q = (1+F(archive['momentIntervals'][1][0][0]))/2
    assert p>q
    n = archive['n']
    # Sign of k log(p/q)+(n-k)log((1-p)/(1-q)), via rational enclosures.
    logs = []
    for a,b in ((p,q),(1-p,1-q)):
        z = (a-b)/(a+b)
        v = 2*sum(z**(2*j+1)/(2*j+1) for j in range(4))
        e = 2*abs(z)**9/(9*(1-z*z))
        logs.append((v-e,v+e))
    l,r = 0,n
    while r-l>1:
        k=(l+r)//2
        low,high = [k*logs[0][i]+(n-k)*logs[1][i] for i in (0,1)]
        if low>0:
            r=k
        else:
            assert high<0
            l=k
    a = binomial_risk(n,p,r)
    b = binomial_risk(n,1-q,n-r+1)
    return dict(optimalCutForSeparatedPair=r,
                bayesLowerPico=floor(UNIT*(a[0]+b[0])/2),
                separatedPairBayesUpperPico=ceil(UNIT*(a[1]+b[1])/2))


def run():
    archive = json.loads((ROOT / 'count-risk-results.json').read_text())
    n = archive['n']
    fit = FocusedTime(F(archive['delta']), 72, 8)
    rows = []
    # Use the least favourable endpoint for each class. Positive decisions
    # increase monotonically with the bonus, including with a fixed tie rule.
    for h, bonus in enumerate((F(14, 100), F(17, 100))):
        scaled = S*S*bonus/n
        assert scaled.denominator == 1
        fit.positive_bonus = int(scaled)
        pad = F(4, 10**6)
        law = [(F(lo)-pad, F(hi)+pad) for lo, hi in archive['momentIntervals'][h]]
        proof = integrate_short(law, fit, h, 128, 8)
        rows.append(dict(h=h, totalLogBonus=str(bonus), momentPadding=str(pad), proof=proof))
        print(rows[-1], flush=True)
    assert max(r['proof']['upperPico'] for r in rows) < 5*10**10
    d = F(archive['delta'])
    bonus = F('.15')
    fit.positive_bonus = int(bonus*S*S/n)
    bias = (F('.005'), F('.005'), F(0))
    model = point_box((d,d),1,72)
    law = [(v+b-e,v+b+e) for (v,e),b in zip(model,bias)]
    proof = integrate_short(law,fit,1,128,8)
    holdout = dict(h=1,fields=[str(d),str(d)],bias=list(map(str,bias)),
                   totalLogBonus=str(bonus),proof=proof)
    print(holdout,flush=True)
    fit.positive_bonus = int(F('.16')*S*S/n)
    law = [(F(lo)-pad,F(hi)+pad) for lo,hi in archive['momentIntervals'][0]]
    tighter = integrate_short(law,fit,0,128,8)
    binary = parity_lower(archive)
    assert max(tighter['upperPico'],rows[1]['proof']['upperPico']) < binary['bayesLowerPico']
    return dict(delta=archive['delta'], budget=n, tick=72, rows=rows, holdout=holdout,
                positiveAt016=tighter,optimalParity=binary)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify', action='store_true')
    args = cli.parse_args()
    data = run()
    if args.verify:
        assert data == json.loads(OUT.read_text())
    else:
        OUT.write_text(json.dumps(data, indent=2)+'\n')
