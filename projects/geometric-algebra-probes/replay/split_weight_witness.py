"""A three-law obstruction for all affine classifiers of the six original counts."""
from fractions import Fraction as F
from math import ceil,floor

from long_leaf_oracle import nominal,sqrt_interval
from long_leaf_score import B,CUT,DELTA,KNOT,N,PHI,RHO,ROUTE,UNIT,W,moments,point
from offset_limits import exp_minus_upper
from finite_readout import root_down,normal_tail_up
from reference_experiment import point_box
from time_risk import D,cdf,normal_risk


def affine_witness():
    fields = [(DELTA,0),(DELTA,DELTA),(0,0)]
    mixture = F(7,250)
    nominal_rows = [nominal(pt,int(i>0)) for i,pt in enumerate(fields)]
    def quant(x):
        return F(round(float(x)*10**10),10**10)
    centers = [[quant(x) for x in line] for line in nominal_rows]
    da = centers[0][2]-(1-mixture)*centers[1][2]-mixture*centers[2][2]
    late_shift = (F('.000125')-da)/2
    early_shift = min(B-F('.000002'),late_shift+RHO-F('.000002'))
    laws = []
    max_bias = max_drift = F(0)
    for i,((e,j,a,l),pt) in enumerate(zip(centers,fields)):
        s = 1 if i==0 else -1
        actual = (e+s*early_shift,j-s*(B-F('.000001')),a+s*late_shift,F('.021'))
        boxes = [point_box(pt,int(i>0),54)[1],*point_box(pt,int(i>0),72)]
        max_bias = max(max_bias,*(abs(x-m)+r for x,(m,r) in zip(actual,boxes)))
        max_drift = max(max_drift,abs(actual[2]-boxes[2][0]-actual[0]+boxes[0][0])+boxes[2][1]+boxes[0][1])
        law = [ROUTE*(1+k*actual[0])/2 for k in (-1,1)]
        law.extend((1-ROUTE)*(1+sum(int(k)*x for k,x in zip(row,actual[1:])))/4 for row in PHI)
        assert sum(law)==1 and min(law)>0
        laws.append(law)
    assert max_bias<=B and max_drift<=RHO
    p,q,r = laws
    delta = [x-((1-mixture)*y+mixture*z) for x,y,z in zip(p,q,r)]
    chi = sum(d*d/x for d,x in zip(delta,p))
    ratios = [min(y/x for y,x in zip(n,p)) for n in (q,r)]
    divisor = 1+(1-mixture)*sqrt_interval(ratios[0])[0]+mixture*sqrt_interval(ratios[1])[0]
    z = sqrt_interval(N*chi)[1]/divisor
    pmin = min(map(min,laws))
    be = F(4748,10000)/sqrt_interval(N*pmin)[0]
    lower = cdf(-ceil(z*D))[0]-ceil(be*UNIT)
    ne = round(N*ROUTE)
    quotas = [ne]*2+[N-ne]*4
    routes = [ROUTE]*2+[1-ROUTE]*4
    fixed_chi = sum(count*d*d/(x*f) for count,d,x,f in zip(quotas,delta,p,routes))
    fixed_z = sqrt_interval(fixed_chi)[1]/divisor
    min_count = min(count*x/f for law in laws for count,x,f in zip(quotas,law,routes))
    fixed_be = F(5606,10000)/sqrt_interval(min_count)[0]
    fixed = cdf(-ceil(fixed_z*D))[0]-ceil(UNIT*fixed_be)
    assert min(lower,fixed)>UNIT//20
    return dict(mix=str(mixture),laws=[[str(x) for x in law] for law in laws],
                biasUpperPico=ceil(UNIT*max_bias),driftUpperPico=ceil(UNIT*max_drift),
                chiSquaredUpperPico=ceil(UNIT*chi),zUpperPico=ceil(UNIT*z),
                berryEsseenUpperPico=ceil(UNIT*be),riskLowerPico=lower,fixedQuotaLowerPico=fixed)


def old_fixed_check():
    ne = round(N*ROUTE)
    nl = N-ne
    law,late = point(1,0)
    groups = [(ne,ROUTE,law[:2],[-W/ne,W/ne]),
              (nl,1-ROUTE,law[2:],[-(int(j)+W*int(a))/nl for j,a,b in PHI])]
    totals = [CUT*UNIT,CUT*UNIT,0,0,0]
    for n,f,raw,weights in groups:
        row = moments([(p/f,r/f) for p,r in raw],[x*UNIT for x in weights])
        totals = [x+n*y for x,y in zip(totals,row)]
    ml,mh,vl,vh,third = totals
    low,high = normal_risk((floor(ml),ceil(mh),floor(vl),ceil(vh),ceil(third)),5606)
    dist = KNOT-sum(late[1])
    assert dist>0
    outside = ceil(UNIT*exp_minus_upper(nl*dist**2/2))
    assert low-outside>UNIT//20
    return [low-outside,high]


def local_affine():
    e,a = F('.070'),F('.300')
    q = 1-ROUTE
    shift = B*(1+abs(e-a))+min(e,a)*RHO
    lower,upper = [],[]
    for h,pt in ((0,(DELTA,0)),(1,(DELTA,DELTA)),(1,(0,0))):
        early = point_box(pt,h,54)[1]
        j,short,long = point_box(pt,h,72)
        mean = j[0]-e*early[0]+a*short[0]
        err = j[1]+e*early[1]+a*short[1]+shift
        lower.append(mean-err)
        upper.append(mean+err)
    cut = F(round((lower[0]+upper[1])*UNIT/2),UNIT)
    # Absolute caps also hold on these three individual laws by their field enclosures.
    for h,pt in ((0,(DELTA,0)),(1,(DELTA,DELTA)),(1,(0,0))):
        mid,r = point_box(pt,h,72)[2]
        assert abs(mid)+r+B<F('.027')
    var = e*e/ROUTE+(1+a*a+2*a*F('.027'))/q
    mu = max(map(abs,lower+upper))
    vl = e*e/ROUTE+(1+a*a-2*a*F('.027'))/q-mu*mu
    be = F(4748,10000)*(max(e/ROUTE,(1+a)/q)+mu)/root_down(N*vl)
    def small(gap):
        assert gap>0
        return ceil(UNIT*(normal_tail_up(root_down(N*gap**2/var))+be))
    risks = [small(lower[0]-cut),small(cut-upper[1])]
    # Cantelli on the much more distant third field avoids truncation of normal_tail_up.
    g = lower[2]-cut
    assert g>0
    fail = floor(UNIT*(1-var/(var+N*g*g)))
    assert max(risks)<UNIT//20<fail
    return dict(earlyWeight=str(e),lateWeight=str(a),cutPico=int(cut*UNIT),
                oldTwoFieldsRiskUpperPico=risks,zeroNegativeRiskLowerPico=fail)
