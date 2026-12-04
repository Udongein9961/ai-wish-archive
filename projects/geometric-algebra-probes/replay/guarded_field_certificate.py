"""Cover all field tiles by comparison to the previous three-gate conditional certificate."""
from fractions import Fraction as F
from math import ceil

from likelihood_planes import LOG
from offset_limits import exp_minus_upper
from rounded_probe_experiment import CERTIFIED_CUT,POINT,gates
from split_weight_certificate import B,DELTA,NE,NL,UNIT,bound,frontier,setup,tiles


def threshold_lines(bank,shift):
    lines = []
    for (c0,ci,c2,ck,cj),cost in bank:
        den = -cj*NL
        c = F(2*(NE*c0+NL*c2-cost-5*(NE+NL)-ceil(LOG*shift))+ci*NE+ck*NL,den)-1
        lines.append((c,F(ci*NE,den),F(ck*NL,den)))
    return lines


def difference_pad(lines,ebox,ybox,h):
    lo,hi = max(ybox[0],F('.021')),min(ybox[1],F('.031'))
    if lo>hi:
        return 0
    e,a,m,b,u,v,k,_ = gates(POINT)
    def f(y):
        return a*y-(a-m)*max(0,y-u)-(m-b)*max(0,y-v)
    # Within each knot span both an inner plane and the outer threshold are affine.
    ys = sorted({lo+(hi-lo)*i/8 for i in range(9)}|{y for y in (u,v) if lo<=y<=hi})
    es = [ebox[0]+(ebox[1]-ebox[0])*i/4 for i in range(5)]
    upper = F(0)
    for x0,x1 in zip(es,es[1:]):
        for y0,y1 in (zip(ys,ys[1:]) if len(ys)>1 else [(lo,hi)]):
            corners = [(x,y,e*x-f(y)+F(CERTIFIED_CUT,UNIT)) for x in (x0,x1) for y in (y0,y1)]
            if h==0:
                value = max(c+d*x+z*y-old for c,d,z in lines for x,y,old in corners)
            else:
                value = min(max(old-c-d*x-z*y for x,y,old in corners) for c,d,z in lines)
            upper = max(upper,value)
    # Strict inner positive gate vs inclusive outer positive gate.
    return ceil(UNIT*upper)+1


def field_cover(rho,bank,shift):
    lines = threshold_lines(bank,shift)
    early,pe = tiles(DELTA,54)
    late,pl = tiles(DELTA,72)
    er,yr = F('.028'),F('.0068')
    tail = ceil(2*UNIT*(exp_minus_upper(NE*er**2/2)+exp_minus_upper(NL*yr**2/2)))
    e,a,m,b,u,v,k,middle = gates(POINT)
    setting = setup(e,a,b)
    result = []
    for h in (0,1):
        rows = []
        for t in range(len(early)):
            def interval(net,pad,radius):
                v = net[t,h,1]
                return (F(int(v.min())-int(pad[1]),UNIT)-B-radius,
                        F(int(v.max())+int(pad[1]),UNIT)+B+radius)
            delta = difference_pad(lines,interval(early,pe,er),interval(late,pl,yr),h)
            front = frontier(e,a,b,k,rho,h,5,bias_slices=64,tile_ids=(t,))
            upper = bound(front,h,CERTIFIED_CUT+(1-2*h)*delta,setting,middle=middle,refinement=8)
            rows.append(dict(tile=t,cutPadPico=delta,riskUpperPico=min(UNIT,upper+tail)))
        result.append(rows)
    passed = [[r['tile'] for r in rows if r['riskUpperPico']<UNIT//20] for rows in result]
    return dict(bySign=result,passed=passed,both=sorted(set(passed[0])&set(passed[1])),tailPico=tail)
