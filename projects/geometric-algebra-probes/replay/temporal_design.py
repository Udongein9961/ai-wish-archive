"""Whole-trace ambiguity and certified two-time leaf readouts for the 2+4 Ising ring."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor, prod

from leakage_box import DEG_T, HT, SIX, T, extrema, factor, field_cells, raw_node, time_moment, weights
from quartic_leakage import integer_moments, pauli_graph, split_half, time_bernstein
from residual_arc import ALPHA, UNIT
from residual_experiment import model
import numpy as np


BOUND=F(1,200)
OLD_LIMIT=F(20409,20000)


def drawup(cells,den,rate,err):
    """Bounds on sup_{s,t} |d(t)-d(s)|-2*rate*|t-s| using ordered Bernstein controls."""
    degree=len(cells[0])-1
    sizes=degree*len(cells)
    tilt=2*rate*T
    scale=tilt.denominator*sizes
    common=den*scale
    slope=den*tilt.numerator
    upper=lower=0
    for sign in (-1,1):
        low_control=low_endpoint=sign*cells[0][0]*scale
        for k,cell in enumerate(cells):
            row=[sign*v*scale-slope*(k*degree+i) for i,v in enumerate(cell)]
            for v in row:
                upper=max(upper,v-low_control)
                low_control=min(low_control,v)
            for v in (row[0],row[-1]):
                lower=max(lower,v-low_endpoint)
                low_endpoint=min(low_endpoint,v)
    return [max(0,floor(UNIT*(F(lower,common)-2*err))),ceil(UNIT*(F(upper,common)+2*err))]


def trace_witness(delta,levels=7,rates=()):
    """Sup norm and slope of plus(delta,0) minus minus(delta,delta) over the whole window."""
    _,base_den,mass,moves=pauli_graph(SIX,0)
    _,_,_,p=model(SIX,0,0,'both')
    mult=delta.denominator
    scale=base_den*mult
    omega=2*(mass+2*delta)
    D=2
    def tails():
        value=2*ALPHA*(omega*T)**(D+1)/factorial(D+1)
        slope=2*ALPHA*omega*(omega*T)**D/factorial(D)
        return value,slope
    while max(tails())>F(1,10**17):
        D+=2
    rows=[]
    for flux,last in ((1,0),(-1,delta.numerator)):
        amplitudes=(mult,delta.numerator,last)
        @lru_cache(None)
        def fixed(label):
            return [(v,w*amplitudes[i+2*j],f,0,0) for v,w,f,i,j in moves(label) if amplitudes[i+2*j]]
        rows.append(integer_moments(p,fixed,D,flux,[(0,0)])[0,0])
        fixed.cache_clear()
    mu=[u-v for u,v in zip(*rows)]
    row,den=time_bernstein(mu,T,scale,ALPHA)
    cells=[row]
    for _ in range(levels):
        cells=[part for cell in cells for part in split_half(cell)]
        den<<=D
    err,derr=tails()
    max_node=max(max(abs(v[0]),abs(v[-1])) for v in cells)
    maximum=max(max(map(abs,v)) for v in cells)
    speed=F(D*len(cells),den)/T
    deriv_upper=deriv_node=0
    for cell in cells:
        diffs=[abs(y-x) for x,y in zip(cell,cell[1:])]
        deriv_upper=max(deriv_upper,max(diffs))
        deriv_node=max(deriv_node,diffs[0],diffs[-1])
    costs=[]
    for rate in rates:
        excess=drawup(cells,den,F(rate),err)
        residual=F(excess[1],2*UNIT)
        # The midpoint of the two Lipschitz envelopes approximates d to excess/2.
        # This argument requires the whole trace to fit the amplitude budget.
        assert F(maximum,den)+err<=2*BOUND
        impossible=speed*deriv_upper+derr<=2*rate
        log19=sum(2*F(9,10)**(2*j+1)/(2*j+1) for j in range(24))
        required=None if impossible else ceil(F(9,10)*log19*(1-(ALPHA+BOUND)**2)/residual**2)
        costs.append(dict(rate=str(rate),excessPico=excess,impossible=impossible,necessaryShots=required))
    return dict(delta=str(delta),degree=D,subintervals=len(cells),fields=[['delta','0'],['delta','delta']],
                supPico=[floor(UNIT*(F(max_node,den)-err)),ceil(UNIT*(F(maximum,den)+err))],
                slopePico=[floor(UNIT*(speed*deriv_node-derr)),ceil(UNIT*(speed*deriv_upper+derr))],
                atTPico=[floor(UNIT*(F(cells[-1][-1],den)-err)),ceil(UNIT*(F(cells[-1][-1],den)+err))],
                rates=costs)


@lru_cache(None)
def time_rule(t):
    """Exact time evaluation weights and coefficient of an eighth-derivative error bound."""
    t=F(t)
    if not 0<=t<=T:
        raise ValueError('read time must be in [0,T]')
    k=floor(t/HT)
    x=t/HT-k
    if not x:
        return {k:F(1)},F(0)
    offsets=weights(DEG_T)[0]
    rule={}
    for i in offsets:
        w=prod((x-j)/(i-j) for j in offsets if j!=i)
        tick=abs(k+i)
        rule[tick]=rule.get(tick,0)+w
    remainder=abs(prod(x-i for i in offsets))*HT**(DEG_T+1)/factorial(DEG_T+1)
    return rule,remainder


@lru_cache(None)
def read_range(delta,late,early=None,degree=11):
    """Both class ranges of a single mean or the late-minus-early mean at a common field."""
    if early is not None and not F(0)<=early<late:
        raise ValueError('use distinct, ordered read times')
    step=F(1,8)
    blocks,indices,leb=field_cells(delta,step,degree)
    coeff,rem=time_rule(late)
    coeff=coeff.copy()
    field_factor=(2*late)**(degree+1)
    if early is not None:
        other,r=time_rule(early)
        rem+=r
        for k,w in other.items():
            coeff[k]=coeff.get(k,0)-w
        # [H,P] depends only on the two cut ZZ bonds. Its normalized HS norm is sqrt(8)<3.
        # A field derivative of the slope thus also bounds the derivative of the time difference.
        field_factor=min(field_factor+(2*early)**(degree+1),3*(late-early)*field_factor)
    size=max(indices)+1
    data=np.zeros((2,size,size),dtype=object)
    worst=F(0)
    cond=sum(map(abs,coeff.values()))
    for i in indices:
        for j in indices:
            if j>i:
                continue
            means,err,edges,g,masks=raw_node(i*step,j*step,'both',False)
            for h in (0,1):
                v=sum(w*int(means[h,k,0]) for k,w in coeff.items())
                data[h,i,j]=data[h,j,i]=round(v)
            trunc=rem*time_moment(edges,g,masks[0]) if rem else F(0)
            worst=max(worst,UNIT*(err*cond+trunc)+F(1,2))
    pad=UNIT*(1+leb)*factor(degree,step)*field_factor
    total=ALPHA*(pad+leb**2*worst)
    intervals=[]
    for values in data:
        low,high=extrema(blocks,values)
        intervals.append([floor(ALPHA*low-total),ceil(ALPHA*high+total)])
    return dict(classPico=intervals,radiusPico=ceil(total),paramPadPico=ceil(ALPHA*pad),
                fieldPairs=len(indices)*(len(indices)+1)//2,degree=degree)


def variance_cap(interval):
    lo,hi=(F(x,UNIT) for x in interval)
    distance=max(0,lo-BOUND,-hi-BOUND)
    return 1-distance**2


def design(delta,late,early,rate,degree=11):
    """Fixed threshold, two-sided drift penalty and total independent-shot accounting."""
    if rate<0:
        raise ValueError('bias rate must be nonnegative')
    gap=read_range(delta,late,early,degree)
    plus,minus=gap['classPico']
    drift=min(2*BOUND,rate*(late-early))
    orientation=1 if plus[0]-minus[1]>=minus[0]-plus[1] else -1
    high,low=(plus,minus) if orientation==1 else (minus,plus)
    threshold=round(F(high[0]+low[1],2))
    margin=F(min(high[0]-threshold,threshold-low[1]),UNIT)-drift
    row=dict(delta=str(delta),late=str(late),early=str(early),rate=str(rate),gapCertificate=gap,
             thresholdPico=threshold,plusAbove=orientation==1,postDriftSeparationPico=floor(2*UNIT*margin),
             singleModelDrift=str(drift))
    if margin<=0:
        return dict(**row,shots=None)
    # Hoeffding on two independent, fixed-size batches, or Bernstein with class-wise variances.
    equal=ceil(12/margin**2)
    best=(2*equal,equal,equal,'Hoeffding')
    ranges=[read_range(delta,t,None,degree)['classPico'] for t in (late,early)]
    variances=[[variance_cap(item[h]) for item in ranges] for h in (0,1)]
    for i in range(1,64):
        f=F(i,64)
        var=max(v0/f+v1/(1-f) for v0,v1 in variances)
        total=ceil(6*(var+2*margin/(3*min(f,1-f)))/margin**2)
        late_n,early_n=ceil(f*total),ceil((1-f)*total)
        best=min(best,(late_n+early_n,late_n,early_n,'Bernstein'))
    return dict(**row,shots=best[0],lateShots=best[1],earlyShots=best[2],bound=best[3],
                equalHoeffdingShots=equal*2)
