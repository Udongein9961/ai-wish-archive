"""Exact bivariate boundary-field jets and continuous-time bounds for a leaf probe."""
from collections import defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import ceil, comb, factorial, floor, lcm

from residual_experiment import model
from residual_arc import UNIT


POWERS=((4,0),(2,2),(0,4))
SINGLE=F(24,25)**2
CHECK_MOD=1000003


def digest(values):
    return sha256(','.join(str(v%CHECK_MOD) for v in values).encode('ascii')).hexdigest()


def pauli_graph(arcs,leaf):
    if leaf not in (0,1):
        raise ValueError('select leaf 0 or 1')
    n,edges,fields,_=model(arcs,0,0,'both')
    probe=1<<(n-2+leaf)
    den=lcm(*(F(w).denominator for w in [*fields,*(v for _,_,v in edges)]))
    mass=sum(map(abs,fields))+sum(abs(v) for _,_,v in edges)
    terms=[((1<<u)|(1<<v),0,int(w*den),int(j==0),0,0)
           for j,(u,v,w) in enumerate(edges) if w]
    terms.extend((0,1<<i,int(w*den),0,0,0) for i,w in enumerate(fields) if w)
    terms.extend([(0,1,den,0,1,0),(0,1<<len(arcs[0][0]),den,0,0,1)])
    @lru_cache(None)
    def moves(label):
        z,x=divmod(label,1<<n)
        return [(label^(u<<n)^v,2*(r-l)*w,flux,i,j) for u,v,w,flux,i,j in terms
                for l,r in [((u&x).bit_count()%2,(v&z).bit_count()%2)] if l!=r]
    return probe,den,mass,moves


def first_paths(probe,moves):
    """Exact reachability with a parity bit for uses of the flipped ZZ bond."""
    start=(probe,0,0,0)
    queue=deque([(start,0)])
    seen={start}
    orders={}
    while queue:
        (label,flux,i,j),depth=queue.popleft()
        if label==probe and flux:
            orders[i,j]=depth
        for dest,_,mark,di,dj in moves(label):
            state=(dest,flux^mark,i+di,j+dj)
            if i+j+di+dj<=4 and state not in seen:
                seen.add(state)
                queue.append((state,depth+1))
    return orders,len(seen)


def integer_moments(probe,moves,depth,sign,powers):
    """Bounded field degrees in ad_H^j P, then [e0^i e1^k] of its squared HS norm."""
    layers={(0,0):{probe:1}}
    tables={power:[int(power==(0,0))] for power in powers}
    allowed={(i,j) for u,v in powers for i in range(u+1) for j in range(v+1)}
    for step in range(1,depth//2+1):
        nxt={key:defaultdict(int) for key in allowed}
        for (i,j),part in layers.items():
            for label,amp in part.items():
                for dest,weight,flux,di,dj in moves(label):
                    target=i+di,j+dj
                    if target in allowed:
                        nxt[target][dest]+=amp*weight*(sign if flux else 1)
        layers={key:{k:v for k,v in part.items() if v} for key,part in nxt.items()}
        for u,v in powers:
            val=0
            for (i,j),part in layers.items():
                other=u-i,v-j
                if (i,j)>other or other not in layers:
                    continue
                right=layers[other]
                val+=(1 if (i,j)==other else 2)*sum(x*right.get(k,0) for k,x in part.items())
            tables[u,v].append(val)
    return tables


def split_half(row):
    """Bernstein subdivision. Return integer rows with denominator multiplied by 2^D."""
    d=len(row)-1
    left=[]; right=[]
    for s in range(d,-1,-1):
        left.append(row[0]<<s)
        right.append(row[-1]<<s)
        row=[u+v for u,v in zip(row,row[1:])]
    return left,right[::-1]


def time_bernstein(mu,t,den,attenuation):
    """Exact Bernstein form on [0,t] of the attenuated even time-moment polynomial."""
    degree=2*(len(mu)-1)
    x=F(t)/den
    p,q=x.as_integer_ratio()
    common=factorial(degree)*q**degree*attenuation.denominator
    factors=[(-1)**j*m*p**(2*j)*q**(degree-2*j)*factorial(degree-2*j)*attenuation.numerator
             for j,m in enumerate(mu)]
    row=[sum(comb(k,2*j)*factors[j] for j in range(k//2+1)) for k in range(degree+1)]
    return row,common


def bounded_curve(mu,t,den,tail,sublevels=2):
    degree=2*(len(mu)-1)
    row,common=time_bernstein(mu,t,den,SINGLE)
    end=F(row[-1],common)
    cells=[row]
    for _ in range(sublevels):
        cells=[half for cell in cells for half in split_half(cell)]
        common<<=degree
    lo=F(min(map(min,cells)),common)-tail
    hi=F(max(map(max,cells)),common)+tail
    first=next((2*j for j,m in enumerate(mu) if m),None)
    return dict(firstTimePower=first,
                firstTimeCoefficient=None if first is None else
                str(SINGLE*F((-1)**(first//2)*mu[first//2],den**first*factorial(first))),
                atT=[floor(UNIT*(end-tail)),ceil(UNIT*(end+tail))],
                atTAtto=[floor(10**18*(end-tail)),ceil(10**18*(end+tail))],
                window=[floor(UNIT*lo),ceil(UNIT*hi)])


def quartic(arcs,leaf,t,tolerance=F(1,10**22)):
    probe,den,mass,moves=pauli_graph(arcs,leaf)
    orders,states=first_paths(probe,moves)
    if any(i+j<4 for i,j in orders):
        raise ValueError('this bound requires the flux difference to vanish below field degree four')
    powers=[power for power in POWERS if power in orders]
    depth=4
    def tail(power):
        return (2*SINGLE*comb(4,power[0])*(2*t)**4/factorial(4)*
                (2*mass*t)**(depth-3)/factorial(depth-3))
    while powers and max(map(tail,powers))>tolerance:
        depth+=2
    tables=[integer_moments(probe,moves,depth,s,powers) for s in (1,-1)] if powers else []
    result={}
    moment_rows={}
    for power in POWERS:
        key=''.join(map(str,power))
        if power not in orders:
            result[key]=dict(firstTimePower=None,firstTimeCoefficient=None,atT=[0,0],atTAtto=[0,0],window=[0,0])
            mu=[0]*(depth//2+1)
        else:
            mu=[a-b for a,b in zip(*(table[power] for table in tables))]
            result[key]=bounded_curve(mu,t,den,tail(power))
            assert result[key]['firstTimePower'] is None or result[key]['firstTimePower']>=orders[power]
        result[key]['shortestPath']=orders.get(power)
        moment_rows[key]=mu
    diag=[sum(x) for x in zip(*moment_rows.values())]
    checks=[digest(moment_rows['40']),digest(moment_rows['04']),digest(diag)]
    return dict(terms=result,degree=depth,visited=states,momentDigests=checks)


def finite_readout(arcs,leaf,e0,e1,t,tol=F(1,10**21)):
    """Whole nonperturbative gap using exact moments of both physical Hamiltonians."""
    probe,den,mass,moves=pauli_graph(arcs,leaf)
    mult=lcm(F(e0).denominator,F(e1).denominator)
    direction=(mult,int(e0*mult),int(e1*mult))
    @lru_cache(None)
    def fixed(q):
        return [(v,w*direction[i+2*j],f,0,0) for v,w,f,i,j in moves(q) if direction[i+2*j]]
    degree=2
    argument=2*(mass+abs(e0)+abs(e1))*t
    while 2*SINGLE*argument**(degree+1)/factorial(degree+1)>tol:
        degree+=2
    tail=2*SINGLE*argument**(degree+1)/factorial(degree+1)
    rows=[integer_moments(probe,fixed,degree,s,[(0,0)])[0,0] for s in (1,-1)]
    mu=[a-b for a,b in zip(*rows)]
    out=bounded_curve(mu,t,den*mult,tail)
    return dict(degree=degree,atTAtto=out['atTAtto'],window=out['window'])
