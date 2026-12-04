"""Single-bond flux response of pure X probes on the transverse-field Ising ring."""
from fractions import Fraction as F
import numpy as np


def ring_order(n,edges):
    """Order the vertices so the target (first input edge) closes the Jordan-Wigner chain."""
    if n<3 or len(edges)!=n:
        return None
    adj=[{} for _ in range(n)]
    for a,b,w in edges:
        if not 0<=a<n or not 0<=b<n or a==b or b in adj[a] or not w:
            return None
        adj[a][b]=adj[b][a]=w
    if any(len(row)!=2 for row in adj):
        return None
    a,b,_=edges[0]
    order=[a]
    prev=b
    while len(order)<n:
        u=order[-1]
        v=next(v for v in adj[u] if v!=prev)
        if v==a:
            return None
        order.append(v)
        prev=u
    if order[-1]!=b:
        return None
    return order,[adj[v][order[(j+1)%n]] for j,v in enumerate(order)]


def ring_budget_bound(n,k):
    """Sharp over cycle parameters and time, including the independent 2% read errors."""
    if n<3 or not 1<=k<=n:
        raise ValueError("invalid cycle size or probe budget")
    return F(0) if n%2 or 2*k<n else 2*F(24,25)**n


def generators(order,bonds,fields,sign):
    """Nonzero oriented entries of the skew Heisenberg generator."""
    n=len(order)
    return ([(2*i,2*i+1,2*fields[v]) for i,v in enumerate(order) if fields[v]]+
            [(2*i+1,2*((i+1)%n),2*w*(sign if i==n-1 else 1)) for i,w in enumerate(bonds)])


def ring_signals(n,edges,fields,masks,times):
    """Return signed C(original)-C(flipped); the nonzero-eligible minors are floating point."""
    cycle=ring_order(n,edges)
    if cycle is None or len(fields)!=n or any(not 0<=m<1<<n for m in masks):
        raise ValueError("need a simple cycle, fields and valid X masks")
    order,bonds=cycle
    times=np.asarray(times,dtype=float)
    result=np.zeros((len(times),len(masks)))
    eligible=[j for j,p in enumerate(masks) if 2*p.bit_count()==n]
    if not eligible:
        return result
    labels=np.arange(2*n)
    rows=np.array([labels[[bool(masks[j]&(1<<order[v//2])) for v in labels]] for j in eligible])
    cols=np.array([labels[[not masks[j]&(1<<order[v//2]) for v in labels]] for j in eligible])
    for sign in (-1,1):
        a=np.zeros((2*n,2*n))
        for i,j,w in generators(order,bonds,fields,sign):
            a[i,j]=float(w)
            a[j,i]=-float(w)
        # iA is Hermitian. exp(At) is real orthogonal in exact arithmetic.
        ev,v=np.linalg.eigh(1j*a)
        for tick,t in enumerate(times):
            rotation=((v*np.exp(-1j*t*ev))@v.conj().T).real
            result[tick,eligible]+=-sign*np.linalg.det(rotation[rows[:,:,None],cols[:,None,:]])
    return result
