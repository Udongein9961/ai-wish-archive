"""Uniform bounds for a single ZZ sign flip, from absent edges and field-free cut vertices."""
from fractions import Fraction


def separator_factors(n,edges):
    """List coordinates whose removal makes the target invisible at arbitrary other weights."""
    from probe_screening import sign_symmetry
    blind=sign_symmetry(edges,n)
    if blind:
        return dict(blind=blind,sites=[],edges=[])
    adj=[[] for _ in range(n)]
    for k,(a,b,_) in enumerate(edges):
        adj[a].append((b,k))
        adj[b].append((a,k))
    a,b,_=edges[0]

    def reachable(root,omit_vertex=None,omit_edge=None):
        seen={root}
        stack=[root]
        while stack:
            for node,k in adj[stack.pop()]:
                if node!=omit_vertex and k!=omit_edge and node not in seen:
                    seen.add(node)
                    stack.append(node)
        return seen

    sites=[]
    for u in range(n):
        part=reachable(b if a==u else a,omit_vertex=u)
        allowed=part|{u}
        kept=[e for e in edges if e[0] in allowed and e[1] in allowed]
        if len(kept)<len(edges) and sign_symmetry(kept,n):
            sites.append(u)
    factors=[(0,1)]  # signed difference vanishes at target strength zero
    for k in range(1,len(edges)):
        part=reachable(a,omit_edge=k)
        kept=[e for j,e in enumerate(edges) if j!=k and e[0] in part and e[1] in part]
        if sign_symmetry(kept,n):
            i,j,_=edges[k]
            # On a bridge, switching all X's on one side makes C even in J_k.
            is_bridge=j not in reachable(i,omit_edge=k)
            factors.append((k,2 if is_bridge else 1))
    return dict(blind=None,sites=sites,edges=factors)


def signal_bound(factors,edges,fields,horizon):
    """Exact rational upper bound on unattenuated |C_+ - C_-|, all times up to T."""
    t=Fraction(horizon)
    if t<0:
        raise ValueError("negative horizon")
    if factors['blind']:
        return Fraction(0)
    bound=Fraction(2)
    for i in factors['sites']:
        bound*=min(1,2*t*t*Fraction(fields[i])**2)
    for k,order in factors['edges']:
        w=abs(Fraction(edges[k][2]))
        bound*=min(1,2*t*w if order==1 else 2*t*t*w*w)
    return bound


def select_with_tolerance(n,k,edges,fields,horizon):
    from probe_screening import EPS,solve
    factors=separator_factors(n,edges)
    # alpha is largest for the smallest eligible probe, of size one.
    upper=Fraction(24,25)**2*signal_bound(factors,edges,fields,horizon)
    if upper<=EPS:
        return dict(mask=1,tick=0,count=1,gap=0.,dropped=[],cutoff=None,
                    route='uniform_bound',upper=str(upper))
    return solve('few_routed',n,k,edges,fields,horizon)


def minimum_binary_shots(observed_upper):
    """Necessary shots for <=5% error under either hypothesis with 2% read errors.

    None denotes a zero observable gap (no finite count works). A rational lower
    bound on log(19) keeps the final integer bound conservative at very large N.
    """
    gap=Fraction(observed_upper)
    if gap==0:
        return None
    if gap<0:
        raise ValueError("negative upper bound on the absolute mean gap")
    ratio=Fraction(9,10)
    log_lower=2*sum(ratio**(2*j+1)/(2*j+1) for j in range(96))
    visibility=Fraction(24,25)**2
    required=ratio*log_lower*(1-visibility**2)/gap**2
    return -(-required.numerator//required.denominator)
