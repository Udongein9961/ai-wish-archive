"""Exact leading bridge power in the flux-sensitive X autocorrelation of an Ising ring with one leaf."""
from collections import deque
from fractions import Fraction
from math import factorial


def order(n,root,active,probe,leaf_active=True):
    """Return the first nonzero bridge power, or None for all-time blindness.

    Ring sites are 0,...,n-1 in cyclic order; the leaf is n. active and probe
    are bit masks (active refers to ring transverse fields only). Ring bonds
    are nonzero; their magnitudes and signs do not enter this calculation.
    """
    if n < 3 or not 0 <= root < n or not 0 <= active < 1<<n or not 0 <= probe < 1<<(n+1):
        raise ValueError('invalid cycle, root, field support or probe')
    # Cut every frozen on-site link and the root link in the 2n-position
    # Majorana ring. What remains is a collection of paths. Swaps within
    # each path can generate every arrangement at fixed occupation.
    cuts = [j for j in range(n) if j==root or not (active>>j)&1]
    paths = []
    for i,site in enumerate(cuts):
        end = cuts[(i+1)%len(cuts)]
        length = 2*((end-site)%n or n)
        occupied = sum((probe>>(((2*site+1+j)%(2*n))//2))&1 for j in range(length))
        paths.append((length,occupied))
    right = cuts.index(root)
    left = (right-1)%len(cuts)
    if any(2*count!=length for j,(length,count) in enumerate(paths) if j not in (left,right)):
        return None
    a,i0 = paths[left]
    joined = left==right
    b,j0 = (0,0) if joined else paths[right]
    initial = (i0,j0,0,0,0)
    target = (a-i0,b-j0,0,0,0)
    parity = ((probe>>root)^(probe>>n))&1
    root_on = bool(active & (1<<root))
    work = deque([(0,initial)])
    distances = {initial:0}
    while work:
        cost,state = work.popleft()
        if distances[state]!=cost:
            continue
        if state==target:
            return cost
        i,j,y,x,bridge = state
        zero = []
        if bridge and leaf_active:
            zero.append((i,j,y,1-x,bridge))
        if root_on:
            # Select the occupations at the two root endpoints. Equal bits
            # may be toggled only on an odd bridge layer, unequal bits on even.
            for l in (0,1):
                r = l if bridge else 1-l
                if joined:
                    if i>=l+r and a-i>=2-l-r:
                        zero.append((i+2-2*(l+r),0,1-y,x,bridge))
                elif i>=l and a-i>=1-l and j>=r and b-j>=1-r:
                    zero.append((i+1-2*l,j+1-2*r,1-y,x,bridge))
        for dest in zero:
            if dest not in distances or cost<distances[dest]:
                distances[dest] = cost
                work.appendleft((cost,dest))
        if parity^y^x:
            dest = (i,j,y,x,1-bridge)
            if dest not in distances or cost+1<distances[dest]:
                distances[dest] = cost+1
                work.append((cost+1,dest))
    return None


def signal_bound(power,t,bond):
    """Uniform unattenuated gap bound, exact for rational inputs in the arithmetic sense."""
    if power is None:
        return Fraction(0)
    return min(Fraction(2), 2*(2*abs(Fraction(t)*Fraction(bond)))**power/factorial(power))


def leaf_order(n,root,frozen):
    """Closed form for X on the leaf. frozen lists the zero-field ring sites."""
    frozen = set(frozen)
    if n<3 or not 0<=root<n or any(not 0<=j<n for j in frozen):
        raise ValueError('invalid ring or frozen site')
    if n%2 or root in frozen or len(frozen)>1:
        return None
    if not frozen:
        return 2
    site = next(iter(frozen))
    d = min((site-root)%n,(root-site)%n)
    return 2*((n+2*d-1)//(2*d))
