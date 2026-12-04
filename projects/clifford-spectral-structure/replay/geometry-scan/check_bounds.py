"""Independent small exact-arithmetic check over arbitrary Pauli supports and partitions."""
import itertools
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scan import CutForms,Layout,compile_projection,projection_bound


def direct_cut(plan,c,cut):
    # Build signed partial permutations column by column, without a Walsh transform.
    h = [[Fraction() for _ in range(plan.size)] for _ in range(plan.size)]
    for k,v in enumerate(c):
        x,z = int(plan.flips[plan.inv[k]]),int(plan.z[k])
        coeff = Fraction(float(v))
        for j in range(plan.size):
            i = j^x
            if cut[i,j]:
                h[i][j] += (-coeff if (j&z).bit_count()%2 else coeff)
    return max(sum(map(abs,row)) for row in h)


def main():
    rng = np.random.default_rng(982017)
    count,checks,strict = 0,0,0
    for n in (2,3,4,5):
        words = [''.join(w) for w in itertools.product('IXYZ',repeat=n) if w.count('Y')%2==0]
        for i in range(40):
            ix = rng.choice(len(words),size=int(rng.integers(1,min(35,len(words))+1)),replace=False)
            vals = rng.choice([-1.,1.],size=len(ix))*np.exp2(rng.integers(-12,3,size=len(ix)))
            terms = {words[j]:float(v) for j,v in zip(ix,vals)}
            p = Layout(dict(terms=terms,n=n))
            groups = rng.integers(0,int(rng.integers(1,2**n+1)),size=p.size)
            cut = groups[:,None]!=groups
            c = p.coefficients(dict(terms=terms))
            forms = CutForms(p,cut)
            projection = compile_projection(p,c,cut)
            for update in (c,np.nextafter(c,np.inf),c*rng.uniform(-4,4,size=len(ix))):
                exact = direct_cut(p,update,cut)
                for b in (forms.bound(update),projection_bound(projection,update)):
                    assert exact<=Fraction(b),(n,i,float(exact),b)
                    checks += 1
                strict += exact==0
            count += 1
    out = dict(seed=982017,partitions=count,coefficientVectors=count*3,
               rationalBoundChecks=checks,zeroCrossRowSums=strict)
    print(out)
    Path(__file__).with_name('bounds-check.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
