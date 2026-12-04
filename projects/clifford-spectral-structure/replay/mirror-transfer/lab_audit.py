"""Rational audit of the point-group comparator on the 36-state N2 operators."""
import json
from fractions import Fraction
from coupled import HERE, np, assemble, commutator, laboratory, lifted, load, recover


def subspace_reflection(columns):
    v=np.vectorize(Fraction,otypes=[object])(columns)
    a,b=v[:,0],v[:,1]
    aa,ab,bb=a@a,a@b,b@b
    gram_inverse=np.array([[bb,-ab],[-ab,aa]])/(aa*bb-ab*ab)
    reflection=np.eye(len(a),dtype=int)-2*v@gram_inverse@v.T
    assert np.array_equal(reflection@reflection,np.eye(len(a),dtype=int))
    return reflection


def spectral_bounds(cross):
    # Exact integer power certificate after a controlled dyadic rounding of K=[H,R]/2.
    scale=1<<78
    integer=np.vectorize(lambda x:round(x*scale),otypes=[object])(cross)
    error=Fraction(len(cross),2*scale)
    gram=integer.T@integer
    fourth=gram@gram
    eighth=fourth@fourth
    denominator=scale**8
    low=Fraction(max(eighth.diagonal()),denominator)
    high=Fraction(max(abs(eighth).sum(1)),denominator)
    budget=Fraction(1,10**10)
    return dict(lower=float(low)**(1/8)-float(error),upper=float(high)**(1/8)+float(error),
                accepted=high<=(budget-error)**8,excluded=low>(budget+error)**8,
                upperPowerRatio=[high.numerator,high.denominator],
                lowerPowerRatio=[low.numerator,low.denominator],rounding=[error.numerator,error.denominator])


def main():
    records=[]
    for case in load():
        h=assemble(case,True)
        trial=laboratory(case,assemble(case),False)
        columns=trial[4][:,trial[5]<0]
        assert columns.shape==(6,2)
        s=subspace_reflection(columns)
        error=abs(commutator(h,np.kron(s,s)))
        low=max(error.ravel())/2
        high=max(error.sum(1))/2
        record=dict(point=case['point'],lower=float(low),upper=float(high),
                    accepted=high<=Fraction(1,10**10))
        # Revisit a near-boundary decision while preserving the original run and costs.
        if low<Fraction(1,10**10)<high and high<Fraction(3,10**10):
            numerical=assemble(case)
            _,t=recover(numerical,case['pairs'])
            t=Fraction(t)
            anchored=lifted(case['pairs'],(1-t*t)/(1+t*t),2*t/(1+t*t))
            found=laboratory(case,numerical,True)
            tilted=subspace_reflection(found[4][:,found[5]<0])
            record['refined']={name:spectral_bounds(commutator(h,r)/2) for name,r in
                               [('infer',anchored),('labFixed',np.kron(s,s)),('labSearch',np.kron(tilted,tilted))]}
        records.append(record)
    (HERE/'lab-exact.json').write_text(json.dumps(records,indent=1)+'\n')
    print('Rationally verified laboratory reflections:',sum(r['accepted'] for r in records),'/',len(records))


if __name__=='__main__': main()
