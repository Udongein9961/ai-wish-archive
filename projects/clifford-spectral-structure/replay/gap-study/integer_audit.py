"""Replay a binary64 witness using integer dot products and rational norm enclosures."""
import argparse
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent


def pack():
    from operators import FILES,blocks,case,matrix,propose
    from certificate import corrected,witness
    from transfer import inputs
    accepted=json.loads((HERE/'corrected.json').read_bytes())
    cases=[(n,case(n),False) for n in FILES]
    cases.extend((n,p,True) for n,p in inputs() if n in accepted and accepted[n]['bound']<=1e-9)
    out={}
    for name,p,second in cases:
        h,g,_,mask,_=propose(p,'raw')
        a,c,b=blocks(matrix(p,h,g),mask)
        x,_,_=witness(a,c,b)
        parts=dict(a=a,c=c,b=b,x=x)
        if second:
            aa,cc,_=corrected(a,c,b,x)
            parts.update(aa=aa,cc=cc)
        for k,v in parts.items():
            out[name+'/'+k]=v
    np.savez_compressed(HERE/'witnesses.npz',**out)


def dyadic(mat):
    data=[float(v).as_integer_ratio() for v in mat.ravel()]
    k=max(d.bit_length()-1 for _,d in data)
    ints=np.array([n<<(k-(d.bit_length()-1)) for n,d in data],dtype=object).reshape(mat.shape)
    return ints,k


def combine(left,right,sign):
    a,i=left
    b,j=right
    k=max(i,j)
    return a*(1<<(k-i))+sign*b*(1<<(k-j)),k


def product(left,right):
    a,i=left
    b,j=right
    return a@b,i+j


def trans(pair):
    return pair[0].T,pair[1]


def sym(pair):
    a,i=pair
    return a+a.T,i+1


def upper(pair):
    a,k=pair
    av=abs(a)
    square=min((a*a).sum(),av.sum(0).max()*av.sum(1).max())
    if not square:
        return Fraction(0)
    return Fraction(isqrt(square<<240)+1,1<<(k+120))


def audit(parts):
    a,c,b,x=[dyadic(parts[k]) for k in ('a','c','b','x')]
    residual=combine(combine(b,product(x,c),-1),product(a,x),1)
    r,s,v=map(upper,(residual,x,b))
    bound=r+s*(v+r)
    if 'aa' in parts:
        aa=combine(a,sym(product(x,trans(b))),-1)
        cc=combine(c,sym(product(trans(x),b)),1)
        rounding=max(upper(combine(dyadic(parts['aa']),aa,-1)),
                     upper(combine(dyadic(parts['cc']),cc,-1)))
        bound=r*(1+s)+s*s*(Fraction(2,3)*(v+r)+2*v)+rounding
    assert bound<Fraction(1,10**9)
    return dict(order=2 if 'aa' in parts else 1,upper=float(bound),upperRational=str(bound),
                residualUpper=float(r),generatorUpper=float(s),couplingUpper=float(v))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--pack',action='store_true')
    if cli.parse_args().pack:
        pack()
    results={}
    with np.load(HERE/'witnesses.npz',allow_pickle=False) as data:
        for name in sorted({k.split('/')[0] for k in data}):
            parts={k.split('/')[1]:data[k] for k in data if k.startswith(name+'/')}
            results[name]=audit(parts)
            print(name,results[name]['upper'],flush=True)
    (HERE/'exact.json').write_text(json.dumps(results,indent=2)+'\n')
