"""Check a saved certificate using exact interpolation on every terminal interval."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial
from cluster import FRAME,GRID,np


def polynomial_values_to_bernstein(values):
    # Newton forward differences interpolate exactly on u=0,1/4,1/2,3/4,1.
    diffs=list(values)
    product=[1]
    powers=[F(0)]*5
    for k in range(5):
        for j,v in enumerate(product): powers[j]+=F(v*diffs[0],factorial(k))
        product=[4*a-k*b for a,b in zip([0]+product,product+[0])]
        diffs=[b-a for a,b in zip(diffs,diffs[1:])]
    return [sum(powers[j]*F(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5)]


def chart_witness(h,group,minus,hand,path,row,col,needed):
    if not (0<=row<col<36) or any(bit not in '01' for bit in path): return False
    scale=4*(1<<len(path)); start=4*int(path or '0',2)
    top=[];bottom=[]
    for k in range(5):
        u=2*(start+k)-scale
        den=scale*scale+u*u
        x=hand*(scale*scale-u*u); y=2*scale*u
        def column(i):
            if i==group[0]: return [(group[0],x),(group[1],y)]
            if i==group[1]: return [(group[0],y),(group[1],-x)]
            return [(i,-den if i in minus else den)]
        def term(a,b):
            return sum(h[a,6*i+j]*v*w for i,v in column(b//6) for j,w in column(b%6))
        top.append(term(row,col)-term(col,row))
        bottom.append(2*GRID*den**2)
    # Check either sign of the actual scalar polynomial N - threshold*D.
    for sign in (-1,1):
        values=[sign*v*needed.denominator-needed.numerator*d for v,d in zip(top,bottom)]
        if min(polynomial_values_to_bernstein(values))>0: return True
    return False


def weighted_witness(h,group,minus,weights,needed):
    assert 1<=len(weights)<=5 and all(0<=i<j<36 and isinstance(w,int) for i,j,w in weights)
    # Five different rational unit-circle points, direct exact 5x5 interpolation.
    system=[];norm=sum(abs(w) for _,_,w in weights)
    assert norm>0
    for a,b,d in [(5,12,13),(4,-3,5),(-3,4,5),(-12,-5,13),(0,-1,1)]:
        s=d*np.eye(6,dtype=int)
        s[list(minus),list(minus)]=-d
        s[np.ix_(group,group)]=[[a,b],[b,-a]]
        lift=np.kron(s,s)
        num=0
        for i,j,w in weights:
            num+=w*(h[i]@lift[:,j]-h[j]@lift[:,i])
        system.append([F(1),F(a,d),F(b,d),F(a*a-b*b,d*d),F(2*a*b,d*d),F(num,2*GRID*d*d*norm)])
    for j in range(5):
        k=next(i for i in range(j,5) if system[i][j])
        system[j],system[k]=system[k],system[j]
        system[j]=[x/system[j][j] for x in system[j]]
        for k in range(5):
            if k!=j: system[k]=[x-system[k][j]*y for x,y in zip(system[k],system[j])]
    return abs(system[0][-1])-sum(abs(row[-1]) for row in system[1:])>needed


def verify(exact,record):
    orig,den=exact
    w=np.array(record['frame'],dtype=object)
    if w.shape!=(6,6): raise ValueError('invalid frame')
    eye=np.eye(6,dtype=object)
    defect=F(max(abs(w.T@w-FRAME**2*eye).sum(1)),FRAME**2)
    assert defect<1
    shifted=orig-orig[0,0]*np.eye(36,dtype=object)
    cap=F(max(abs(shifted).sum(1)),den)
    eta=cap*defect*(2+defect)*(1+(1+defect)**2)+F(18,GRID)
    u=np.kron(w,w); divisor=den*FRAME**4
    h=(2*GRID*(u.T@shifted@u)+divisor)//(2*divisor)
    a=sum(h[b::6,b::6] for b in range(6))
    diag=a.diagonal();rho=F(max(abs(a-np.diag(diag)).sum(1)),GRID)
    group=tuple(record['cluster'])
    assert len(group) in (0,2) and len(set(group))==len(group) and all(0<=i<6 for i in group)
    rest=sorted(set(range(6))-set(group))
    radii=abs(h).sum(1)-abs(h.diagonal())
    span=F(max(h.diagonal()+radii)-min(h.diagonal()-radii),2*GRID)
    checked=0
    for key,entry in record['ranks'].items():
        rank=int(key); claim=F(*entry['lower'])
        assert 1<=rank<=3 and claim>=0
        if not claim: continue
        e=claim+eta
        row_sums=[sum(F(GRID,abs(diag[i]-diag[j])) for j in range(6)
                      if i!=j and not(i in group and j in group)) for i in range(6)]
        t=(6*e+rho)*max(row_sums)
        assert t<F(1,2)
        needed=e+4*span*(t+2*t*t)
        weighted=record.get('method')=='weighted'
        if weighted:
            schedules={tuple(c['mask']):c['weights'] for c in entry['witnesses']}
            assert len(schedules)==len(entry['witnesses'])
        else:
            schedules={(tuple(c['mask']),c['hand']):c['leaves'] for c in entry['charts']}
            assert len(schedules)==len(entry['charts'])
        for k in range(len(group)+1):
            if not 0<=rank-k<=len(rest): continue
            for minus in combinations(rest,rank-k):
                if k!=1:
                    indices=set(minus+(group if k else ()))
                    pos=[s for s in range(36) if (s//6 in indices)==(s%6 in indices)]
                    neg=sorted(set(range(36))-set(pos))
                    assert F(max(abs(h[np.ix_(pos,neg)]).ravel()),GRID)>needed
                    continue
                if weighted:
                    assert weighted_witness(h,group,minus,schedules.pop(minus),needed)
                    checked+=1
                    continue
                for hand in (-1,1):
                    end=F(0)
                    for path,i,j in sorted(schedules.pop((minus,hand))):
                        d=1<<len(path);index=int(path or '0',2)
                        assert F(index,d)==end
                        end=F(index+1,d)
                        assert chart_witness(h,group,minus,hand,path,i,j,needed)
                        checked+=1
                    assert end==1
        assert not schedules
    return checked
