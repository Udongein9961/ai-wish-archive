"""Integer matrix-product replay of every deployed rank certificate leaf."""
from fractions import Fraction as F
import json
import numpy as np
from curve_checks import columns
from quadratic_checks import add,dyadic,product,scale,subtract,trans,upper
from projector_bench import HERE
from projector_response import SPAN
from rank_screen import operators,digest


class Replay:
    def __init__(self,h,v):
        self.h,self.v=h,v
        self.he,self.ve=dyadic(h),dyadic(v)
        self.norm=upper(self.ve)
        self.identity=dyadic(np.eye(len(h)))
        rows=[[F(x) for x in row] for row in v]
        rad=[sum(abs(x) for j,x in enumerate(row) if i!=j) for i,row in enumerate(rows)]
        self.spread=max(row[i]+rad[i] for i,row in enumerate(rows))-min(row[i]-rad[i] for i,row in enumerate(rows))
        self.cache={}

    def certify(self,k,l,r,method):
        mid=(l+r)*.5
        if mid not in self.cache:
            d,q=np.linalg.eigh(self.h+mid*self.v)
            q=dyadic(q)
            a=add(self.he,scale(self.ve,F(mid)))
            delta=upper(subtract(product(trans(q),q),self.identity))
            assert delta<F(1,2)
            error=upper(subtract(product(a,q),columns(q,dyadic(d))))+delta*(upper(a)+F(max(abs(d))))
            self.cache[mid]=dict(d=d,q=q,delta=delta,error=error)
        c=self.cache[mid]
        d=c['d']
        offsets=(F(l)-F(mid),F(r)-F(mid))
        reach=max(map(abs,offsets))
        if method=='weyl':
            return F(d[k])-F(d[k-1])-2*c['error']-reach*self.spread
        assert method=='ritz'
        if 'b' not in c:
            c['b']=product(trans(c['q']),product(self.ve,c['q']))
        b,bits=c['b']
        den=1<<bits
        gaps=[]
        for t in offsets:
            lo=[]
            hi=[]
            for i,x in enumerate(d):
                block=b[i,:k] if i<k else b[i,k:]
                rad=F(int(abs(block).sum()-abs(b[i,i])),den)
                center=F(x)+t*F(int(b[i,i]),den)
                (hi if i<k else lo).append(center+(abs(t)*rad if i<k else -abs(t)*rad))
            gaps.append(min(lo)-max(hi))
        return min(gaps)-2*(c['error']+reach*c['delta']*(2+c['delta'])*self.norm)


def audit(proof,checker):
    n=0
    for k,cut in proof['cuts'].items():
        if cut['status']!='separated':
            continue
        last=-SPAN
        for l,r,mode,floor in cut['leaves']:
            assert l==last and l<r
            assert checker.certify(int(k),l,r,mode)>=F(floor)>2*F(proof['eps'])
            last=r
            n+=1
        assert last==SPAN
    return n


def main():
    guard=json.loads((HERE/'rank-guard.json').read_bytes())
    out={}
    for group in ('molecules','graphs'):
        prior=json.loads((HERE/f'rank-frozen-{group}.json').read_bytes())
        data=json.loads((HERE/f'rank-partition-{group}.json').read_bytes())
        for name,h,v,_ in operators(group):
            rec=data[name]
            assert prior[name]['sha256']==rec['sha256']==digest(h,v)
            checker=Replay(h,v)
            count=audit(rec['additional'] or rec['cert'],checker)
            if name in guard['cases']:
                count+=audit(guard['cases'][name]['cert'],checker)
            out[name]=dict(leaves=count,centers=len(checker.cache))
            print(name,count,flush=True)
    crossings=json.loads((HERE/'rank-crossings.json').read_bytes())
    name,h,v,_=next(item for item in operators('graphs') if 'davis' in item[0])
    w=crossings[name]['localized'][0]
    a,b=map(F,w['bracket'])
    assert b-a<=2*F(SPAN)/2**42
    t=float((a+b)/2)
    h=h+t*v
    d,q=np.linalg.eigh(h)
    k=w['k']
    eps=F(data[name]['cert']['eps'])
    tilt=float(eps)*(np.outer(q[:,k-1],q[:,k-1])-np.outer(q[:,k],q[:,k]))
    plus,minus=[np.linalg.eigh(h+sign*tilt)[1] for sign in (1,-1)]
    def jump(k):
        return float(np.linalg.norm(plus[:,:k]@plus[:,:k].T-minus[:,:k]@minus[:,:k].T,2))
    assert jump(k)>.99 and jump(k+1)<1e-6
    out['targeted']=dict(t=t,bracketWidth=float(b-a),gap=float(d[k]-d[k-1]),jump=jump(k),
                         enlargedJump=jump(k+1))
    (HERE/'rank-replay.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
