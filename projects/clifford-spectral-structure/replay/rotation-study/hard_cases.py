"""Measure the actual failed cross-block norms for alternative angular and tensor starts."""
import json
from time import perf_counter
from common import HERE,NativeSector,SupportLookup,cistring,np,points,rotate
from recovery import clusters
from refine import fit


def seeds(h,g):
    m=len(h)
    j=np.einsum('pqii->pq',g)
    j=j-np.eye(m)*np.trace(j)/m
    scale=np.linalg.norm(h-np.eye(m)*np.trace(h)/m)/np.linalg.norm(j)
    for alpha in (0.,.5,-.5):
        w,q=np.linalg.eigh(h+alpha*scale*j)
        tied=clusters(w)
        angles=np.arange(4)*np.pi/8 if len(tied)>1 and len(tied[0])==2 else [0.]
        for angle in angles:
            u=q.copy()
            if angle:
                c,s=np.cos(angle),np.sin(angle)
                u[:,tied[0]]=u[:,tied[0]]@np.array([[c,-s],[s,c]])
            hh,gg=rotate(h,g,u)
            if len(tied)>1:
                field=gg[tied[0][0],tied[0][0]]
                t=np.eye(m)
                for ix in tied[1:]:
                    _,t[np.ix_(ix,ix)]=np.linalg.eigh(field[np.ix_(ix,ix)])
                hh,gg=rotate(hh,gg,t)
                u=u@t
            yield alpha,float(angle),hh,gg,u


def check(p):
    m=len(p['h']);a,b=p['a'],p['b']
    native=NativeSector(m,a,b)
    tab=SupportLookup(m,*[cistring.make_strings(range(m),k) for k in (a,b)])
    trials=[]
    for alpha,angle,h,g,q in seeds(p['h'],p['g']):
        scores=tab.flip@np.bincount(tab.code,weights=2*abs(np.r_[h.ravel(),g.ravel()]),minlength=tab.code_count)
        for i in np.argsort(scores)[:7]:
            hh,gg,basis=fit(h,g,q,tab.flip[[i]],tab.code)
            lower=native.matrix(hh,gg)
            mat=lower+np.tril(lower,-1).T
            label=tab.flip[i,tab.state]
            cut=mat[np.ix_(label,~label)]
            low=float(np.linalg.norm(cut,axis=0).max())
            high=float(min(np.linalg.norm(cut),max(abs(cut).sum(axis=1).max(),abs(cut).sum(axis=0).max())))
            trials.append(dict(alpha=alpha,angle=angle,mask=int(i+1),lower=low,upper=high))
    return dict(count=len(trials),smallestLower=min(t['lower'] for t in trials),
                smallestUpper=min(t['upper'] for t in trials),trials=trials)


if __name__=='__main__':
    all_results={}
    for group,seq in points().items():
        for p in seq:
            if (group,p['r']) in [('N2',1.2),('O2',2.)]:
                all_results[group]=check(p)
                print(group,all_results[group]['count'],all_results[group]['smallestLower'],all_results[group]['smallestUpper'])
    (HERE/'hard-cases.json').write_text(json.dumps(all_results,indent=1)+'\n')
