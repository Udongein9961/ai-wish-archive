"""Find a spatial mirror in an orbital doublet and audit the resulting 8+8 split."""
from recover import HERE, np, masks, BUDGET
from chemistry import JordanWigner, pairs
import sys
sys.path.insert(0,str(HERE.parent/'orbital-scan'))
from spin import Decoder
from fractions import Fraction
from scipy.sparse import csr_matrix
from time import perf_counter_ns
from statistics import median
import gzip
import json
import random


def doublet_fit(s,d):
    terms=s['terms']
    v=d.decoder@np.fromiter((terms.get(d.words[i],0.) for i in d.pick),float,len(d.pick))
    pq=pairs(3); gij=pairs(len(pq))
    h=np.zeros((3,3));g=np.zeros((3,3,3,3))
    for (i,j),x in zip(pq,v[:len(pq)]): h[i,j]=h[j,i]=x
    for (a,b),x in zip(gij,v[len(pq):]):
        i,j=pq[a];k,l=pq[b]
        for u,vv in [(i,j),(j,i)]:
            for p,r in [(k,l),(l,k)]: g[u,vv,p,r]=g[p,r,u,vv]=x
    i,j=min([(0,1),(0,2),(1,2)],key=lambda pair:abs(h[pair[0],pair[0]]-h[pair[1],pair[1]]))
    single=3-i-j
    grid=np.arange(8)*np.pi/4
    vec=np.zeros((8,3));vec[:,i]=np.cos(grid);vec[:,j]=np.sin(grid)
    cubic=np.einsum('abc,ta,tb,tc->t',g[single],vec,vec,vec)
    a=cubic@np.cos(3*grid)/4;b=cubic@np.sin(3*grid)/4
    theta=np.arctan2(b,a)/3
    return i,j,float(np.tan(theta/2)),float(np.hypot(a,b))


STATES=np.array([s for s in range(64) if (s&21).bit_count()%2 and (s&42).bit_count()%2])
RANK={int(s):i for i,s in enumerate(STATES)}


def matrix(terms,exact):
    out=np.zeros((16,16),dtype=object if exact else float)
    for word,coef in terms.items():
        x,z=masks(word)
        if not coef: continue
        assert (x&21).bit_count()%2==(x&42).bit_count()%2==0
        if exact: coef=Fraction(coef)
        for idx,s in enumerate(STATES):
            sg=(-1)**(word.count('Y')//2+(int(s)&z).bit_count())
            out[RANK[int(s)^x],idx]+=sg*coef
    return out


def orbital_rotation(i,j,t,exact):
    if exact: t=Fraction(t)
    c=(1-t*t)/(1+t*t);sn=2*t/(1+t*t)
    rot=np.eye(16,dtype=int if exact else float)
    for spin in (0,1):
        p=1<<(5-2*i-spin);q=1<<(5-2*j-spin)
        between=(p-q)&~q
        assert p>q
        g=np.zeros((16,16),dtype=object if exact else float)
        for col,s in enumerate(STATES):
            if bool(s&p)==bool(s&q): g[col,col]=1
            else:
                g[col,col]=c
                sign=(-1)**(int(s)&between).bit_count()
                g[RANK[int(s)^p^q],col]=sn*sign*(1 if s&p else -1)
        rot=g@rot
    return rot


def solve(terms,fit,exact,h=None):
    i,j,t,_=fit
    u=orbital_rotation(i,j,t,exact)
    if h is None: h=matrix(terms,exact)
    h=u.T@h@u
    mask=(3<<(4-2*j))
    odd=np.array([(int(s)&mask).bit_count()%2==1 for s in STATES])
    cross=abs(h[np.ix_(odd,~odd)])
    bound=max(max(cross.sum(0)),max(cross.sum(1)))
    blocks=[np.linalg.eigvalsh(np.asarray(h[np.ix_(ix,ix)],float)) for ix in (~odd,odd)]
    return bound,blocks,u,odd


def run():
    points=[s for s in json.loads(gzip.decompress((HERE.parent/'geometry-scan/scan.json.gz').read_bytes())) if s['molecule']=='H3+']
    decoder=Decoder(JordanWigner(3));recs=[];fits=[]
    for s in points:
        fit=doublet_fit(s,decoder);fits.append(fit)
        b,es,u,odd=solve(s['terms'],fit,True)
        assert np.array_equal(u.T@u,np.eye(16,dtype=int))
        ptr,idx,val=s['csr']
        source=csr_matrix((val,idx,ptr),shape=(64,64))[STATES,:][:,STATES].toarray()
        uf=np.asarray(u,float)
        unc=uf.T@source@uf
        ref=np.sort(np.linalg.eigvalsh(source));computed=np.sort(np.concatenate(es))
        err=float(max(abs(ref-computed)))
        separate=max(float(max(abs(np.linalg.eigvalsh(unc[np.ix_(ix,ix)])-vals))) for ix,vals in zip((~odd,odd),es))
        recs.append(dict(distance=s['distance'],orbitals=list(fit[:2]),tanHalf=fit[2],harmonic=fit[3],
                         leakage=float(b),accepted=b<=Fraction(BUDGET),unionError=err,blockError=separate))
    print('doublet mirror',sum(r['accepted'] for r in recs),'/',len(points),'max leakage',max(r['leakage'] for r in recs),flush=True)
    # Falsification: perturb only a spin-independent virtual-orbital energy.
    controls=[]
    for i in (0,10,20,41):
        s=points[i];terms=s['terms'].copy()
        for bit in (2*fits[i][0],2*fits[i][0]+1):
            word='I'*bit+'Z'+'I'*(5-bit)
            terms[word]=terms.get(word,0.)-5e-5
        f=doublet_fit(dict(terms=terms),decoder)
        bound=solve(terms,f,True)[0]
        controls.append(dict(point=s['distance'],leakage=float(bound),accepted=bound<=Fraction(BUDGET)))
    times={}
    methods=['autoExact','knownExact','knownFloat','whole16']
    rng=random.Random(47211)
    for _ in range(3):
        rng.shuffle(methods)
        for name in methods:
            row=[]
            for s,prior in zip(points,fits):
                start=perf_counter_ns()
                if name=='whole16': np.linalg.eigvalsh(matrix(s['terms'],False))
                else:
                    f=doublet_fit(s,decoder) if name=='autoExact' else prior
                    solve(s['terms'],f,name!='knownFloat')
                row.append((perf_counter_ns()-start)/1e6)
            times.setdefault(name,[]).append(row)
    result=dict(points=recs,controls=controls,times=times)
    (HERE/'reflection-results.json').write_text(json.dumps(result,indent=1)+'\n')
    print('controls',controls,'time',{k:round(median(map(sum,ss)),2) for k,ss in times.items()})


if __name__=='__main__': run()
