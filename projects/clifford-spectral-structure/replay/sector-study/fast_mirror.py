"""Compile the 16-state assembly and the cubic harmonic into reusable linear maps."""
from recover import HERE,np,masks,BUDGET
from reflection import STATES,RANK,Decoder,JordanWigner,pairs,solve
from model import spin_bases
from scipy.sparse import csr_matrix
from fractions import Fraction
from operator import itemgetter
from time import perf_counter_ns
import json
import gzip
import random


class Plan:
    def __init__(self,s,method):
        self.words=list(s['terms'])
        self.support=set(self.words)
        self.read=itemgetter(*self.words)
        entries=np.zeros((16,16,len(self.words)))
        for k,word in enumerate(self.words):
            x,z=masks(word)
            if (x&21).bit_count()%2 or (x&42).bit_count()%2: raise ValueError('input mixes the spin-parity sectors')
            for j,state in enumerate(STATES):
                entries[RANK[int(state)^x],j,k]=(-1)**(word.count('Y')//2+(int(state)&z).bit_count())
        self.assembly=csr_matrix(entries.reshape(256,-1))
        if method=='whole16': return
        if method=='spin':
            self.spin_blocks=[]
            arrays=[];self.mult=[]
            for ids,v,mult,_ in spin_bases(STATES,6,dict(sites=[0,1,2,3],phase=0)):
                part=entries[ids[:,None],ids]
                proj=np.einsum('ia,ijk,jb->abk',v,part,v,optimize=True)
                size=v.shape[1]
                arrays.append(proj.reshape(size**2,-1));self.spin_blocks.append(size)
                self.mult.extend([mult]*size)
            self.spin_map=csr_matrix(np.vstack(arrays))
            assert sum(self.mult)==16
            return
        self.pairs=[(0,1),(0,2),(1,2)]
        self.mats=[];self.orders=[]
        for i,j in self.pairs:
            mats=np.zeros((2,3,16,16))
            for spin in (0,1):
                p=1<<(5-2*i-spin);q=1<<(5-2*j-spin)
                for k,st in enumerate(STATES):
                    if bool(st&p)==bool(st&q): mats[spin,0,k,k]=1
                    else:
                        mats[spin,1,k,k]=1
                        mats[spin,2,RANK[int(st)^p^q],k]=(-1)**(int(st)&((p-q)&~q)).bit_count()*(1 if st&p else -1)
            self.mats.append(mats)
            mask=3<<(4-2*j)
            self.orders.append(np.argsort([(int(st)&mask).bit_count()%2 for st in STATES],kind='stable'))
        if method=='known': return
        d=Decoder(JordanWigner(3))
        pq=pairs(3);ij=pairs(len(pq))
        def eri(i,j,k,l):
            ab=[pq.index(tuple(sorted(pair,reverse=True))) for pair in ((i,j),(k,l))]
            return len(pq)+ij.index(tuple(sorted(ab,reverse=True)))
        features=np.zeros((9,len(d.pick)))
        for i in range(3): features[i,pq.index((i,i))]=1
        for k,(i,j) in enumerate(self.pairs):
            a=3-i-j
            for pat,sign in [((i,i,i),1),((i,j,j),-1),((j,i,j),-1),((j,j,i),-1)]:
                features[3+2*k,eri(a,*pat)]+=sign/4
            for pat,sign in [((i,i,j),1),((i,j,i),1),((j,i,i),1),((j,j,j),-1)]:
                features[4+2*k,eri(a,*pat)]+=sign/4
        full=np.zeros((9,len(self.words)))
        idx={w:i for i,w in enumerate(self.words)}
        thin=features@d.decoder
        for i,pick in enumerate(d.pick):
            if d.words[pick] in idx: full[:,idx[d.words[pick]]]=thin[:,i]
        self.features=csr_matrix(full)

    def step(self,s,method,fit=None):
        c=np.asarray(self.read(s['terms']))
        if method=='spin':
            packed=self.spin_map@c
            eig=[];start=0
            for size in self.spin_blocks:
                end=start+size**2
                data=packed[start:end]
                eig.append(data if size==1 else np.linalg.eigvalsh(data.reshape(size,size)))
                start=end
            return np.sort(np.repeat(abs(np.concatenate(eig)),self.mult)),None,None
        h=(self.assembly@c).reshape(16,16)
        if method=='whole16': return np.sort(abs(np.linalg.eigvalsh(h))),None,None
        if method=='auto':
            f=self.features@c
            k=min(range(3),key=lambda k:abs(f[self.pairs[k][0]]-f[self.pairs[k][1]]))
            t=float(np.tan(np.arctan2(f[4+2*k],f[3+2*k])/6))
            fit=(*self.pairs[k],t)
        else:
            k=self.pairs.index(tuple(fit[:2]));t=fit[2]
        cos=(1-t*t)/(1+t*t);sin=2*t/(1+t*t)
        mats=self.mats[k]
        fs=mats[:,0]+cos*mats[:,1]+sin*mats[:,2]
        u=(fs[1]@fs[0])[:,self.orders[k]]
        rot=u.T@h@u
        bound=None
        if method=='auto':
            cross=abs(rot[:8,8:])
            raw=max(cross.sum(0).max(),cross.sum(1).max())
            eps=np.finfo(float).eps
            bound=float(np.nextafter(raw+(1024+16*len(c))*eps*sum(abs(c)),np.inf))
            if bound>BUDGET: return np.sort(abs(np.linalg.eigvalsh(h))),bound,fit
        groups=np.stack((rot[:8,:8],rot[8:,8:]))
        return np.sort(abs(np.linalg.eigvalsh(groups)).ravel()),bound,fit


def main():
    ss=[s for s in json.loads(gzip.decompress((HERE.parent/'geometry-scan/scan.json.gz').read_bytes())) if s['molecule']=='H3+']
    auto=Plan(ss[0],'auto');spin=Plan(ss[0],'spin');records=[];fits=[]
    for s in ss:
        assert auto.support==s['terms'].keys()
        val,b,f=auto.step(s,'auto');fits.append(f)
        exact,es,_,_=solve(s['terms'],(*f,None),True)
        assert exact<=Fraction(b) and b<=BUDGET
        ref=np.sort(abs(np.concatenate(es)))
        spin_error=float(max(abs(spin.step(s,'spin')[0]-ref)))
        assert spin_error<1e-11
        records.append(dict(distance=s['distance'],bound=b,exact=float(exact),delta=float(max(abs(val-ref))),spinError=spin_error))
        assert max(abs(val-ref))<1e-11
    negative=[]
    for i in (0,10,20,41):
        s=ss[i];terms=s['terms'].copy()
        for wire in (2*fits[i][0],2*fits[i][0]+1):
            word='I'*wire+'Z'+'I'*(5-wire)
            terms[word]-=5e-5
        altered=dict(terms=terms)
        vals,b,f=auto.step(altered,'auto')
        exact=solve(terms,(*f,None),True)[0]
        baseline=Plan(altered,'whole16').step(altered,'whole16')[0]
        assert BUDGET<exact<=Fraction(b) and np.array_equal(vals,baseline)
        negative.append(dict(i=i,bound=b,exact=float(exact)))
    rng=random.Random(41833);times={}
    for condition in ('ready','cold'):
        keys=['auto','known','whole16','spin'];times[condition]={k:[] for k in keys}
        for _ in range(15):
            rng.shuffle(keys)
            for method in keys:
                plan=Plan(ss[0],method) if condition=='ready' else None
                row=[]
                for s,fit in zip(ss,fits):
                    t=perf_counter_ns()
                    if plan is None or plan.support!=s['terms'].keys(): plan=Plan(s,method)
                    plan.step(s,method,fit)
                    row.append((perf_counter_ns()-t)/1e6)
                times[condition][method].append(row)
    print({typ:{k:[round(np.median(np.array(v)[:,0]),3),round(np.median(np.sum(v,1)),3)] for k,v in cases.items()}
           for typ,cases in times.items()},'max bound',max(p['bound'] for p in records))
    (HERE/'fast-mirror-results.json').write_text(json.dumps(dict(points=records,negative=negative,times=times),separators=(',',':'))+'\n')


if __name__=='__main__': main()
