"""Spin-free integral membership and spin-resolved spectra in an affine sector."""
from fractions import Fraction
from collections import defaultdict
from recover import np, masks, coords, map_terms, BUDGET
from scipy.linalg import qr
from scipy.sparse import coo_matrix, csr_matrix


def states_for(w):
    states = np.array([w['origin']])
    for col in w['columns']:
        states = np.r_[states,states ^ col]
    return states


def conserved(word, states, w):
    x,_ = masks(word)
    return states[coords(x,w['sites'])] ^ int(states[0]) == x


def taper(parent,w):
    states = states_for(w)
    output = defaultdict(float)
    for (word,sg,x),c in zip(map_terms(parent,states,w['sites']),parent.values(),strict=True):
        output[word] += c*(-sg if (x & w['phase']).bit_count()%2 else sg)
    return dict(output)


def spin_bases(states,n,w):
    q=len(w['sites'])
    alpha=sum(2**i for i in range(1,n,2))
    beta=((1<<n)-1)^alpha
    by_number=defaultdict(list)
    for i,s in enumerate(states):
        by_number[(int(s&alpha).bit_count(),int(s&beta).bit_count())].append(i)
    space=set(map(int,states))
    swap=lambda s: ((s&alpha)>>1)|((s&beta)<<1)
    paired=all(swap(s) in space for s in space)
    gauge=np.array([(-1)**(i&w['phase']).bit_count() for i in range(1<<q)])
    for (na,nb),ids in sorted(by_number.items()):
        if paired and na<nb: continue
        members=states[ids]
        # S_- S_+ includes paths through other sectors in the intermediate step.
        raised=defaultdict(list)
        for i,s in enumerate(members):
            for k in range(n//2):
                b=1<<(2*k)
                if s&(3*b)==b: raised[int(s^(3*b))].append(i)
        closed=True
        gram=np.zeros((len(ids),len(ids)))
        for s,js in raised.items():
            gram[np.ix_(js,js)]+=1
            for k in range(n//2):
                b=1<<(2*k)
                if s&(3*b)==2*b and (s^(3*b)) not in space: closed=False
        mult=2 if paired and na!=nb else 1
        ids=np.array(ids)
        if not closed:
            yield ids,np.eye(len(ids)),mult,None
            continue
        mag=(na-nb)/2
        gram[np.diag_indices_from(gram)]+=mag*(mag+1)
        eig,vectors=np.linalg.eigh(gram)
        two_spin=np.rint(np.sqrt(np.maximum(0,1+4*eig))-1).astype(int)
        assert np.max(abs(eig-two_spin*(two_spin+2)/4))<1e-11
        vectors*=gauge[ids,None]
        for k in np.unique(two_spin):
            yield ids,vectors[:,two_spin==k],mult,int(k)


class SectorModel:
    def __init__(self,jw,w):
        states=states_for(w)
        q=len(w['sites'])
        self.identity='I'*q
        keep=np.array([conserved(word,states,w) for word in jw.words])
        # An integral coordinate may be lifted only if its parent commutes with every stabilizer.
        allowed=np.ones(jw.transform.shape[1],bool)
        allowed[jw.transform[~keep].indices]=False
        rows=np.flatnonzero(keep)
        pairs=map_terms([jw.words[i] for i in rows],states,w['sites'])
        all_words=sorted({word for word,_,_ in pairs})
        index={word:i for i,word in enumerate(all_words)}
        signs=[-sg if (x & w['phase']).bit_count()%2 else sg for _,sg,x in pairs]
        projector=coo_matrix((signs,([index[word] for word,_,_ in pairs],np.arange(len(rows)))),
                             shape=(len(all_words),len(rows))).tocsr()
        # The free scalar absorbs the identity component of every other integral.
        available=(projector@jw.transform[rows][:,allowed]).toarray()
        nn=np.any(available!=0,axis=1)
        nn[index[self.identity]]=False
        mat=available[nn]
        self.words=[word for word,take in zip(all_words,nn) if take]
        self.wordset=set(self.words)|{self.identity}
        _,r,cp=qr(mat,pivoting=True,mode='economic')
        self.rank=int(np.count_nonzero(abs(np.diag(r))>1e-11))
        self.integrals=np.flatnonzero(allowed)[cp[:self.rank]].tolist()
        t=mat[:,cp[:self.rank]]
        _,_,rp=qr(t.T,pivoting=True,mode='economic')
        self.pick=rp[:self.rank]
        self.selected=[self.words[i] for i in self.pick]
        self.forward=csr_matrix(t)
        self.inverse=csr_matrix(np.linalg.inv(t[self.pick]))
        self.margin=np.asarray(abs(self.forward).T@(4*np.finfo(float).eps*np.diff(self.forward.indptr)))
        # Synthesize matrix entries once as linear functions of the chosen coordinates.
        X,Z=np.array([masks(word) for word in self.words]).T
        parity=np.array([(-1)**i.bit_count() for i in range(1<<q)])
        ids=np.arange(1<<q)
        phases=np.array([(-1)**(word.count('Y')//2) for word in self.words])
        unique,inverse=np.unique(X,return_inverse=True)
        blocks=np.zeros((len(unique)+1,len(ids),self.rank))
        ranks=np.full(len(ids),len(unique))
        ranks[unique]=np.arange(len(unique))
        for k in range(len(unique)):
            ix=np.flatnonzero(inverse==k)
            blocks[k]=parity[ids[:,None]&Z[ix]]@(phases[ix,None]*t[ix])
        groups=defaultdict(list)
        self.spins=[]
        for ix,v,mult,spin in spin_bases(states,jw.n,w):
            h=blocks[ranks[ix[:,None]^ix],ix[None,:]]
            projected=np.einsum('ia,ijk,jb->abk',v,h,v,optimize=True)
            groups[v.shape[1]].append((projected,mult))
            self.spins.append(spin)
        self.batches=[]
        self.widths=[]
        self.mults=[]
        maps=[]
        for width,items in sorted(groups.items()):
            ii,jj=np.tril_indices(width)
            self.batches.append((len(items),width,ii,jj))
            for tensor,mult in items:
                maps.append(tensor[ii,jj,:])
                self.widths.append(width)
                self.mults.extend([mult]*width)
        assert sum(self.mults)==1<<q
        self.spectral_map=csr_matrix(np.vstack(maps))

    def candidate(self,terms,*,trusted=False):
        c=None
        if trusted:
            sample=np.fromiter((terms.get(w,0.) for w in self.selected),float,self.rank)
        else:
            c=np.fromiter((terms.get(w,0.) for w in self.words),float,len(self.words))
            sample=c[self.pick]
        v=self.inverse@sample
        if trusted: return v,None
        extra=sum(abs(value) for word,value in terms.items() if word not in self.wordset)
        residual=abs(self.forward@v-c).sum()+extra
        bound=np.nextafter((residual+self.margin@abs(v))*(1+8*np.finfo(float).eps*
                           (len(terms)+len(c)+len(v)+1)),np.inf)
        return v,float(bound)

    def exact(self,terms,v):
        residual={w:-Fraction(c) for w,c in terms.items() if w!=self.identity}
        vals=list(map(Fraction,v))
        for i,w in enumerate(self.words):
            begin,end=self.forward.indptr[i:i+2]
            fitted=sum(Fraction(a)*vals[j] for a,j in zip(self.forward.data[begin:end],self.forward.indices[begin:end]))
            residual[w]=residual.get(w,0)+fitted
        return sum(map(abs,residual.values()))

    def spectrum(self,v,offset):
        pieces=[]
        packed=self.spectral_map@v
        start=0
        for count,width,ii,jj in self.batches:
            end=start+count*len(ii)
            if width==1: eig=packed[start:end]
            else:
                blocks=np.empty((count,width,width))
                blocks[:,ii,jj]=packed[start:end].reshape(count,-1)
                eig=np.linalg.eigvalsh(blocks,UPLO='L').ravel()
            pieces.append(eig)
            start=end
        return np.sort(np.repeat(abs(np.concatenate(pieces)+offset),self.mults))
