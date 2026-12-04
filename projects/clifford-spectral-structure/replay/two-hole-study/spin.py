"""Sparse determinant-to-CSF transform, built locally for each spatial occupation."""
from collections import defaultdict
from itertools import combinations
from scipy.sparse import coo_matrix

from solvers import cistring, np


def local_spin(n, k):
    """In site order S+ flips any singly occupied beta site with coefficient +1."""
    states=sorted(sum(1<<p for p in ix) for ix in combinations(range(n),k))
    raised={s:i for i,s in enumerate(sorted(sum(1<<p for p in ix) for ix in combinations(range(n),k+1)))}
    op=np.zeros((len(raised),len(states)))
    for j,s in enumerate(states):
        for p in range(n):
            if not s>>p&1:
                op[raised[s | (1<<p)],j]=1
    ms=k-n/2
    w,u=np.linalg.eigh(op.T@op)
    spins=np.rint(np.sqrt(1+4*(ms*(ms+1)+w))-1).astype(int)
    assert np.max(abs(w+ms*(ms+1)-spins*(spins+2)/4))<1e-10
    return spins,u


class SpinBlocks:
    def __init__(self,m,b):
        alpha=list(map(int,cistring.make_strings(range(m),m-2)))
        beta=list(map(int,cistring.make_strings(range(m),b)))
        n=len(alpha)*len(beta)
        occ=defaultdict(list)
        for ia,a in enumerate(alpha):
            for ib,d in enumerate(beta):
                phase=(-1)**sum((d&((1<<p)-1)).bit_count() for p in range(m) if a>>p&1)
                occ[a&d,a^d].append((a&~d,ia*len(beta)+ib,phase))
        cache={}
        maps=defaultdict(lambda: ([],[],[],[]))
        for (_,single),members in occ.items():
            members.sort()
            key=single.bit_count(),members[0][0].bit_count()
            if key not in cache:
                cache[key]=local_spin(*key)
            spins,u=cache[key]
            ids=np.array([v[1] for v in members])
            signed=np.array([v[2] for v in members])[:,None]*u
            for s in np.unique(spins):
                rows,cols,data,rep=maps[s]
                block=signed[:,spins==s]
                r,c=np.nonzero(block)
                rows.extend(ids[r]);cols.extend(c+len(rep));data.extend(block[r,c])
                rep.extend([ids[0]]*block.shape[1])
        self.maps=[]
        for spin,(r,c,d,rep) in sorted(maps.items()):
            ut=coo_matrix((d,(c,r)),shape=(len(rep),n)).tocsr()
            self.maps.append((int(spin),ut,np.array(rep)))
        assert sum(u.shape[0] for _,u,_ in self.maps)==n

    def blocks(self,mat,parities):
        # The native kernel writes only the lower triangle. Every projection uses both.
        for i in range(1,len(mat)):
            mat[:i,i]=mat[i,:i]
        labels=np.zeros(len(mat),int)
        for i,ix in enumerate(parities):
            labels[ix]=i
        for _,u,rep in self.maps:
            if not parities:
                yield u @ (u @ mat).T,rep
            else:
                cls=labels[rep]
                for v in np.unique(cls):
                    take=cls==v
                    sub=u[take]
                    yield sub @ (sub @ mat).T,rep[take]

    def values(self,mat,parities):
        return np.sort(np.concatenate([np.linalg.eigvalsh(h) for h,_ in self.blocks(mat,parities)]))
