"""Spin-adapt each spatial-parity block before its complete eigenvalue solve."""
from collections import defaultdict
from scipy.sparse import coo_matrix
from common import np
from spin import local_spin


class TotalSpin:
    def __init__(self,m,alpha,beta):
        self.template={}
        self.cache={}
        self.pattern=[]
        for a in map(int,alpha):
            for b in map(int,beta):
                phase=(-1)**sum((b&((1<<p)-1)).bit_count() for p in range(m) if a>>p&1)
                self.pattern.append((a&b,a^b,a&~b,phase))

    def build(self,ix):
        groups=defaultdict(list)
        for i,k in enumerate(ix):
            double,single,up,phase=self.pattern[k]
            groups[double,single].append((up,i,phase))
        maps=defaultdict(lambda:[[],[],[],0])
        for (_,single),group in groups.items():
            group.sort()
            key=single.bit_count(),group[0][0].bit_count()
            if key not in self.template:
                self.template[key]=local_spin(*key)
            spin,u=self.template[key]
            assert u.shape[0]==len(group)
            ids=np.array([i for _,i,_ in group])
            sign=np.array([s for _,_,s in group])
            for s in np.unique(spin):
                dst=maps[s]
                block=u[:,spin==s]*sign[:,None]
                i,j=np.nonzero(block)
                dst[0].extend(j+dst[3]);dst[1].extend(ids[i]);dst[2].extend(block[i,j])
                dst[3]+=block.shape[1]
        return [coo_matrix((v,(i,j)),shape=(n,len(ix))).tocsr() for i,j,v,n in maps.values()]

    def values(self,mat,ix):
        key=ix.tobytes()
        if key not in self.cache:
            self.cache[key]=self.build(ix)
        full=mat+np.tril(mat,-1).T
        return np.concatenate([np.linalg.eigvalsh(u@(u@full).T) for u in self.cache[key]])
