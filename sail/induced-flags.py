"""Finite consistency test on all small colored point sets with their internal blocks."""
import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb, lcm, prod
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/".sail-sat"))
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,diags,eye,vstack


def projection(mask,indices):
    return sum(((mask>>v)&1)<<i for i,v in enumerate(indices))


def move(mask,images):
    out=0
    while mask:
        bit=mask&-mask
        out|=images[bit.bit_length()-1]
        mask^=bit
    return out


class Catalog:
    def __init__(self,k):
        self.k=k
        self.pairs=list(combinations(range(k),2))
        self.triples=list(combinations(range(k),3))
        self.pair_index={v:i for i,v in enumerate(self.pairs)}
        self.triple_index={v:i for i,v in enumerate(self.triples)}
        self.edges=[sum(1<<self.pair_index[e] for e in combinations(t,2)) for t in self.triples]
        self.cross=[[sum(1<<self.pair_index[tuple(sorted((v,z)))] for z in t)
                    for v in range(k) if v not in t] for t in self.triples]
        self.maps=[]
        for p in permutations(range(k)):
            pe=[1<<self.pair_index[tuple(sorted(p[v] for v in edge))] for edge in self.pairs]
            pt=[1<<self.triple_index[tuple(sorted(p[v] for v in t))] for t in self.triples]
            self.maps.append((p,pe,pt))

    def patterns(self,root_lookup=False):
        seen=bytearray(1<<len(self.pairs))
        for graph in range(len(seen)):
            if seen[graph]:
                continue
            autos=[]
            for p,pe,pt in self.maps:
                equivalent=move(graph,pe)
                seen[equivalent]=1
                if equivalent==graph:
                    autos.append((p,pe,pt))
            allowed=[]
            for j,e in enumerate(self.edges):
                c=graph&e
                if c not in (0,e):
                    continue
                g=graph if c else ~graph
                if not any(g&x==x for x in self.cross[j]):
                    allowed.append(j)
            marked=[(0,0)]
            for j in allowed:
                marked.extend([(m|(1<<j),used|self.edges[j]) for m,used in marked
                               if not used&self.edges[j]])
            used_masks=set()
            for m,used in marked:
                if m in used_masks:
                    continue
                stabilizer=[]
                for p,pe,pt in autos:
                    tag=move(m,pt)
                    used_masks.add(tag)
                    if tag==m and root_lookup:
                        stabilizer.append((p,pe))
                yield graph,m,used,stabilizer

    def lookup(self,balanced,all_pairs=False):
        mapping={}
        classes=0
        for g,m,covered,aut in self.patterns(True):
            cid=classes
            classes+=1
            er=[(cid,"c" if covered>>i&1 else "e",min(pe[i].bit_length()-1 for _,pe in aut))
                if all_pairs or not (covered>>i&1) else None for i in range(len(self.pairs))]
            vr=[(cid,"v",min(p[v] for p,_ in aut)) for v in range(self.k)] if balanced else []
            for p,pe,pt in self.maps:
                key=(move(g,pe),move(m,pt))
                if key in mapping:
                    continue
                remap=[None]*len(er)
                for i,image in enumerate(pe):
                    remap[image.bit_length()-1]=er[i]
                verts=[None]*len(vr)
                for v in range(len(vr)):
                    verts[p[v]]=vr[v]
                mapping[key]=(remap,verts)
        return mapping,classes


class FlagMoments:
    def __init__(self,child,labeled=False,by_size=False):
        self.labeled=labeled
        self.by_size=by_size
        root=Catalog(child.k-2)
        self.orient={}
        self.aut=[]
        self.types=[]
        self.cache={}
        for g,m,covered,aut in root.patterns(True):
            cid=len(self.aut)
            self.aut.append([([1<<i for i in p],pe) for p,pe in aut])
            self.types.append({})
            for p,pe,pt in root.maps:
                key=(move(g,pe),move(m,pt))
                if key not in self.orient:
                    self.orient[key]=(cid,[1<<p.index(v) for v in range(root.k)],
                                      [1<<pe.index(1<<i) for i in range(len(pe))])
        self.projections=[]
        for x,y in combinations(range(child.k),2):
            keep=[v for v in range(child.k) if v not in (x,y)]
            pp=[child.pair_index[keep[i],keep[j]] for i,j in root.pairs]
            pt=[child.triple_index[keep[i],keep[j],keep[z]] for i,j,z in root.triples]
            ext=[[child.triple_index[tuple(sorted((w,keep[i],keep[j])))] for i,j in root.pairs]
                 for w in (x,y)]
            near=[[child.pair_index[tuple(sorted((v,w)))] for v in keep] for w in (x,y)]
            self.projections.append((pp,pt,ext,near))
        self.entries=[defaultdict(Counter) for _ in self.aut]

    def feature(self,base,near,edges):
        key=(*base,near,edges)
        if key not in self.cache:
            cid,inv,inv_e=self.orient[base]
            near=move(near,inv);edges=move(edges,inv_e)
            orbit=[(move(near,p),move(edges,pe)) for p,pe in self.aut[cid]]
            if self.by_size:
                orbit=[(near.bit_count(),edges.bit_count())]
            elif not self.labeled:
                orbit=[min(orbit)]
            ids=tuple(self.types[cid].setdefault(rep,len(self.types[cid])) for rep in orbit)
            self.cache[key]=(cid,ids)
        return self.cache[key]

    def record(self,g,m,col,others):
        for pp,pt,ext,near in self.projections:
            base=(projection(g,pp),projection(m,pt))
            (cid,left),(_,right)=[self.feature(base,projection(g,v),projection(m,e)) for v,e in zip(near,ext)]
            entries=self.entries[cid]
            for i,j in zip(left,right):
                entries[i,j][col]+=others-1
                entries[j,i][col]+=others-1
                entries[i,i][col]+=1
                entries[j,j][col]+=1

    def matrices(self,ncols):
        mats=[]
        for types,entries in zip(self.types,self.entries):
            d=len(types)
            ii=[];jj=[];vv=[]
            for (i,j),row in entries.items():
                for col,v in row.items():
                    ii.append(i*d+j);jj.append(col);vv.append(v)
            mats.append((d,coo_matrix((vv,(ii,jj)),shape=(d*d,ncols)).tocsr()))
        return mats


class RemainingGram:
    """Nonnegative red and blue row products summed over blocks avoiding a sampled root."""
    def __init__(self,child,n):
        s=child.k-2
        root=Catalog(s)
        self.lookup,_=root.lookup(False,True)
        self.plans=[]
        self.cache={}
        m=n-s
        weights=(2,m,m*(m-1))
        def mask(*edges):
            return sum(1<<child.pair_index[e] for e in set(tuple(sorted(e)) for e in edges))
        for base in combinations(range(child.k),s):
            keep=set(base)
            pp=[child.pair_index[tuple(base[i] for i in e)] for e in root.pairs]
            pt=[child.triple_index[tuple(base[i] for i in t)] for t in root.triples]
            pairs=[]
            for i,j in combinations(base,2):
                adj=[(mask((i,x),(x,j)),8*weights[int(x not in keep)])
                     for x in range(child.k) if x not in (i,j)]
                paths=[(mask((i,x),(x,y),(y,j)),weights[int(x not in keep)+int(y not in keep)])
                       for x in range(child.k) for y in range(child.k) if i!=x and x!=y and y!=j]
                blocks=[(h,weights[sum(x not in keep for x in t)],
                         mask(*((i,x) for x in t)),mask(*((j,x) for x in t)))
                        for h,t in enumerate(child.triples) if i not in t and j not in t]
                pairs.append((adj+paths,blocks))
            self.plans.append((pp,pt,pairs))
        self.edge_bits=child.edges

    def record(self,g,m,ub):
        for ix,(pp,pt,pairs) in enumerate(self.plans):
            er,_=self.lookup[projection(g,pp),projection(m,pt)]
            key=g,ix
            if key not in self.cache:
                info=[]
                for paths,blocks in pairs:
                    row=[-320,-320]
                    for mask,w in paths:
                        if g&mask==mask:
                            row[1]+=w
                        elif g&mask==0:
                            row[0]+=w
                    touched=[]
                    for h,w,left,right in blocks:
                        mask=self.edge_bits[h]
                        if g&mask not in (0,mask):
                            continue
                        c=int(bool(g&mask))
                        adj=g if c else ~g
                        val=w*(2-(adj&left).bit_count())*(2-(adj&right).bit_count())
                        if val:
                            touched.append((1<<h,c,val))
                    info.append((row,touched))
                self.cache[key]=info
            for e,(row,touched) in zip(er,self.cache[key]):
                for c in (0,1):
                    ub["remainingGram",e,c]-=row[c]
                for bit,c,v in touched:
                    if m&bit:
                        ub["remainingGram",e,c]+=v


class ShapeMoments:
    """Conditional finite-population equations for a specified homogeneous block label triple."""
    def __init__(self,child,n,shape):
        values=[8-a for a in shape]
        keys=sorted(set(values))
        diff=[prod(i-a for a in keys) for i in range(len(keys)+1)]
        coeff=[]
        while diff:
            coeff.append(diff[0])
            diff=[b-a for a,b in zip(diff,diff[1:])]
        self.tests=[]
        choices=[("edge",tuple(coeff),0)]+[("block",tuple([0]*j+[1]),sum(comb(v,j) for v in values))
                                                  for j in (2,3)]
        for name,poly,target in choices:
            d=len(poly)-1
            s=child.k-d
            if s<(3 if name=="block" else 2):
                continue
            root=Catalog(s)
            lookup,_=root.lookup(False,True)
            scale=lcm(*(comb(d,j) for j in range(d+1)))
            projections=[]
            for base in combinations(range(child.k),s):
                extra=[v for v in range(child.k) if v not in base]
                pp=[child.pair_index[tuple(base[i] for i in pair)] for pair in root.pairs]
                pt=[child.triple_index[tuple(base[i] for i in t)] for t in root.triples]
                common=[[[child.pair_index[tuple(sorted((x,base[i])))] for i in pair] for x in extra]
                        for pair in root.pairs]
                projections.append((pp,pt,common))
            members=[[root.pair_index[e] for e in combinations(t,2)] for t in root.triples]
            self.tests.append((name,root,lookup,projections,poly,target*scale,scale,n-s,members))

    @staticmethod
    @lru_cache(None)
    def estimate(poly,t,z,m,scale):
        d=len(poly)-1
        return sum(c*comb(t,i-j)*comb(m,j)*comb(z,j)*(scale//comb(d,j))
                   for i,c in enumerate(poly) for j in range(i+1) if i-j<=t and j<=z)

    def record(self,g,m,col):
        for name,root,lookup,projections,poly,target,scale,pop,members in self.tests:
            for pp,pt,fresh in projections:
                base,marks=projection(g,pp),projection(m,pt)
                er,_=lookup[base,marks]
                if name=="block" and not marks:
                    continue
                values=[]
                for i,(x,y) in enumerate(root.pairs):
                    c=(base>>i)&1
                    inside=sum(all(((base>>root.pair_index[tuple(sorted((z,v)))])&1)==c for v in (x,y))
                               for z in range(root.k) if z!=x and z!=y)
                    outside=sum(all(((g>>p)&1)==c for p in e) for e in fresh[i])
                    values.append(self.estimate(poly,inside,outside,pop,scale))
                    if name=="edge":
                        col["shapeEdge",er[i]]+=values[-1]
                if name=="block":
                    for j,ids in enumerate(members):
                        if (marks>>j)&1:
                            key=tuple(sorted(er[i] for i in ids))
                            col["shapeBlock",root.k,key]+=sum(values[i] for i in ids)-target


class SubsetMoments:
    """Gram matrices for unordered extensions of size at least two of an ordered root."""
    def __init__(self,child,length):
        self.length=length
        self.root=child.k-2*length
        self.plans=[]
        self.types=defaultdict(dict)
        self.entries=defaultdict(lambda:defaultdict(Counter))
        self.orbit={}
        shape=Catalog(self.root+length)
        self.maps=[(pe,pt) for p,pe,pt in shape.maps if all(p[i]==i for i in range(self.root))]
        pair_ids=child.pair_index
        triple_ids=child.triple_index
        for root in permutations(range(child.k),self.root):
            outside=tuple(x for x in range(child.k) if x not in root)
            features=[]
            subsets=list(combinations(outside,length))
            family=[set(a) for a in subsets]
            for extra in subsets:
                sample=(*root,*extra)
                features.append(([pair_ids[tuple(sorted(sample[v] for v in p))] for p in shape.pairs],
                                 [triple_ids[tuple(sorted(sample[v] for v in t))] for t in shape.triples]))
            # For a fixed first subset, all second subsets of each overlap are symmetric.
            self.plans.append((features,[[len(a&b) for b in family] for a in family],
                               [pair_ids[tuple(sorted(p))] for p in combinations(root,2)],
                               [triple_ids[tuple(sorted(t))] for t in combinations(root,3)]))
        self.weights=None

    def record(self,g,m,col,n):
        size=self.length
        if self.weights is None:
            total=n-self.root
            scale=lcm(*(comb(size,t) for t in range(size+1)))
            self.weights=[scale*comb(total-size,size-t)//comb(size,t) for t in range(size+1)]
        for features,intersections,rp,rt in self.plans:
            base=projection(g,rp),projection(m,rt)
            types=self.types[base]
            ids=[]
            for pp,pt in features:
                raw=projection(g,pp),projection(m,pt)
                rep=self.orbit.get(raw)
                if rep is None:
                    rep=min((move(raw[0],pe),move(raw[1],pt)) for pe,pt in self.maps)
                    self.orbit[raw]=rep
                ids.append(types.setdefault(rep,len(types)))
            entries=self.entries[base]
            for i,a in enumerate(ids):
                for j,b in enumerate(ids):
                    entries[a,b][col]+=self.weights[intersections[i][j]]

    def matrices(self,columns):
        result=[]
        for base,types in self.types.items():
            size=len(types)
            rows=[];cols=[];values=[]
            for (i,j),freq in self.entries[base].items():
                rows.extend([i*size+j]*len(freq))
                cols.extend(freq.keys())
                values.extend(freq.values())
            result.append((size,coo_matrix((values,(rows,cols)),shape=(size*size,columns)).tocsr()))
        return result


def integer_separation(M,rhs,mats,proof,upper=None,mass_bound=1):
    weights=proof["equalities"]
    assert len(weights)==M.shape[0] and len(proof["squares"])==len(mats)
    scores=[0]*M.shape[1]
    def accumulate(mat,coefficients):
        rowmat=mat.tocsr()
        for i,a in enumerate(coefficients):
            if not a:
                continue
            for j,b in zip(rowmat.indices[rowmat.indptr[i]:rowmat.indptr[i+1]],
                           rowmat.data[rowmat.indptr[i]:rowmat.indptr[i+1]]):
                scores[j]+=a*int(b)
    accumulate(M,weights)
    if upper is not None:
        multipliers=proof["upper"]
        assert len(multipliers)==upper.shape[0] and min(multipliers)>=0
        accumulate(upper,multipliers)
    for (d,mat),squares in zip(mats,proof["squares"]):
        assert all(len(z)==d for z in squares)
        accumulate(mat,[-sum(z[i]*z[j] for z in squares) for i in range(d) for j in range(d)])
    target=sum(w*int(b) for w,b in zip(weights,rhs))
    lower=min(scores) if mass_bound==1 else mass_bound*min(0,min(scores))
    assert lower>target,(lower,target)
    print("exact separation: least column",min(scores),"right-hand side",target,
          "columns",len(scores),flush=True)
    return scores,target


def integer_count_cuts(point,mats,cut_keys):
    fresh=[]
    for index,(d,mat,population) in enumerate(mats):
        gram=(mat@point).reshape(d,d)
        mass=gram.sum()
        if mass<1e-7:
            continue
        gram=gram/mass
        means=population*gram.sum(axis=1)
        proposals=[]
        for size in (1,2,3):
            selected=np.array(list(combinations(range(d),size)),dtype=int)
            if not len(selected):
                continue
            mean=means[selected].sum(axis=1)
            a=np.floor(mean).astype(int)
            second=sum(gram[selected[:,i],selected[:,j]] for i in range(size)
                       for j in range(size))*population**2
            violation=second-(2*a+1)*mean+a*(a+1)
            for at in np.flatnonzero(violation < -1e-5):
                features=tuple(selected[at])
                key=(index,features,int(a[at]))
                if key not in cut_keys:
                    proposals.append((violation[at],key))
        for _,key in sorted(proposals)[:12]:
            cut_keys.add(key)
            _,features,a=key
            z=np.zeros(d,dtype=np.int64)
            z[list(features)]=1
            # (population*z_i-a)*(population*z_j-a-1), symmetrized by G.
            coeff=np.outer(population*z-a,population*z-a-1)
            row=coeff.reshape(-1)@mat
            fresh.append(coo_matrix(-row/np.maximum(1,max(abs(row)))).tocsr())
    return fresh


def semidefinite(M,rhs,mats,iterations,save,integer_rounds,populations,upper,mass_bound=1):
    import scs
    columns=M.shape[1]
    # Each child frequency is scaled up equally to avoid tiny variables.
    scale=columns
    eq_scale=np.asarray(abs(M).max(axis=1).toarray()).ravel()
    blocks=[diags(1/np.maximum(eq_scale,1))@M,-eye(columns)]
    limits=[scale*rhs/np.maximum(eq_scale,1),np.zeros(columns)]
    cones={"z":M.shape[0],"l":columns,"s":[]}
    if upper is not None:
        upper_scale=np.maximum(1,np.asarray(abs(upper).max(axis=1).toarray()).ravel())
        blocks.append(diags(1/upper_scale)@upper)
        limits.append(np.zeros(upper.shape[0]))
        cones["l"]+=upper.shape[0]
    linear_end=len(blocks)
    linear_count=cones["l"]
    for d,mat in mats:
        # SCS packs the lower triangle by column; its vector norm is Frobenius.
        take=[i*d+j for j in range(d) for i in range(j,d)]
        weights=[1 if i==j else 2**0.5 for j in range(d) for i in range(j,d)]
        peak=max(1,abs(mat).max())
        blocks.append(-diags(weights)@mat[take,:]/peak)
        limits.append(np.zeros(len(take)))
        cones["s"].append(d)
    data={"A":vstack(blocks,format="csc"),"b":np.concatenate(limits),"c":np.zeros(columns)}
    cut_keys=set()
    cuts=[]
    for step in range(integer_rounds+1):
        large=columns>3000
        linear={"linear_solver":scs.LinearSolver.CPU_INDIRECT} if large else {}
        result=scs.solve(data,cones,eps_abs=1e-7,eps_rel=1e-7,max_iters=iterations,
                         verbose=large,**linear)
        if step==integer_rounds or result["info"]["status"].lower()!="solved":
            break
        point=result["x"]/scale
        candidates=integer_count_cuts(point,[(d,mat,pop) for (d,mat),pop in zip(mats,populations)],cut_keys)
        if not candidates:
            break
        cuts.extend(candidates)
        cones["l"]=linear_count+len(cuts)
        data["A"]=vstack(blocks[:linear_end]+cuts+blocks[linear_end:],format="csc")
        data["b"]=np.concatenate(limits[:linear_end]+[np.zeros(len(cuts))]+limits[linear_end:])
        print("integer-count round",step+1,"added",len(candidates),"cuts",flush=True)
    info=result["info"]
    print("SCS",info["status"],"iterations",info["iter"],"primal residual",info["res_pri"],
          "dual residual",info["res_dual"],"infeasibility residual",info["res_infeas"],flush=True)
    if save and not cuts and info["status"].lower()=="infeasible":
        dual=result["y"]
        y=dual[:M.shape[0]]/np.maximum(eq_scale,1)
        norm=-float(y@rhs)
        assert norm>0
        unit=1000000
        proof={"equalities":[round(a*unit**2/norm) for a in y],"squares":[]}
        offset=M.shape[0]+columns
        if upper is not None:
            proof["upper"]=[max(0,round(v*unit**2/norm)) for v in
                            dual[offset:offset+upper.shape[0]]/upper_scale]
            offset+=upper.shape[0]
        for d,mat in mats:
            gram=np.zeros((d,d))
            for j in range(d):
                for i in range(j,d):
                    gram[i,j]=gram[j,i]=dual[offset]/(1 if i==j else 2**0.5)
                    offset+=1
            ev,vec=np.linalg.eigh(gram/(norm*max(1,abs(mat).max())))
            proof["squares"].append([[round(v*unit*value**0.5) for v in vec[:,i]]
                                     for i,value in enumerate(ev) if value>0])
        integer_separation(M,rhs,mats,proof,upper,mass_bound)
        Path(save).write_text(json.dumps(proof,separators=(",",":"))+"\n")
    if info["status"].lower().startswith("solved"):
        point=result["x"]/scale
        print("mass",sum(point),"minimum frequency",min(point),
              "maximum equality error",max(abs(M@point-rhs)),
              "minimum Gram eigenvalue", min(np.linalg.eigvalsh((mat@point).reshape(d,d))[0]
                                              for d,mat in mats),flush=True)


def color_folding(child,patterns):
    keys={p:i for i,p in enumerate(patterns)}
    relabel={}
    cols=[]
    for g,m in patterns:
        if g not in relabel:
            complement=g^((1<<len(child.pairs))-1)
            images=[move(complement,pe) for _,pe,_ in child.maps]
            least=min(images)
            relabel[g]=(least,[child.maps[i][2] for i,v in enumerate(images) if v==least])
        h,maps=relabel[g]
        cols.append(keys[h,min(move(m,pt) for pt in maps)])
    assert all(cols[j]==i for i,j in enumerate(cols))
    orbits={min(i,j):None for i,j in enumerate(cols)}
    ids={key:i for i,key in enumerate(orbits)}
    return coo_matrix(([2 if i==j else 1 for i,j in enumerate(cols)],
                       (np.arange(len(cols)),[ids[min(i,j)] for i,j in enumerate(cols)])),
                      shape=(len(cols),len(orbits))).tocsc()


def independent_sign_rows(M,rhs):
    mat=M.tocsr()
    mat.eliminate_zeros()
    mat.sort_indices()
    selected=[]
    seen=set()
    for i,v in enumerate(rhs):
        lo,hi=mat.indptr[i:i+2]
        if lo==hi:
            assert v==0
            continue
        a=mat.data[lo:hi]
        sign=1 if a[0]>0 else -1
        key=(mat.indices[lo:hi].tobytes(),(sign*a).tobytes(),sign*v)
        if key not in seen:
            seen.add(key)
            selected.append(i)
    return mat[selected,:].tocsc(),rhs[selected]


def run(n,k,balanced,rounds,scs_iters=0,labeled=False,extra=False,save=None,replay=None,
        integer_rounds=0,fold=False,codegrees=False,by_size=False,ipm=False,uniform_charge=False,shape=None,
        gram_rows=False,clique_bounds=False,forbid_clique=None,triangle_cap=None,four_cap=None,
        triangle_spectrum=False,lower_moments=False,triangle_exceptions=None,near_neighborhoods=None,
        edge_spectrum=False,pair_cap=None,edge_classes=None):
    if triangle_exceptions is not None:
        assert k==5 and clique_bounds and triangle_cap is None and not triangle_spectrum
        high_count,high_size=triangle_exceptions
        assert high_count>=1 and high_size>=3
    child=Catalog(k+1)
    base=Catalog(k)
    lookup,parents=base.lookup(balanced,codegrees or pair_cap is not None or uniform_charge or clique_bounds or lower_moments)
    moments=FlagMoments(child,labeled,by_size) if (rounds or scs_iters or replay) and not lower_moments else None
    shape_moments=ShapeMoments(child,n,shape) if shape else None
    gram_bounds=RemainingGram(child,n) if gram_rows else None
    lower_codegree=8-max(shape) if shape else 4
    upper_codegree=8-min(shape) if shape else 8
    if pair_cap is not None:
        upper_codegree=min(pair_cap,upper_codegree) if codegrees else pair_cap
        if not codegrees:
            lower_codegree=1
    more=[SubsetMoments(child,i) for i in range(2,(k+1)//2+1)] if extra and not lower_moments else []
    deletions=[]
    for w in range(k+1):
        keep=[v for v in range(k+1) if v!=w]
        pp=[child.pair_index[keep[x],keep[y]] for x,y in base.pairs]
        pt=[child.triple_index[keep[x],keep[y],keep[z]] for x,y,z in base.triples]
        ext=[child.triple_index[tuple(sorted((w,keep[x],keep[y])))] for x,y in base.pairs]
        near=[child.pair_index[tuple(sorted((v,w)))] for v in keep]
        deletions.append((pp,pt,ext,near))
    rows={}
    bounds={}
    urows=[];ucols=[];uvalues=[]
    patterns=[]
    high_witness=[]
    soft_keys=set()
    ii=[];jj=[];vv=[]
    deletion_parent=[];deletion_child=[]
    children=0
    def add(key,j,v):
        if v:
            ix=rows.setdefault(key,len(rows))
            ii.append(ix);jj.append(j);vv.append(v)
    small_cliques=[(q,tuple(base.pair_index[e] for e in combinations(q,2)),
                    tuple(tuple(base.pair_index[tuple(sorted((v,w)))] for v in q)
                          for w in range(k) if w not in q))
                   for size in range(3,min(6,k)+1) for q in combinations(range(k),size)] if clique_bounds else []
    banned_masks=[sum(1<<child.pair_index[e] for e in combinations(q,2))
                  for q in combinations(range(k+1),forbid_clique)] if forbid_clique else []
    four_masks=[(sum(1<<child.pair_index[e] for e in combinations(q,2)),
                [sum(1<<child.pair_index[tuple(sorted((v,w)))] for v in q)
                 for w in range(k+1) if w not in q])
                for q in combinations(range(k+1),4)] if four_cap is not None else []
    for g,m,unused,aut in child.patterns():
        if any(g&e in (0,e) for e in banned_masks):
            continue
        if any((g&mask in (0,mask)) and sum((g&v == v if g&mask else g&v == 0)
               for v in crosses)>four_cap for mask,crosses in four_masks):
            continue
        if triangle_cap is not None:
            if any((g&mask in (0,mask)) and sum((g&v == v if g&mask else g&v == 0)
                    for v in child.cross[i]) > triangle_cap for i,mask in enumerate(child.edges)):
                continue
        if triangle_exceptions is not None:
            high_witness.append(sum((g&mask in (0,mask)) and
                all((g&v==v if g&mask else g&v==0) for v in child.cross[i])
                for i,mask in enumerate(child.edges)))
        if n in (31,33) and k==6 and g in (0,(1<<len(child.pairs))-1):
            continue
        if n in (31,33) and k==6 and m.bit_count()==7:
            continue
        if fold or triangle_spectrum or edge_spectrum:
            patterns.append((g,m))
        col=Counter()
        ub=Counter()
        for pp,pt,ext,near in deletions:
            base_g=sum(((g>>v)&1)<<i for i,v in enumerate(pp))
            base_m=sum(((m>>v)&1)<<i for i,v in enumerate(pt))
            edges,vertices=lookup[base_g,base_m]
            if lower_moments:
                deletion_parent.append(edges[0][0])
                deletion_child.append(children)
            for q,inside,across in small_cliques:
                sign=(base_g>>inside[0])&1
                if not all(((base_g>>e)&1)==sign for e in inside):
                    continue
                cap={3:5 if lower_moments else (n-6)//4,4:3,5:1,6:0}[len(q)]
                if triangle_cap is not None and len(q)==3:
                    cap=min(cap,triangle_cap)
                if four_cap is not None and len(q)>=4:
                    cap=min(cap,four_cap-(len(q)-4))
                seen=sum(all(((base_g>>e)&1)==sign for e in word) for word in across)
                common=all(((g>>near[v])&1)==sign for v in q)
                key=tuple(sorted(edges[e] for e in inside))
                if triangle_exceptions is not None and len(q)==3:
                    cap=2
                    soft_keys.add(("clique",key))
                ub["clique",key]+=seen+(n-k)*common-cap
            for i,key in enumerate(edges):
                if key is not None and key[1]=="e":
                    col[key]+=(n-k)*((m>>ext[i])&1)-1
                if codegrees or pair_cap is not None:
                    x,y=base.pairs[i]
                    color=(base_g>>i)&1
                    common=sum(all(((base_g>>base.pair_index[tuple(sorted((z,v)))])&1)==color
                                    for v in (x,y)) for z in range(k) if z!=x and z!=y)
                    extension=all(((g>>near[v])&1)==color for v in (x,y))
                    value=common+(n-k)*extension
                    ub[key,"upper"]+=value-upper_codegree
                    ub[key,"lower"]+=lower_codegree-value
            if balanced:
                for i,key in enumerate(vertices):
                    deg=sum((base_g>>j)&1 for j,e in enumerate(base.pairs) if i in e)
                    col[key]+=(n-k)*((g>>near[i])&1)-((n-1)//2-deg)
            if uniform_charge:
                for j,t in enumerate(base.triples):
                    if not (base_m>>j)&1:
                        continue
                    key=tuple(sorted(edges[base.pair_index[e]] for e in combinations(t,2)))
                    sign=(base_g>>base.pair_index[t[:2]])&1
                    ext_matches=sum(((g>>near[v])&1)==sign for v in t)
                    internal=[sum(((base_g>>base.pair_index[tuple(sorted((v,x)))])&1)==sign
                                  for v in t) for x in range(k) if x not in t]
                    for h,target in enumerate((6,6,18)):
                        col["charge",key,h]+=(n-k)*(ext_matches==h)+internal.count(h)-target
        if shape_moments:
            shape_moments.record(g,m,col)
        if gram_bounds:
            gram_bounds.record(g,m,ub)
        for key,v in col.items():
            add(key,children,v)
        for key,v in ub.items():
            if v:
                urows.append(bounds.setdefault(key,len(bounds)))
                ucols.append(children);uvalues.append(v)
        add("mass",children,1)
        if moments:
            moments.record(g,m,children,n-k+1)
        for more_moments in more:
            more_moments.record(g,m,children,n)
        children+=1
    M=coo_matrix((vv,(ii,jj)),shape=(len(rows),children)).tocsc()
    rhs=np.zeros(len(rows));rhs[rows["mass"]]=1
    upper=coo_matrix((uvalues,(urows,ucols)),shape=(len(bounds),children)).tocsr() if bounds else None
    print("order",n,"balanced",balanced,"parent size",k,"parent types",parents,
          "child types",children,"rows",len(rows),flush=True)
    mats=moments.matrices(children) if moments else []
    populations=[n-k+1]*len(mats)
    for more_moments in more:
        extra_mats=more_moments.matrices(children)
        mats.extend(extra_mats)
        populations.extend([comb(n-more_moments.root,more_moments.length)]*len(extra_mats))
    if lower_moments:
        from scipy.sparse import block_diag,hstack
        assert k==6 and not triangle_spectrum
        parent_patterns=[(g,m) for g,m,_,_ in base.patterns()]
        assert len(parent_patterns)==parents
        small=FlagMoments(base,labeled,by_size)
        splits=[SubsetMoments(base,i) for i in range(2,k//2+1)] if extra else []
        for j,(g,m) in enumerate(parent_patterns):
            small.record(g,m,j,n-k+2)
            for split in splits:
                split.record(g,m,j,n)
        mats=small.matrices(parents)
        populations=[n-k+2]*len(mats)
        for split in splits:
            block=split.matrices(parents)
            mats.extend(block)
            populations.extend([comb(n-split.root,split.length)]*len(block))
        mats=[(d,hstack([coo_matrix((mat.shape[0],children)),mat],format="csr")) for d,mat in mats]
        deletions=coo_matrix((np.ones(len(deletion_parent),dtype=np.int64),(deletion_parent,deletion_child)),
                             shape=(parents,children)).tocsr()
        M=vstack([hstack([M,coo_matrix((M.shape[0],parents))]),
                  hstack([deletions,-(k+1)*eye(parents,dtype=np.int64)])],format="csc")
        rhs=np.r_[rhs,np.zeros(parents)]
        if upper is not None:
            upper=hstack([upper,coo_matrix((upper.shape[0],parents))],format="csr")
        children+=parents
    if fold:
        mapping=color_folding(child,patterns)
        if lower_moments:
            mapping=block_diag((mapping,color_folding(base,parent_patterns)),format="csc")
        M,rhs=independent_sign_rows(M@mapping,2*rhs)
        if upper is not None:
            upper=(upper@mapping).tocsr()
        mats=[(d,(mat@mapping).tocsr()) for d,mat in mats]
        children=M.shape[1]
        print("after averaging both color orders",M.shape,flush=True)
    mass_bound=2 if lower_moments else 1
    if triangle_exceptions is not None:
        from scipy.sparse import hstack
        witness=coo_matrix([high_witness])
        if fold:
            witness=witness@mapping
        scale=2 if fold else 1
        soft=[i for key,i in bounds.items() if key in soft_keys]
        slack_count=len(soft)
        zeros=lambda r,c: coo_matrix((r,c),dtype=np.int64)
        # For a uniformly sampled parent, sum all positive contributions
        # from exceptional triples before grouping by the rooted row.
        loss=scale*6*comb(5,3)*high_count*(high_size-2)
        augmented=upper.tolil()
        augmented[soft,:]=comb(n,3)*upper[soft,:]
        soft_slacks=coo_matrix(([-loss]*slack_count,(soft,range(slack_count))),
                               shape=(upper.shape[0],slack_count))
        upper=hstack([augmented,soft_slacks],format="csr")
        ones=coo_matrix(np.ones((1,children),dtype=np.int64))
        slack_ones=coo_matrix(np.ones((1,slack_count),dtype=np.int64))
        witness_bound=scale*high_count*comb(high_size,3)
        upper=vstack([upper,hstack([-ones,slack_ones]),
                      hstack([comb(n,6)*witness-witness_bound*ones,zeros(1,slack_count)])],format="csr")
        M=hstack([M,zeros(M.shape[0],slack_count)],format="csc")
        mats=[(d,hstack([mat,zeros(mat.shape[0],slack_count)],format="csr")) for d,mat in mats]
        children=M.shape[1]
        mass_bound=2
    if triangle_spectrum:
        import runpy
        assert k==5 and n in (31,33) and four_cap==1
        extend=runpy.run_path(str(Path(__file__).with_name("triangle-spectrum.py")))["extend"]
        M,rhs,upper,mats=extend(n,child,patterns,mapping if fold else None,M,rhs,upper,mats)
        mass_bound=2
        children=M.shape[1]
        print("with triangle-neighborhood shapes",M.shape,flush=True)
    if near_neighborhoods:
        import runpy
        assert n==33 and k==5 and balanced and fold and clique_bounds and four_cap==1
        assert not triangle_spectrum and not lower_moments and triangle_exceptions is None
        extend=runpy.run_path(str(Path(__file__).with_name("neighborhood-flags.py")))["extend"]
        M,rhs,upper,mats=extend(child,patterns,mapping,M,rhs,upper,mats,near_neighborhoods)
        mass_bound=2
        children=M.shape[1]
    if edge_spectrum:
        import runpy
        assert k==5 and n in (31,33) and four_cap==1 and not near_neighborhoods
        assert triangle_exceptions is None and not lower_moments
        extend=runpy.run_path(str(Path(__file__).with_name("edge-common-spectrum.py")))["extend"]
        M,rhs,upper,mats=extend(n,child,patterns,mapping if fold else None,M,rhs,upper,mats,pair_cap,edge_classes)
        mass_bound+=1
        children=M.shape[1]
        print("with edge common-neighborhood shapes",M.shape,flush=True)
    if replay:
        proof=json.loads(Path(replay).read_text())
        scores,target=integer_separation(M,rhs,mats,proof,upper,mass_bound)
        if triangle_exceptions is not None:
            slopes=[scale*comb(high_size,3)*proof["upper"][-1]]*(children-len(soft))
            slopes.extend(scale*60*(high_size-2)*proof["upper"][i] for i in soft)
            margins=[(mass_bound*score-target-1)//(mass_bound*slope)
                     for score,slope in zip(scores,slopes) if slope]
            if margins:
                print("same integer weights exclude up to",high_count+min(margins),"high triangles",flush=True)
        return
    if scs_iters:
        semidefinite(M,rhs,mats,scs_iters,save,integer_rounds,populations,upper,mass_bound)
        return
    cuts=[]
    for step in range(rounds+1):
        U=coo_matrix(np.asarray(cuts)).tocsr() if cuts else None
        if upper is not None:
            U=vstack([U,upper]) if U is not None else upper
        d=np.zeros(U.shape[0]) if U is not None else None
        result=linprog(np.zeros(children),A_eq=M,b_eq=rhs,A_ub=U,b_ub=d,
                       method="highs-ipm" if ipm else "highs")
        if not result.success:
            print(step,result.message,flush=True)
            return
        if step==rounds:
            print("numerically feasible",step,"cuts",len(cuts),"support",np.count_nonzero(result.x>1e-9),
                  "max equality residual",max(abs(M@result.x-rhs)),flush=True)
            break
        fresh=[]
        for size,mat in mats:
            gram=(mat@result.x).reshape(size,size)
            eig,vec=np.linalg.eigh(gram)
            for j in np.flatnonzero(eig < -1e-7):
                z=np.rint(1000*vec[:,j]).astype(np.int64)
                inequality=-(np.outer(z,z).reshape(-1)@mat)
                if inequality@result.x>1e-5:
                    fresh.append(inequality)
        if not fresh:
            print("no detected negative Gram eigenvalues",step,flush=True)
            break
        cuts.extend(fresh)
        print("round",step+1,"added",len(fresh),"integer Gram cuts",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("order",type=int)
    parser.add_argument("parent",type=int)
    parser.add_argument("--balanced",action="store_true")
    parser.add_argument("--moments",type=int,default=0)
    parser.add_argument("--scs",type=int,default=0,metavar="ITERATIONS")
    parser.add_argument("--labeled",action="store_true")
    parser.add_argument("--all-splits",action="store_true")
    parser.add_argument("--save-certificate")
    parser.add_argument("--replay-certificate")
    parser.add_argument("--integer-rounds",type=int,default=0)
    parser.add_argument("--fold-colors",action="store_true")
    parser.add_argument("--codegrees",action="store_true")
    parser.add_argument("--by-size",action="store_true")
    parser.add_argument("--ipm",action="store_true")
    parser.add_argument("--uniform-charge",action="store_true")
    parser.add_argument("--shape",choices=("003","012","111"))
    parser.add_argument("--gram-rows",action="store_true")
    parser.add_argument("--clique-bounds",action="store_true")
    parser.add_argument("--forbid-clique",type=int,choices=(4,5,6))
    parser.add_argument("--triangle-cap",type=int,choices=(0,1,2,3))
    parser.add_argument("--triangle-exceptions",type=int,nargs=2,metavar=("COUNT","SIZE"),
                        help="at most COUNT monochromatic triangles exceed two own-color neighbors, all with at most SIZE")
    parser.add_argument("--four-cap",type=int,choices=(0,1,2,3))
    parser.add_argument("--near-neighborhoods",type=Path)
    parser.add_argument("--edge-spectrum",action="store_true")
    parser.add_argument("--edge-classes",type=Path,
                        help="nonbalanced order-33 branch, with a certified cover of the codegree-eight cases")
    parser.add_argument("--pair-cap",type=int,choices=range(1,11),
                        help="maximum common neighbors of an edge in its own color")
    parser.add_argument("--triangle-spectrum",action="store_true")
    parser.add_argument("--lower-moments",action="store_true",
                        help="append six-point Gram constraints and exact deletion counts to the seven-point LP")
    o=parser.parse_args()
    if o.balanced:
        assert o.order%4==1
    if o.codegrees or o.uniform_charge or o.shape or o.gram_rows:
        assert o.balanced and o.order==33
    if o.clique_bounds:
        assert o.order in (31,33)
    run(o.order,o.parent,o.balanced,o.moments,o.scs,o.labeled,o.all_splits,
        o.save_certificate,o.replay_certificate,o.integer_rounds,o.fold_colors,o.codegrees,o.by_size,
        o.ipm,o.uniform_charge or bool(o.shape),tuple(map(int,o.shape)) if o.shape else None,o.gram_rows,
        o.clique_bounds,o.forbid_clique,o.triangle_cap,o.four_cap,o.triangle_spectrum,o.lower_moments,
        o.triangle_exceptions,o.near_neighborhoods,o.edge_spectrum,o.pair_cap,o.edge_classes)
