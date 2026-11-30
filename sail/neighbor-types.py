"""Degree-class block relaxation with an integer neighborhood-type hull at each center."""
import argparse
import itertools
import json
import math
import runpy
from functools import lru_cache
from pathlib import Path

base=runpy.run_path(str(Path(__file__).with_name("degree33-blocks.py")))
import numpy as np
from scipy.sparse import bmat,coo_matrix,csr_matrix


def extremal(n):
    # The bounds floor(n^2/9) handle the small exceptional orders too.
    q,r=divmod(n,3)
    if n<9:
        return n*n//9
    return (q*q,q*q+1,q*q+q)[r]


def compositions(bounds,total):
    if len(bounds)==1:
        if 0<=total<=bounds[0]:
            yield (total,)
        return
    for x in range(max(0,total-sum(bounds[1:])),min(bounds[0],total)+1):
        for rest in compositions(bounds[1:],total-x):
            yield (x,*rest)


def allowed_u(S,g,R,a,other_degrees,other_counts):
    # e=(3S-u)/2, H=(S-u)/2, z=R-a-H-u >= 0.
    hmax=extremal(2*g)-int(2*g in (12,18))
    maximum_edges=sum(n*min(2*g-2,2*d) for n,d in zip(other_counts,other_degrees))//2
    lo=max(0,S-2*hmax,3*S-2*maximum_edges)
    hi=min(S,2*(R-a)-S,3*S-2*g*(g-1))
    if g%2==0:
        lo=max(lo,2*g*g-3*S)
    return lo+(S-lo)%2,hi-(hi-S)%2


def packing_test(paths,eight_bound=False,eight_profit=False,native_profit=(),frontier_paths=(),native_counts=(),high_sample_profit=(),native_min_deficit=()):
    catalogs={}
    frontiers={}
    for path in frontier_paths:
        data=json.loads(path.read_text());size=data["pairs"]
        assert size not in frontiers
        frontiers[size]=data["threshold"],{int(d):h for d,h in data["best"].items()}
    for path in paths:
        table=json.loads(path.read_text());s=table["pairs"];best=table["best"]
        catalog=catalogs.setdefault(s,({},[-1]*len(best)))
        for m in table["masks"]:
            assert m not in catalog[0];catalog[0][m]=True
        for i,h in enumerate(best):catalog[1][i]=max(catalog[1][i],h)
        assert table["maximum"]==13
    expected={3:2,4:3,5:7,6:16,7:54,8:243}
    hulls=[]
    for k,(masks,ys) in catalogs.items():
        assert len(masks)==expected[k]
        hull=[]
        for x,y in enumerate(ys):
            if y<0:continue
            while len(hull)>=2:
                (a,b),(c,d)=hull[-2:]
                if (d-b)*(x-c)>(y-d)*(c-a):break
                hull.pop()
            hull.append((x,y))
        hulls.append((k,ys,hull))
    @lru_cache(None)
    def accepts(s,d,h):
        if d<0 or d>s*(s-1) or h<0:return False
        if any(s==size and d<minimum for size,minimum in native_min_deficit):return False
        if any(s==size and h-d>profit for size,profit in native_profit):return False
        if any(s==size and h>cap for size,cap in native_counts):return False
        if s in frontiers:
            threshold,capacity=frontiers[s]
            if h-d>=threshold and h>capacity.get(d,-1):return False
        if (eight_bound or eight_profit) and s>=8:
            if eight_bound and 56*h>18*math.comb(s,3):return False
            if 56*h*math.comb(s,2)>math.comb(s,3)*(8*math.comb(s,2)+28*d):return False
        for minimum,cap in high_sample_profit:
            if s>=max(8,minimum) and 56*h*math.comb(s,2)>math.comb(s,3)*(cap*math.comb(s,2)+28*d):
                return False
        for k,ys,hull in hulls:
            if k>s:continue
            if k==s:
                if h>ys[d]:return False
                continue
            dx=d*math.comb(k,2);den=math.comb(s,2)
            if not hull[0][0]*den<=dx<=hull[-1][0]*den:return False
            for (l,a),(r,b) in zip(hull,hull[1:]):
                if l*den<=dx<=r*den:
                    if (r-l)*h*math.comb(k,3)*den>(a*(r-l)*den+(b-a)*(dx-l*den))*math.comb(s,3):return False
                    break
        return True
    return accepts


def opposite_star_lower(order,k,k_neighbor,profit,deficit=0):
    per_leaf=(k-1)//2
    assert per_leaf>0
    hits=max(0,-((-profit)//per_leaf),-((-(2*profit+deficit))//(k-1)))
    return max(1,order-2-2*k-2*k_neighbor+hits)


@lru_cache(maxsize=16000)
def clique_star_lower(order,k,j,profit,deficit):
    # The true red graph on the hit set is K5-free, since p is red to every leaf.
    assert order in (31,33)
    lower=opposite_star_lower(order,k,j,profit,deficit)
    for hits in range(max(0,lower-(order-2-2*k-2*j)),2*k+1):
        q,r=divmod(hits,4)
        inside=4*math.comb(q,2)+r*q
        loss=max(0,(hits-3)//2,(inside+2)//3)
        if 2*profit+deficit+loss+max(0,inside-deficit)<=(k-1)*hits:
            return max(1,order-2-2*k-2*j+hits)
    return order


@lru_cache(maxsize=10000)
def observer_capacity(k, groups):
    # Index by the total own-color codegree at the root, maximize its observer incidence sum.
    values={0:0}
    for degree,count,lo,hi in groups:
        scores=[(w,(2*degree-1-w)*(2*k-1-w)) for w in range(lo,hi+1)]
        for _ in range(count):
            next_values={}
            for total,value in values.items():
                for w,score in scores:
                    if value+score>next_values.get(total+w,-1):next_values[total+w]=value+score
            values=next_values
    return values


def extend(N,G,cols,E,U,b,d,gram=False,saturated_triangle=False,packed=None,dense_thirteen=False,maximum_w=None,full_types=False,eight_only_equal=False,perfect_envelope=None,endpoint_caps=None,balanced_hit_cap=None,star_profit=False,degree_triangles=False,exact_transport=False,block_views=False,capture_roots=None,near_codegree_floor=True):
    order=sum(N.values())
    t=(order-1)//2
    red=sum(i*N[i] for i in G)//3
    blue=order*(order-1)//6-red
    old=len(cols)+2*len(G)
    rows=[]; jj=[]; vv=[]; targets=[]
    cuts=[]; cut_j=[]; cut_v=[]; caps=[]
    pair_types=list(itertools.combinations_with_replacement(range(len(G)),2))
    pair_w={}
    margins={}
    star_intervals={}
    roots=[]
    if degree_triangles or exact_transport or block_views:assert star_profit and order in (31,33)
    def entry(r,j,v):
        if v:
            rows.append(r); jj.append(j); vv.append(v)
    def cut(terms):
        i=len(caps); caps.append(0)
        for j,v in terms:
            if v:
                cuts.append(i);cut_j.append(j);cut_v.append(v)
    if saturated_triangle:
        assert order==31 and N.get(5)==3
    if eight_only_equal:assert order==31 and maximum_w==8
    if endpoint_caps:assert maximum_w is not None
    def bound_w(x,y):
        cap=7 if eight_only_equal and (x,y)!=(8,8) else maximum_w
        if endpoint_caps:cap=min(cap,endpoint_caps.get(tuple(sorted((x,y))),cap))
        return min(x,y) if cap is None else min(x,y,cap)
    col=old
    targets.extend([0]*(len(pair_types)+2*len(G)))
    def triangle_equation(i,c):
        return len(pair_types)+2*G.index(i)+c
    for j,(c,triple) in enumerate(cols):
        if saturated_triangle and triple.count(5)>=2 and (not c or triple.count(5)==3):
            cut([(j,1)])
        degrees=[i if c else t-i for i in triple]
        codegrees=[]
        for num,(h,k) in enumerate(pair_types):
            i1,i2=G[h],G[k]
            count=(triple.count(i1)*triple.count(i2) if h!=k else math.comb(triple.count(i1),2))
            if not count: continue
            codegrees.append(col)
            if gram or star_profit: pair_w.setdefault((h,k,c),[]).append(col)
            upper=bound_w(i1,i2) if c else bound_w(t-i1,t-i2)
            if dense_thirteen:upper=min(upper,8)
            if maximum_w is not None:upper=min(upper,maximum_w)
            cut([(col,1),(j,-count*upper)])
            cut([(col,-1),(j,count)])
            if saturated_triangle and c and i1==i2==5:
                cut([(col,-1),(j,5*count)])
            entry(num,col,-1)
            if not c:
                entry(num,j,-count*(2*i1+2*i2-(order-2)))
            for i in (i1,i2):
                entry(triangle_equation(i,c),col,1)
            col+=1
        cut([(v,-1) for v in codegrees]+[(j,2*sum(degrees)-order)])
        cut([(v,1) for v in codegrees]+[(j,-sum(degrees))])
    for a in G:
        g=t-a
        bounds=tuple(N[i]-int(i==a) for i in G)
        # Mass, red neighbors by class, and the two witness counts.
        start=len(targets)
        targets.extend([N[a]]+[0]*(len(G)+2))
        for j,(color,triple) in enumerate(cols):
            if color==1:
                for h,i in enumerate(G):
                    entry(start+1+h,j,-triple.count(a)*(triple.count(i)-int(i==a)))
        for color in (0,1):
            entry(start+1+len(G)+color,len(cols)+2*G.index(a)+color,-1)
        first=col
        for R in compositions(bounds,2*a):
            if saturated_triangle and a==5 and R[G.index(5)]!=2:
                continue
            B=tuple(m-r for m,r in zip(bounds,R))
            if dense_thirteen:
                cap=18 if order==31 else 19
                if any(r and a+i>cap or bl and 2*t-a-i>cap for i,r,bl in zip(G,R,B)):continue
            Fr=sum(i*v for i,v in zip(G,R))
            Fb=sum((t-i)*v for i,v in zip(G,B))
            sR,sB=2*red-Fr,2*blue-Fb
            total=order-1+4*a*g-Fr-Fb
            lr,hr=allowed_u(sR,g,red,a,G,B)
            lb,hb=allowed_u(sB,a,blue,g,[t-i for i in G],R)
            low,high=max(lr,total-hb),min(hr,total-lb)
            if (sR+sB-total)%2:
                continue
            if low>high:
                continue
            if packed or maximum_w is not None:
                allowed=[]
                upperA=sum(v*bound_w(a,i) for v,i in zip(R,G)) if maximum_w is not None else None
                upperB=sum(v*bound_w(g,t-i) for v,i in zip(B,G)) if maximum_w is not None else None
                if balanced_hit_cap is not None and a==8:
                    assert order==33 and maximum_w==8
                    balanced_classes,limit,both_colors=balanced_hit_cap
                    red_special=sum(v for v,i in zip(R,G) if i in balanced_classes and bound_w(a,i)==8)
                    blue_special=sum(v for v,i in zip(B,G) if t-i in balanced_classes and bound_w(g,t-i)==8)
                near=near_codegree_floor and order==31 and set(G)<={7,8}
                lowerA=sum(v*(2+int(a==8)+int(i==8)) for v,i in zip(R,G)) if near else 2*a
                lowerB=sum(v*(2+int(g==8)+int(t-i==8)) for v,i in zip(B,G)) if near else 2*g
                if star_profit:
                    assert maximum_w is not None
                    by_ur={}
                for ur in range(low,high+1,2):
                    ub=total-ur
                    db=(3*sR-ur)//2-g*(g-1);da=(3*sB-ub)//2-a*(a-1)
                    if maximum_w is not None and not (lowerA<=2*(a*a-da)<=upperA and lowerB<=2*(g*g-db)<=upperB):continue
                    if star_profit:
                        star=[]
                        for c,counts,opp,P,delta in ((0,B,a,a*(a-1)-sB,da),(1,R,g,g*(g-1)-sR,db)):
                            lower=clique_star_lower if star_profit==2 else opposite_star_lower
                            lows=[lower(order,opp,i if c==0 else t-i,P,delta) for i in G]
                            highs=[bound_w(g,t-i) if c==0 else bound_w(a,i) for i in G]
                            star.append(([v*x for v,x in zip(counts,lows)],[v*x for v,x in zip(counts,highs)]))
                        if any(x>y for lows,highs in star for x,y in zip(lows,highs)):continue
                        if sum(star[1][0])>2*(a*a-da) or sum(star[0][0])>2*(g*g-db):continue
                        if star_profit==2:
                            possible=True
                            for c,counts,k,D,inside,other in ((0,B,g,db,(sR-ur)//2,a),(1,R,a,da,(sB-ub)//2,g)):
                                ls,hs=star[c]
                                groups=tuple((i if c else t-i,count,l//count,h//count)
                                    for i,count,l,h in zip(G,counts,ls,hs) if count)
                                if observer_capacity(k,groups).get(2*(k*k-D),-1)<4*inside*other:
                                    possible=False;break
                            if not possible:continue
                        by_ur[ur]=star
                    if balanced_hit_cap is not None and a==8:
                        hr0=max(0,2*(a*a-da)-upperA+red_special)
                        hb0=max(0,2*(g*g-db)-upperB+blue_special)
                        if (hr0+hb0 if both_colors else max(hr0,hb0))>limit:continue
                    if packed and not (packed(g,db,(sR-ur)//2) and packed(a,da,(sB-ub)//2)):continue
                    if perfect_envelope is not None:
                        if a==8 and da==8 and (sB-ub)//2>perfect_envelope[sum(r for i,r in zip(G,R) if i>=8)]:continue
                        if g==8 and db==8 and (sR-ur)//2>perfect_envelope[sum(v for i,v in zip(G,B) if t-i>=8)]:continue
                    allowed.append(ur)
                if not allowed:continue
                low,high=allowed[0],allowed[-1]
            endpoint_charge=sum((r-bl)*(2*i-t) for i,r,bl in zip(G,R,B))
            witnesses=(allowed if packed or maximum_w is not None else range(low,high+1,2)) if full_types or star_profit else sorted({low,high})
            for ur in witnesses:
                entry(start,col,1)
                for h,v in enumerate(R): entry(start+1+h,col,v)
                entry(start+1+len(G),col,total-ur)
                entry(start+2+len(G),col,ur)
                for num,(h,k) in enumerate(pair_types):
                    common=R[h]*R[k] if h!=k else math.comb(R[h],2)
                    entry(num,col,common)
                # Two incidences at p per monochromatic pair-graph triangle through p.
                entry(triangle_equation(a,1),col,3*sB-(total-ur)-2*math.comb(2*a,2))
                entry(triangle_equation(a,0),col,3*sR-ur-2*math.comb(2*g,2))
                if star_profit:
                    star=by_ur[ur]
                    own=(2*math.comb(2*g,2)-3*sR+ur,2*math.comb(2*a,2)-3*sB+total-ur)
                    if degree_triangles or exact_transport or block_views:
                        roots.append((col,a,R,B,star,own,((sR-ur)//2,(sB-total+ur)//2)))
                    if capture_roots is not None:
                        capture_roots.append((col,a,tuple(R),tuple(v//2 for v in own),((sR-ur)//2,(sB-total+ur)//2)))
                    for c,(lows,highs) in enumerate(star):
                        for j,count in enumerate((B,R)[c]):
                            if not count:continue
                            l=max(lows[j],own[c]-sum(highs)+highs[j])
                            h=min(highs[j],own[c]-sum(lows)+lows[j])
                            assert l<=h
                            limits=star_intervals.setdefault((G.index(a),j,c),([],[]))
                            limits[0].append((col,l));limits[1].append((col,-h))
                if gram:
                    for c,neighbors in enumerate((B,R)):
                        for k,count in enumerate(neighbors):
                            if count:
                                key=(G.index(a),k,c,endpoint_charge)
                                margins.setdefault(key,[]).append((col,count))
                col+=1
        if first==col:
            return None
    for (h,k,c),(lows,highs) in star_intervals.items():
        wcols=pair_w.get((min(h,k),max(h,k),c),[])
        factor=2 if h==k else 1
        cut(lows+[(j,-factor) for j in wcols])
        cut(highs+[(j,factor) for j in wcols])
    if gram:
        row_ids={}
        for key,terms in margins.items():
            row_ids[key]=len(targets)
            targets.append(0)
            for j,count in terms: entry(row_ids[key],j,-count)
        for (h,k,c),wcols in pair_w.items():
            i1,i2=G[h],G[k]
            x,y=2*i1-t,2*i2-t
            constant=red+blue+2*t+1+(t-3)*(4-order)+4*x*y-(2*t-5)*(2*c-1)*(x+y)
            upper=min(i1,i2) if c else min(t-i1,t-i2)
            left=[v for a,j,s,v in row_ids if (a,j,s)==(h,k,c)]
            right=[v for a,j,s,v in row_ids if (a,j,s)==(k,h,c)]
            terms=[(j,-1) for j in wcols]
            for v,z in itertools.product(left,right):
                if h==k and v>z:continue
                lower=max(1,-((constant-v-z)//(4*(t-3))))
                if lower>upper:continue
                entry(row_ids[h,k,c,v],col,1)
                entry(row_ids[k,h,c,z],col,1)
                terms.append((col,lower))
                col+=1
            cut(terms)
    if degree_triangles:
        triangles=runpy.run_path(str(Path(__file__).with_name('degree-triangle-transport.py')))
        col=triangles['append'](N,G,cols,pair_w,roots,col,targets,entry,cut)
    if exact_transport:
        transport=runpy.run_path(str(Path(__file__).with_name('exact-codegree-transport.py')))
        col=transport['append'](order,G,cols,pair_w,roots,col,targets,entry,cut,maximum_w,gram)
    added_mass=0
    if block_views:
        blocks=runpy.run_path(str(Path(__file__).with_name('degree-block-views.py')))
        col,added_mass=blocks['append'](N,G,cols,pair_w,roots,col,targets,entry,cut,maximum_w)
    extra=coo_matrix((vv,(rows,jj)),shape=(len(targets),col)).tocsr()
    E1=bmat([[csr_matrix(E),csr_matrix((len(b),col-old))],
             [extra[:,:old],extra[:,old:]]],format="csr",dtype=np.int64)
    cutrows=coo_matrix((cut_v,(cuts,cut_j)),shape=(len(caps),col)).tocsr()
    U1=bmat([[csr_matrix(U),csr_matrix((len(d),col-old))],
             [cutrows[:,:old],cutrows[:,old:]]],format="csr",dtype=np.int64)
    extra_mass=order+(t+int(gram))*math.comb(order,2)+int(degree_triangles)*math.comb(order,3)
    if exact_transport:extra_mass+=order*(order-1)+order*t//3
    return E1,U1,np.r_[b,targets],np.r_[d,caps],extra_mass+added_mass


def positive_control(gram=False,packed=None):
    witness=Path(__file__).with_name("nine-certificates")/"n27-r3-b0000-f0"/"blocks.json"
    data=json.loads(witness.read_text())
    n=27
    color={}
    for block,c in data:
        for pair in itertools.combinations(sorted(block),2):
            assert pair not in color
            color[pair]=int(c)
    assert len(color)==math.comb(n,2)
    def edge(p,q):
        return color[tuple(sorted((p,q)))]
    deg=[sum(c for block,c in data if p in block) for p in range(n)]
    totals=[sum(c==s for _,c in data) for s in (0,1)]
    if gram:
        t=(n-1)//2
        delta=[2*i-t for i in deg]
        v=[sum((2*edge(p,q)-1)*delta[q] for q in range(n) if q!=p) for p in range(n)]
        L=[[0 if p in T else 2-sum(edge(p,x)==color for x in T) for T,color in data] for p in range(n)]
        assert all(min(row)>=0 for row in L)
        for p,q in itertools.combinations(range(n),2):
            c=edge(p,q)
            w=sum(edge(p,x)==edge(q,x)==c for x in range(n) if x not in (p,q))
            rhs=len(data)+2*t+1+(t-3)*(4*w+4-n)+4*delta[p]*delta[q]
            rhs-=(2*t-5)*(2*c-1)*(delta[p]+delta[q])+v[p]+v[q]
            assert rhs==4*sum(i*j for i,j in zip(L[p],L[q]))
    for block,c in data:
        wsum=0
        for x,y in itertools.combinations(block,2):
            w=sum(edge(x,p)==edge(y,p)==c for p in range(n) if p not in (x,y))
            upper=min(deg[x],deg[y]) if c else 13-max(deg[x],deg[y])
            assert 1<=w<=upper
            wsum+=w
        D=sum(deg[x] if c else 13-deg[x] for x in block)
        assert 2*D-n<=wsum<=D
    for p in range(n):
        for c in (0,1):
            own={q for q in range(n) if q!=p and edge(p,q)==c}
            opp=set(range(n))-{p}-own
            a,g=len(own)//2,len(opp)//2
            degrees=[i if c else 13-i for i in deg]
            S=2*totals[c]-sum(degrees[q] for q in own)
            blocks=[set(b) for b,s in data if s==c and p not in b]
            H=sum(len(b&opp)==3 for b in blocks)
            u=sum(len(b&opp)==2 for b in blocks)
            if packed:
                deleted=sum(edge(x,y)==c for x,y in itertools.combinations(opp,2))-g*(g-1)
                assert packed(g,deleted,H)
            assert S==2*H+u
            lo,hi=allowed_u(S,g,totals[c],a,[degrees[q] for q in opp],[1]*len(opp))
            assert lo<=u<=hi and (u-lo)%2==0
    N={i:deg.count(i) for i in set(deg)}
    assert base["test"](N,lambda *args:extend(*args,gram=gram,packed=packed))
    print("order 27 control verified:",N)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("order",type=int,choices=(31,33))
    p.add_argument("--out",type=Path)
    p.add_argument("--control",action="store_true",help="also check the explicit order-27 host")
    p.add_argument("--gram",action="store_true",help="use rounded Gram inequalities with endpoint types")
    p.add_argument("--star-profit",action="store_true",help="couple opposite-color profits to the edge codegrees at both endpoints")
    p.add_argument("--star-moments",action="store_true",help="add clique losses and the integral observer-incidence second moment at orders 31 and 33")
    p.add_argument("--degree-triangles",action="store_true",help="identify degree-labelled triangle counts at all three endpoints")
    p.add_argument("--exact-transport",action="store_true",help="match each codegree histogram at its own block and endpoints")
    p.add_argument("--block-views",action="store_true",help="refine marked triples by their three red neighbor counts in each degree cut")
    p.add_argument("--packing-tables",type=Path,nargs="+",help="exact paired-side envelopes under the thirteen-edge cap")
    p.add_argument("--dense-thirteen",action="store_true",help="edge-codegree and endpoint-degree caps when fourteen edges are absent")
    p.add_argument("--eight-bound",action="store_true",help="apply the U <= 18 and U-d <= 8 caps to induced eight-pair neighborhoods")
    p.add_argument("--eight-profit-only",action="store_true",help="apply only U-d <= 8 on induced eight-pair neighborhoods")
    p.add_argument("--high-sample-profit",action="append",nargs=2,type=int,default=[],metavar=("MINIMUM","CAP"),help="bound the profit on eight pairs sampled at a center of at least MINIMUM own-color degree")
    p.add_argument("--native-min-deficit",action="append",nargs=2,type=int,default=[],metavar=("PAIRS","MIN"),help="assume this many missing matching edges at every native side of a given size")
    p.add_argument("--native-profit",action="append",nargs=2,type=int,default=[],metavar=("PAIRS","CAP"),help="test a conditional bound on whole neighborhoods of exactly this size")
    p.add_argument("--native-count",action="append",nargs=2,type=int,default=[],metavar=("PAIRS","CAP"),help="test an internal block bound at this exact size")
    p.add_argument("--profit-frontiers",nargs="+",type=Path,help="capacities for whole paired sides above their minimum profit")
    p.add_argument("--maximum-w",type=int,choices=range(6,11),help="global cap on own-color codegrees")
    p.add_argument("--endpoint-cap",type=int,nargs=3,action="append",default=[],metavar=("D","E","CAP"),help="conditional own-color block-degree pair codegree upper bound")
    p.add_argument("--eight-only-equal",action="store_true",help="at order 31 codegree eight requires own-color block degrees 8/8")
    p.add_argument("--input",type=Path,help="previously certified candidate list to refine")
    p.add_argument("--perfect-envelope",type=Path,nargs="+",help="full 243-signing envelope for a saturated eight-block side at 31")
    p.add_argument("--saturated-count",type=int,help="additional internal-block cap at a saturated eight-block side at 31")
    p.add_argument("--balanced-hit-cap",type=int,help="conditional cap on maximum edges at a balanced vertex of order 33")
    p.add_argument("--hit-degrees",type=int,nargs="+",default=[8,9])
    p.add_argument("--hit-both-colors",action="store_true")
    args=p.parse_args()
    if args.star_moments:
        assert args.order in (31,33)
        args.star_profit=2
    if args.star_profit:assert args.maximum_w is not None
    endpoints={tuple(sorted((a,b))):limit for a,b,limit in args.endpoint_cap}
    assert len(endpoints)==len(args.endpoint_cap) and (not endpoints or args.maximum_w is not None)
    envelope=None
    if args.perfect_envelope:
        assert args.order==31 and args.maximum_w==7
        tables={int(k):v for path in args.perfect_envelope for k,v in json.loads(path.read_text()).items()}
        assert set(tables)==set(range(243)) and all(len(v)==17 for v in tables.values())
        envelope=list(map(max,zip(*tables.values())))
    if args.saturated_count is not None:
        assert args.order==31 and args.maximum_w==7
        envelope=[min(args.saturated_count,u) for u in envelope] if envelope is not None else [args.saturated_count]*17
    local_args=(args.packing_tables or (),args.eight_bound,args.eight_profit_only,args.native_profit,
                args.profit_frontiers or (),args.native_count,args.high_sample_profit,args.native_min_deficit)
    packed=packing_test(*local_args) if any(local_args) else None
    if args.control: positive_control(args.gram,packed)
    survivors=[]; tested=0
    candidates=base["profiles"](args.order)
    if args.input:
        previous=json.loads(args.input.read_text())
        assert previous["order"]==args.order
        candidates=({int(k):v for k,v in N.items()} for N in previous["signedProfiles"])
    for N in candidates:
        tested+=1
        hit=(tuple(args.hit_degrees),args.balanced_hit_cap,args.hit_both_colors) if args.balanced_hit_cap is not None else None
        if base["test"](N,lambda *params:extend(*params,gram=args.gram,packed=packed,dense_thirteen=args.dense_thirteen,maximum_w=args.maximum_w,eight_only_equal=args.eight_only_equal,perfect_envelope=envelope,endpoint_caps=endpoints,balanced_hit_cap=hit,star_profit=args.star_profit,degree_triangles=args.degree_triangles,exact_transport=args.exact_transport,block_views=args.block_views)): survivors.append(N)
    t=(args.order-1)//2
    absolute=sorted({tuple(sum(n for i,n in N.items() if abs(2*i-t)==v)
                           for v in range(t%2,t+1,2)) for N in survivors})
    result=dict(order=args.order,tested=tested,signed=len(survivors),absolute=len(absolute),
                signedProfiles=survivors,absoluteProfiles=absolute)
    if args.packing_tables:result["packingTables"]=[path.name for path in args.packing_tables]
    if args.packing_tables or args.eight_bound or args.eight_profit_only:result["maximumSixEdges"]=13
    if args.eight_bound:result["eightPairBounds"]=True
    if args.eight_profit_only:result["eightPairProfit"]=8
    if args.high_sample_profit:result["highDegreeSampleProfits"]=args.high_sample_profit
    if args.native_min_deficit:result["nativeMinimumDeficit"]=args.native_min_deficit
    if args.native_profit:result["conditionalNeighborhoodProfits"]=args.native_profit
    if args.native_count:result["neighborhoodCountCaps"]=args.native_count
    if args.profit_frontiers:result["profitFrontiers"]=[path.name for path in args.profit_frontiers]
    if args.maximum_w is not None:result["maximumOwnCodegree"]=args.maximum_w
    if args.star_profit:result["oppositeStarProfit"]=True
    if args.star_moments:result["oppositeStarMoments"]=True
    if args.degree_triangles:result["degreeTriangles"]=True
    if args.exact_transport:result["exactCodegreeTransport"]=True
    if args.block_views:result["markedBlockViews"]=True
    if endpoints:result["specifiedEndpointCaps"]=args.endpoint_cap
    if args.eight_only_equal:result["codegreeEightRequires"]=[8,8]
    if args.balanced_hit_cap is not None:result["balancedHitCap"]=[args.hit_degrees,args.balanced_hit_cap,args.hit_both_colors]
    if envelope is not None:result["perfectEnvelope"]=envelope
    if args.dense_thirteen:result["maximumSixEdges"]=13;result["endpointCaps"]=True
    if args.out: args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({key:result[key] for key in ("order","tested","signed","absolute")})
