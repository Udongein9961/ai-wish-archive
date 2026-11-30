"""Integer degree-composition consistency at all sixteen leaves of one explicit side."""
from functools import lru_cache
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
local=runpy.run_path(str(HERE/'neighbor-types.py'))


@lru_cache(None)
def neighborhoods(N,a,cap,minimum):
    g=16-a;all_degrees=tuple(range(6,11))
    red=sum(i*v for i,v in zip(all_degrees,N))//3;blue=176-red
    bounds=tuple(n-(i==a) for i,n in zip(all_degrees,N));rows=[]
    pack=local['packing_test']((),native_profit=((8,cap),),native_min_deficit=((8,minimum),),high_sample_profit=((10,8),))
    for R in local['compositions'](bounds,2*a):
        B=tuple(n-r for n,r in zip(bounds,R))
        fr=sum(i*r for i,r in zip(all_degrees,R));fb=sum((16-i)*b for i,b in zip(all_degrees,B))
        sR,sB=2*red-fr,2*blue-fb;total=32+4*a*g-fr-fb
        lr,hr=local['allowed_u'](sR,g,red,a,all_degrees,B)
        lb,hb=local['allowed_u'](sB,a,blue,g,[16-i for i in all_degrees],R)
        if (sR+sB-total)%2:continue
        upperR=sum(r*min(8,i,a) for i,r in zip(all_degrees,R))
        upperB=sum(b*min(8,16-i,g) for i,b in zip(all_degrees,B))
        for ur in range(max(lr,total-hb),min(hr,total-lb)+1,2):
            ub=total-ur;db=(3*sR-ur)//2-g*(g-1);dr=(3*sB-ub)//2-a*(a-1)
            if not (2*a<=2*(a*a-dr)<=upperR and 2*g<=2*(g*g-db)<=upperB):continue
            if pack(a,dr,(sB-ub)//2) and pack(g,db,(sR-ur)//2):
                rows.append(R);break
    return tuple(rows)


@lru_cache(None)
def catalog(name):
    result=set()
    for N in json.loads((HERE/name).read_text())['signedProfiles']:
        r=tuple(N.get(str(i),0) for i in range(6,11));result.update((r,r[::-1]))
    return tuple(sorted(result))


def supported(H,degrees,d,profit,blue_upper,populations,cap,minimum):
    R=tuple(degrees.count(i) for i in range(6,11));A=sum(i-8 for i in degrees)
    fixed=[]
    for u in range(16):
        row=[0,0,1,0,0] # the center is a balanced red neighbor of every leaf
        for v in range(16):
            if H[u]>>v&1:row[degrees[v]-6]+=1
        fixed.append(tuple(row))
    for N in catalog(populations):
        ext=tuple(n-r-int(i==8) for i,n,r in zip(range(6,11),N,R))
        if min(ext)<0:continue
        e=sum((i-8)*n for i,n in zip(range(6,11),N))//3
        Pi=8+A-e
        if not profit<=Pi<=cap or Pi-e>cap or Pi+d>blue_upper:continue
        if R not in neighborhoods(N,8,cap,minimum):continue
        lower=[0]*5;upper=[0]*5
        for u,a in enumerate(degrees):
            options=[r for r in neighborhoods(N,a,cap,minimum) if all(0<=x-y<=m for x,y,m in zip(r,fixed[u],ext))]
            if not options:break
            for j in range(5):
                lower[j]+=min(r[j] for r in options)-fixed[u][j]
                upper[j]+=max(r[j] for r in options)-fixed[u][j]
        else:
            for j,(k,n) in enumerate(zip(range(6,11),ext)):
                # An exterior point is blue to the center. Its other
                # exterior blue neighbors number 15-2k+s, where s is
                # its number of red neighbors in the sixteen-point side.
                if lower[j]>n*min(16,k+1,2*k-7) or upper[j]<n*max(0,2*k-15):break
            else:return True
    return False
