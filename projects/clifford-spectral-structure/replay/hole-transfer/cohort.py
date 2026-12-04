"""Exhaust frozen sign cuts for the actual integral archives in both cohorts."""
import json
import sys
from fractions import Fraction
from inputs import HERE, ROOT, records
sys.path.insert(0,str(ROOT/'residual-study'))
from surviving_cut import AffineHole, MomentSearch, Sector, selected_sector, WIDTH
from fes_exclusion import BUDGET, dyadic, inertia_witness, moment_lower
from experiment import cistring, np, Solver
from integer_audit import combine
sys.path.insert(0,str(ROOT/'eight-block-study'))
from audit import interval_caps


def cases():
    for row,path,cohort in records():
        m=row['active_spatial_orbitals']
        with np.load(path,allow_pickle=False) as z:
            p=dict(h=np.ascontiguousarray(z['one_body_integrals']),g=np.ascontiguousarray(z['two_body_integrals']),
                   a=m-1,b=1,e=z['core_constant'].item())
        yield row,cohort,p


def inspect(row,cohort,p):
    search=MomentSearch(p)
    m=len(p['h'])
    alpha,beta=[cistring.make_strings(range(m),p[k]) for k in ('a','b')]
    states=(alpha[:,None]^beta).ravel()
    raw,exponent=dyadic(search.base)
    eigs=np.linalg.eigvalsh(search.base)
    masks=[]
    for mask in range(1,1<<(m-1)):
        tag=np.bitwise_count(states & mask)%2
        omit=tag[:,None]!=tag
        lower=moment_lower(raw,exponent,omit)
        item=dict(mask=mask,momentLower=str(lower))
        if lower>BUDGET:
            item['route']='moment'
        else:
            order=np.argsort(tag,kind='stable')
            labels=tag[order]
            h,v=[w[np.ix_(order,order)] for w in (search.base,search.slope)]
            parts=[(h[np.ix_(labels==j,labels==j)],v[np.ix_(labels==j,labels==j)]) for j in (0,1)]
            sector=Sector(h,v,parts,labels)
            check,nodes=selected_sector(sector,WIDTH,float(BUDGET))
            item.update(route=check['route'],upper=check['bound'] if check['route']!='rejected' else None)
            if item['route']!='rejected':
                bounds=interval_caps(*(dyadic(w) for w in (h,v,sector.d,sector.ds)),
                                     Fraction(WIDTH),check,nodes)
                assert max(bounds)<BUDGET
                item['rationalUpper']=str(max(bounds))
            if item['route']=='rejected':
                cut_eigs=np.sort(np.concatenate([np.linalg.eigvalsh(a) for a,b in parts]))
                proof=inertia_witness(raw,exponent,np.where(omit,0,raw),eigs,cut_eigs)
                point=0.
                for endpoint in (-WIDTH,WIDTH):
                    if proof:
                        break
                    t=Fraction(endpoint)
                    z,j=dyadic(search.slope)
                    pencil,j=combine((raw,exponent),(z*t.numerator,j+t.denominator.bit_length()-1),1)
                    whole=search.base+endpoint*search.slope
                    proof=inertia_witness(pencil,j,np.where(omit,0,pencil),
                                          np.linalg.eigvalsh(whole),np.linalg.eigvalsh(np.where(omit,0.,whole)))
                    point=endpoint
                if proof:
                    item.update(route='inertia',t=point,proof=proof)
        masks.append(item)
    return dict(cohort=cohort,system=row['system'],sha256=row['integral_sha256'],published2S=row['spin_2S'],
                used2MS=p['a']-p['b'],attempts=search.attempts,sizes=[len(h) for h,v in search.parts],
                masks=masks)


if __name__=='__main__':
    results={r['id']:inspect(r,c,p) for r,c,p in cases()}
    (HERE/'masks.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
