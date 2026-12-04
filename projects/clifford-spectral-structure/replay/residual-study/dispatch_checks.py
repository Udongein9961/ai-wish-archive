"""Check decisions, original certificate witnesses and rejection controls."""
import json
from dispatch import BUDGET, WIDTH, np, selected_sector
from experiment import HERE, TARGET, Solver, cases, save, verify_sector
from coverage import Certified, sector_coverage
from model import Sector
from study import full
from scan_geometries import points, quadrupole
from transfer import inputs as transfer_cases


def witness_match(path, rows, nodes):
    previous = json.loads((path/'result.json').read_bytes())['sectors']
    with np.load(path/'proof.npz') as z:
        if len(rows)!=len(previous):
            return False
        for i,(row,old,lookup) in enumerate(zip(rows,previous,nodes,strict=True)):
            if row['route']!=old['route'] or sorted(lookup)!=old['times']:
                return False
            if [(l['lo'],l['hi']) for l in row['leaves']]!=[(l['lo'],l['hi']) for l in old['leaves']]:
                return False
            for j,t in enumerate(sorted(lookup)):
                if not np.array_equal(lookup[t],z[f's{i}_q{j}']):
                    return False
    return True


def trial(p, check, grid):
    rows,nodes = [],[]
    def capture(*args, **kwargs):
        row,cache = check(*args,**kwargs)
        # A singular witness has an unbounded residual quotient on this leaf.
        def finite_fields(fields):
            return {k:('unbounded' if isinstance(v,float) and not np.isfinite(v) else v)
                    for k,v in fields.items()}
        rows.append(dict(finite_fields(row),leaves=[finite_fields(l) for l in row['leaves']]))
        nodes.append(cache)
        return row,cache
    solver = Solver(p,'partial',sector_check=capture)
    error = max(float(abs(solver.values(t,p['e'])-
                          full((1+t)*p['h'],p['g'],p['e'],p['a'],p['b'])).max()) for t in grid)
    assert error<BUDGET
    assert solver.source<BUDGET
    return dict(sizes=[len(h) for h,_ in solver.parts],error=error,source=solver.source,
                rows=rows),nodes


def controls():
    a,b,z = (np.array([[x]]) for x in (0.,1e-7,0.))
    h = np.array([[0.,2e-9],[2e-9,1e-7]])
    v = np.array([[0.,2e-9/WIDTH],[2e-9/WIDTH,0.]])
    sector = Sector(h,v,[(a,z),(b,z)],np.arange(2))
    left = selected_sector(sector,WIDTH,BUDGET,both=False)[0]
    both = selected_sector(sector,WIDTH,BUDGET)[0]
    assert left['route']=='rejected' and both['route']=='covered'
    # A narrow crossing midway between the two central-right grid queries.
    root = WIDTH/32
    s = np.diag([1.,-1.])
    h = -root*s+np.array([[0.,2e-9],[2e-9,0.]])
    crossing = Sector(h,s,[(h[i:i+1,i:i+1],s[i:i+1,i:i+1]) for i in range(2)],np.arange(2))
    def error(t):
        return float(abs(np.linalg.eigvalsh(h+t*s)-np.sort(np.diag(h+t*s))).max())
    scan = max(map(error,np.linspace(-WIDTH,WIDTH,33)))
    row,_ = selected_sector(crossing,WIDTH,BUDGET)
    assert scan<BUDGET<error(root) and row['route']=='rejected'
    return dict(ramp=dict(left=left,both=both),crossing=dict(row=row,gridMax=scan,atRoot=error(root),t=root))


def main():
    grid = np.linspace(-WIDTH,WIDTH,33)
    public = {}
    for name,p in cases():
        entry,nodes = trial(p,selected_sector,grid)
        public[name] = entry
        if name==TARGET:
            entry['previousWitnessMatch'] = witness_match(HERE,entry['rows'],nodes)
    nitrogen = []
    catalog = json.loads((HERE.parent/'two-hole-study/catalog.json').read_bytes())
    hashes = {r['id']:r['integral_sha256'] for r in catalog['datasets']}
    for p in points()['N2']:
        v,digest = quadrupole(p,hashes)
        bank = Certified(p,v,amplitude=1e-10,sector_check=selected_sector)
        error = max(float(abs(bank.values(t)-full(p['h']+t*v,p['g'],0.,p['a'],p['b'])).max()) for t in grid)
        assert error<BUDGET
        row = dict(r=p['r'],inputDigest=digest,accepted=bank.accepted,rows=bank.sectors,error=error,
                   upper=bank.bound if bank.accepted else None)
        if p['r']==1.2:
            row['previousWitnessMatch'] = witness_match(HERE.parent/'eight-block-study',bank.sectors,bank.nodes)
        nitrogen.append(row)
    # All FeS high-spin inputs of the earlier independent transfer collection.
    fes = {}
    for name,p in transfer_cases():
        if p['family']!='FeS':
            continue
        fes[name] = {label:trial(p,check,grid)[0] for label,check in
                     [('selected',selected_sector),('second',verify_sector),('resonant',sector_coverage)]}
    save('dispatch-checks.json',dict(public=public,nitrogen=nitrogen,fes=fes,controls=controls()))


if __name__=='__main__':
    main()
