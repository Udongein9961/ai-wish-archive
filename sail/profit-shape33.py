"""Certify high-profit projections with seven-point and common-neighborhood restrictions."""
import argparse
import gzip
import json
from pathlib import Path
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
proj=runpy.run_path(str(HERE/'balanced-profit33.py'))
shapes=runpy.run_path(str(HERE/'profit-local-cuts33.py'))


def witnesses(p,mask,atlas,types,caps,book,limit,seconds,replay):
    meta={};f=proj['formula'](mask,p,types,atlas,caps,meta)
    full=[g>>1 for g in proj['model']['side'](mask)[1:]]
    ordered=sorted(meta['delete']);gaps=[meta['delete'][e] for e in ordered]
    record={'profit':p,'mask':mask,'separations':[],'proof':None,'open':None}
    if book.exists():
        with gzip.open(book,'rt') as inp:record=json.load(inp)
        assert (record['profit'],record['mask'])==(p,mask)
    def save():
        with gzip.open(book,'wt') as stream:json.dump(record,stream,separators=(',',':'))
    def cuts(word,d):
        assignment={v for j,v in enumerate(gaps) if word>>j&1}
        assignment.update(meta['degrees'][j][r-6] for j,r in enumerate(d))
        # Include the negated truth values on all inspected variables.
        assignment.update(-v for v in gaps if v not in assignment)
        assignment.update(-v for flags in meta['degrees'] for v in flags if v not in assignment)
        return shapes['clauses'](full,meta,assignment)
    extra=set()
    for word,degs in record['separations']:
        current=cuts(word,degs);assert set(current)-extra;extra.update(current)
    if replay:
        assert record['proof'] is not None
        proj['check']['check'](f+[list(row) for row in sorted(extra)],record['proof'])
        print('replayed',mask,len(extra),len(record['proof']),flush=True);return
    if record['proof'] is not None or record['open'] is not None:return
    with proj['pack']['Solver'](name='cadical195',bootstrap_with=f+[list(row) for row in sorted(extra)]) as sat:
        for k in range(len(record['separations']),limit):
            sat.conf_budget(60000);status=sat.solve_limited()
            if status is not True:break
            model=set(sat.get_model());word=sum(1<<i for i,v in enumerate(gaps) if v in model)
            deg=[next(d for d,v in enumerate(flags,6) if v in model) for flags in meta['degrees']]
            current=set(cuts(word,deg))-extra
            if not current:
                record['open']=[word,deg,[t for v,t in meta['triples'] if v in model]]
                save();print(mask,'structurally feasible',k,flush=True);return
            record['separations'].append([word,deg]);extra.update(current)
            for row in sorted(current):sat.add_clause(row)
            if k%20==19:save()
        else:status=None
    save()
    if status is False:
        ff=f+[list(row) for row in sorted(extra)]
        with proj['pack']['Solver'](name='glucose4',bootstrap_with=ff,with_proof=True) as sat:
            timer=Timer(seconds,sat.interrupt);timer.start()
            try:status=sat.solve_limited(expect_interrupt=True)
            finally:timer.cancel();timer.join()
            if status is False:
                tr=[]
                for line in sat.get_proof() or []:
                    if not line.startswith('d '):tr.append(line)
                    if line=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
                proj['check']['check'](ff,tr);record['proof']=tr;save()
    print(mask,len(record['separations']),len(extra),'complete',record['proof'] is not None,flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('profit',type=int);cli.add_argument('ids',type=int,nargs='+')
    cli.add_argument('--limit',type=int,default=140);cli.add_argument('--seconds',type=int,default=90);cli.add_argument('--replay',action='store_true')
    cli.add_argument('--types',type=Path,default=HERE/'balanced-profit-types33.json')
    cli.add_argument('--tag',default='shape33')
    a=cli.parse_args();types=json.loads(a.types.read_text())
    caps=json.loads((HERE/'neighborhood-zero-blocks.json').read_text())['8'];atlas=proj['graph_lookup']()
    for m in a.ids:witnesses(a.profit,m,atlas,types,caps,HERE/f'profit{a.profit}-{a.tag}-{m}.json.gz',a.limit,a.seconds,a.replay)
