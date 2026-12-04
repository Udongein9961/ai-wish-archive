"""Interpret the printed chemistry decimals exactly as a sensitivity check."""
import ast
import json
import re
from decimal import Decimal
from screen import np
from corpus import HERE,cases,chem_terms,digest,oracle_parts
from routes import chemical,components,walsh


def main():
    text = (HERE/'hamiltonians.txt').read_text()
    pattern = r"('[IXYZ]+'\s*:\s*)([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"
    records = ast.literal_eval(re.sub(pattern,lambda m:m[1]+repr(m[2]),text))
    rows = []
    for s in cases()[0]:
        if s['domain']!='chem':
            continue
        terms = records[s['name']][2]
        coeff = [Decimal(v) for v in terms.values() if Decimal(v)]
        scale = 10**max(0,max(-v.as_tuple().exponent for v in coeff))
        vals = []
        for w,v in terms.items():
            a,b = Decimal(v).as_integer_ratio()
            if a:
                vals.append((a*scale//b)*((-1)**(w.count('Y')//2)))
        size = 2**s['n']
        labels,_ = chem_terms(s)
        f,inv = np.unique(labels%size,return_inverse=True)
        w = np.zeros((len(f),size),object)
        w[inv,labels//size] = vals
        walsh(w)
        cols = np.arange(size)
        mask = np.zeros((size,size),bool)
        mask[f[:,None]^cols,cols] = w!=0
        binary = chemical(s,True)[1]!=0
        a,b = oracle_parts(s)
        ground = float(np.linalg.eigvalsh(a+b)[0])
        rows.append(dict(name=s['name'],decimalBlocks=sorted(map(len,components(mask))),
                         binaryBlocks=sorted(map(len,components(binary))),
                         differentMaskEntries=int((binary!=mask).sum()),
                         authorGround=s['energy'],ground=ground))
    result = dict(chemistrySHA=digest(HERE/'hamiltonians.txt'),rows=rows)
    (HERE/'source-audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print([(r['name'],r['differentMaskEntries'],r['decimalBlocks']==r['binaryBlocks']) for r in rows])


if __name__=='__main__':
    main()
