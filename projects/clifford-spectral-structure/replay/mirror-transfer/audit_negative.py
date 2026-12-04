from transfer_run import HERE,window,sources,tensor_order,matrix,altered,JordanWigner,json
from exclusion import lower_bound


def main():
    rows=json.loads((HERE/'transfer.json').read_bytes()); jw=JordanWigner(3);out=[]
    for sid,(r,doc) in enumerate(zip(rows,sources(),strict=True)):
        s,_=window(doc)
        for kind in ['raw','broken']:
            if kind not in r or r[kind]['accepted']: continue
            case=s if kind=='raw' else altered(s,jw,84017+sid)
            b=lower_bound(tensor_order(matrix(case['terms'],True)))
            out.append(dict(name=s['name'],scale=s['scale'],kind=kind,lower=float(b),ratio=[b.numerator,b.denominator]))
    print([(r['kind'],r['name'],r['scale'],r['lower']) for r in out])
    (HERE/'exclusions.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__': main()
