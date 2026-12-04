"""Check fixed-angle reuse and challenge the detector with independent orbital re-encodings."""
from reflection import HERE,np,json,gzip,STATES,BUDGET,Decoder,JordanWigner,doublet_fit,solve
from corpus import decompose
from chemistry import canonical_word
from scipy.sparse import csr_matrix


def exterior_rotation(theta):
    # Independent construction of the full Fock unitary from Slater determinant overlaps.
    r=np.eye(6)
    c,s=np.cos(theta),np.sin(theta)
    for spin in range(2): r[np.ix_([2+spin,4+spin],[2+spin,4+spin])]=[[c,-s],[s,c]]
    occ=[[i for i in range(6) if state&(1<<(5-i))] for state in range(64)]
    u=np.zeros((64,64))
    for i,src in enumerate(occ):
        for j,dst in enumerate(occ):
            if len(src)==len(dst): u[i,j]=np.linalg.det(r[np.ix_(src,dst)])
    assert np.max(abs(u.T@u-np.eye(64)))<1e-14
    return u


def main():
    points=[s for s in json.loads(gzip.decompress((HERE.parent/'geometry-scan/scan.json.gz').read_bytes())) if s['molecule']=='H3+']
    d=Decoder(JordanWigner(3))
    fits=[doublet_fit(s,d) for s in points]
    reuse=[];changed=[]
    for i,s in enumerate(points[1:],1):
        row=dict(distance=s['distance'])
        for name,k in [('first',0),('previous',i-1)]:
            norm=solve(s['terms'],fits[k],True)[0]
            # The maximum absolute row/column sum of an 8x8 block is at most 8 times its largest entry.
            row[name]=dict(upper=float(norm),lower=float(norm/8))
        reuse.append(row)
    for i in (0,18,41):
        s=points[i]
        ptr,idx,vals=s['csr']
        src=csr_matrix((vals,idx,ptr),shape=(64,64)).toarray()
        base_e=solve(s['terms'],fits[i],True)[1]
        for angle in (0.184,0.531,-0.997):
            u=exterior_rotation(angle)
            h=u.T@src@u
            table=decompose((h+h.T)/2)
            terms={}
            dropped=0.
            for label,val in table.items():
                x,z=label%64,label//64
                if abs(val)<1e-14: dropped+=abs(val);continue
                assert (x&z).bit_count()%2==0
                terms[canonical_word(x,z,6)]=val*(-1)**((x&z).bit_count()//2)
            f=doublet_fit(dict(terms=terms),d)
            b,es,_,_=solve(terms,f,True)
            err=max(float(max(abs(a-bb))) for a,bb in zip(es,base_e))
            assert float(b)+dropped<BUDGET and err<1e-10
            changed.append(dict(point=s['distance'],angle=angle,discarded=dropped,leakage=float(b),sectorSpectrumError=err))
    (HERE/'reflection-controls.json').write_text(json.dumps(dict(reuse=reuse,rotated=changed),indent=1)+'\n')
    print({k:sum(r[k]['lower']>BUDGET for r in reuse) for k in ('first','previous')},max(s['sectorSpectrumError'] for s in changed))


if __name__=='__main__': main()
