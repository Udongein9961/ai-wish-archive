"""Fair complete-spectrum timings from identical Pauli dictionaries, including fallback."""
from source_windows import HERE,np,window,sources,Plan,BUDGET,masks,STATES
from axes import find_axis,tensor_order,eigenspace_blocks,mirror,commutator,exact_bounds
from transfer_run import gauge,rotation,matrix
from holdout import extra_inputs
from scipy.sparse import csr_matrix
from operator import itemgetter
from time import perf_counter_ns
from fractions import Fraction
import json
import random


class Assembly:
    def __init__(self,s):
        words=[w for w in s['terms'] if w!='IIIIII']
        self.read=itemgetter(*words);self.count=len(words)
        tensor=np.zeros((16,16,len(words)));ix=np.arange(16)
        for col,w in enumerate(words):
            x,z=masks(w)
            rows=np.searchsorted(STATES,STATES^x)
            assert np.array_equal(STATES[rows],STATES^x)
            tensor[rows,ix,col]=[(-1)**(w.count('Y')//2+(int(t)&z).bit_count()) for t in STATES]
        from axes import ORDER,SIGNS
        self.map=csr_matrix((tensor[ORDER[:,None],ORDER]*SIGNS[:,None,None]*SIGNS[None,:,None]).reshape(256,-1))

    def read_h(self,s):
        c=np.asarray(self.read(s['terms']))
        return (self.map@c).reshape(16,16),c


class Solver:
    def __init__(self,mode):
        self.mode=mode;self.maps={};self.previous=None

    def plan(self,s):
        key=frozenset(s['terms'])
        if key not in self.maps:
            self.maps[key]=Plan(s,self.mode) if self.mode in ('spin','auto') else Assembly(s)
        return self.maps[key]

    def step(self,s):
        p=self.plan(s);kind=self.mode
        if kind in ('spin','auto'): return p.step(s,kind)
        h,c=p.read_h(s);offset=s['terms'].get('IIIIII',0.)
        if kind=='direct': return np.sort(abs(np.linalg.eigvalsh(h)+offset)),None,None
        result=find_axis(h,self.previous)
        v=result['axis']
        if v is not None:
            v=np.asarray(v)
            # The center is omitted in the sparse assembly; it commutes with every reflection.
            # The epsilon allowance covers the sparse linear map, Householder, tensor product,
            # 16-term dense product, subtraction and summation of absolute row entries.
            assert .99<=v@v<=1.01
            score=np.linalg.norm(commutator(h,mirror(v)),np.inf)/2
            cap=float(np.nextafter(score+(4096+16*p.count)*np.finfo(float).eps*np.sum(abs(c)),np.inf))
            if cap+s['rounding']<=BUDGET:
                self.previous=v
                return np.sort(abs(np.concatenate(eigenspace_blocks(h,v))+offset)),cap,v
        return np.sort(abs(np.linalg.eigvalsh(h)+offset)),None,None


def stream(mode,ss,ready,oracle=None):
    tick=perf_counter_ns();sol=Solver(mode)
    if ready:
        for s in ss: sol.plan(s)
        tick=perf_counter_ns()
    times=[];audit=[]
    for j,s in enumerate(ss):
        if times: tick=perf_counter_ns()
        val,b,fit=sol.step(s)
        times.append((perf_counter_ns()-tick)/1e6)
        if oracle is not None:
            err=float(max(abs(val-oracle[j])))
            assert err<1.1e-10,(s['name'],s['scale'],mode,err)
            rec=dict(error=err)
            if mode=='axes' and fit is not None:
                _,exact=exact_bounds(tensor_order(matrix(s['terms'],True)),fit)
                assert exact<=Fraction(b)
                rec.update(bound=b,exact=float(exact))
            audit.append(rec)
    return times,audit


def main():
    data={}
    for s,h in [*(window(doc) for doc in sources()),*extra_inputs()]:
        # All distinct raw geometries; mixed is an explicitly synthetic basis challenge.
        if s['name'] not in ('H3N_singlet_C3v','H3O+_singlet_C3v','H4_singlet_D4h',
                             'AlH3_singlet_D3h','PL-BH3','PL-NH3'): continue
        mix=rotation(0,1,.317)@rotation(0,2,-.413)@rotation(1,2,.179)
        changed,_,_=gauge(s,mix)
        for tag,case in [('raw',s),('mixed',changed)]:
            data.setdefault(s['name']+'/'+tag,[]).append((case,np.sort(abs(np.linalg.eigvalsh(h)))))
    records={};rng=random.Random(107641)
    for name,frames in data.items():
        frames.sort(key=lambda p:p[0]['scale'])
        ss,refs=zip(*frames);modes=['direct','spin','auto','axes']
        audit={mode:stream(mode,ss,False,refs)[1] for mode in modes}
        times={}
        for label,ready in [('ready',True),('cold',False)]:
            times[label]={k:[] for k in modes}
            for _ in range(9):
                rng.shuffle(modes)
                for mode in modes: times[label][mode].append(stream(mode,ss,ready)[0])
        records[name]=dict(times=times,audit=audit)
        print(name,sum('bound' in r for r in audit['axes']),len(ss),flush=True)
    (HERE/'costs.json').write_text(json.dumps(records,separators=(',',':'))+'\n')


if __name__=='__main__': main()
