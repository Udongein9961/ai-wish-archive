"""Read Pauli words from the pinned BenchmarkQC arrays as inert archive records."""
import hashlib
import json
import pickle
import struct
import zipfile
from cluster import np
from data import ROOT


class Record:
    def __init__(self,*args): self.args=args
    def __setstate__(self,state): self.state=state


class Word(dict):
    def __hash__(self): return hash(tuple(sorted(self.items())))


def scalar(dtype,raw):
    if dtype.args[0]!='c16' or len(raw)!=16: raise ValueError('unexpected archived scalar')
    return complex(*struct.unpack('<dd',raw))


class ArchiveReader(pickle.Unpickler):
    def find_class(self,module,name):
        if module=='builtins' and name=='complex': return complex
        if module=='numpy' and name in ('dtype','ndarray'): return Record
        if module=='numpy.core.multiarray':
            if name=='_reconstruct': return Record
            if name=='scalar': return scalar
        if module=='pennylane.pauli.pauli_arithmetic':
            if name=='PauliWord': return Word
            if name=='PauliSentence': return dict
        allowed={'pennylane.ops.identity':['Identity'],'pennylane.ops.op_math.prod':['Prod'],
                 'pennylane.ops.op_math.sprod':['SProd'],'pennylane.ops.op_math.sum':['Sum'],'pennylane.wires':['Wires'],
                 'pennylane.ops.qubit.non_parametric_ops':['PauliX','PauliY','PauliZ']}
        if name in allowed.get(module,[]): return Record
        raise ValueError(f'unexpected archive record {module}.{name}')


def words(directory):
    m=json.loads((directory/'metadata.json').read_bytes())
    path=directory/'hamiltonian.npz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==m['hamiltonian']['sha256']
    with zipfile.ZipFile(path) as archive,archive.open('Hs.npy') as f:
        assert np.lib.format.read_magic(f)==(1,0)
        shape,_,dtype=np.lib.format.read_array_header_1_0(f)
        assert shape==(1,) and dtype.hasobject
        stored=ArchiveReader(f).load().state[-1][0].state
        records=stored['operands'] if isinstance(stored,dict) else stored[-1]
    terms=[]
    for entry in records:
        state=entry.state
        rep=state['_pauli_rep']
        assert len(rep)==1
        (word,value),=rep.items()
        assert value==state['scalar']
        text=['I']*12
        for i,symbol in word.items():
            assert 0<=i<12 and symbol in ('X','Y','Z')
            text[i]=symbol
        terms.append((''.join(text),value))
    return terms,m


def occupations(hole):
    """Spin-major tensor basis with exact fermionic phases in the source JW register."""
    states=[];phases=[]
    for i in range(6):
        alpha=[p for p in range(6) if p!=i] if hole else [i]
        for j in range(6):
            states.append(sum(1<<(11-2*p) for p in alpha)+(1<<(10-2*j)))
            phases.append((-1)**(sum(p>j for p in alpha)+(i if hole else 0)))
    return states,phases


def pauli_matrix(terms,hole):
    states,phases=occupations(hole)
    rank={s:k for k,s in enumerate(states)}
    coeff=[float(c.real).as_integer_ratio() for _,c in terms]
    den=max(d for _,d in coeff)
    h=np.zeros((36,36),dtype=object)
    for (word,_),(num,d) in zip(terms,coeff,strict=True):
        x=int(''.join('1' if c in 'XY' else '0' for c in word),2)
        z=int(''.join('1' if c in 'ZY' else '0' for c in word),2)
        y=word.count('Y')
        if num==0: continue
        assert y%2==0
        val=num*(den//d)*(-1)**(y//2)
        for j,s in enumerate(states):
            i=rank.get(s^x)
            if i is not None: h[i,j]+=val*phases[i]*phases[j]*(-1)**((s&z).bit_count())
    assert np.array_equal(h,h.T)
    return h,den
