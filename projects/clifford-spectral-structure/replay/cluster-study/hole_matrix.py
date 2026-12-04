"""Direct one-alpha-hole, one-beta-particle Hamiltonian."""
import numpy as np

def fast_hole(z):
    h,g=z['h'],z['g']
    n=len(h)
    orbitals=np.arange(n)
    direct=np.einsum('iipq->pq',g)
    exchange=np.einsum('piiq->pq',g)
    electron=h+direct
    tensor=-g.transpose(1,2,0,3).copy(order='C')
    tensor[orbitals,:,orbitals,:]+=electron
    tensor[:,orbitals,:,orbitals]-=(electron-exchange).T
    matrix=tensor.reshape(n*n,n*n)
    shift=z['e']+h.trace()+(direct.trace()-exchange.trace())/2
    return (matrix+matrix.T)/2,shift
