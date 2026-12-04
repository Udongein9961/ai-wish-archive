"""Deterministic infinite-temperature TFIM probe benchmark (NumPy, one BLAS thread)."""
import os

for setting in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[setting] = "1"

import itertools
import json
import math
import platform
import statistics
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-10


def bits(indices, mask):
    return sum(((mask >> i) & 1) << j for j, i in enumerate(indices))


def spins(sites):
    states = np.arange(1 << len(sites))
    return {i: 1 - 2 * ((states >> j) & 1) for j, i in enumerate(sites)}


def components(active, edges):
    adjacency = {i:[] for i in active}
    for a,b,_ in edges:
        if a in adjacency and b in adjacency:
            adjacency[a].append(b)
            adjacency[b].append(a)
    groups = []
    todo = set(active)
    for root in active:
        if root not in todo:
            continue
        todo.remove(root)
        stack, group = [root], []
        while stack:
            node = stack.pop()
            group.append(node)
            for neighbor in adjacency[node]:
                if neighbor in todo:
                    todo.remove(neighbor)
                    stack.append(neighbor)
        groups.append(sorted(group))
    return groups


def sector_spectra(n, edges, fields, factor):
    active = [i for i, g in enumerate(fields) if g]
    passive = [i for i in range(n) if not fields[i]]
    ns = 1 << len(passive)
    sz = spins(passive)
    offset = np.zeros(ns)
    for a, b, w in edges:
        if a in sz and b in sz:
            offset += w * sz[a] * sz[b]
    blocks = []
    for group in components(active, edges) if factor else ([active] if active else []):
        az = spins(group)
        width = 1 << len(group)
        indices = np.arange(width)
        base = np.zeros((width, width))
        for j, i in enumerate(group):
            base[indices, indices ^ (1 << j)] = fields[i]
        local = np.zeros((ns, len(group)))
        for a, b, w in edges:
            if a in az and b in az:
                base[indices, indices] += w * az[a] * az[b]
            elif a in az and b in sz:
                local[:, group.index(a)] += w * sz[b]
            elif b in az and a in sz:
                local[:, group.index(b)] += w * sz[a]
        keys, inverse = np.unique(local, axis=0, return_inverse=True)
        mats = np.broadcast_to(base, (len(keys), width, width)).copy()
        mats[:, indices, indices] += keys @ np.stack(list(az.values()))
        values, vectors = np.linalg.eigh(mats)
        blocks.append((group, indices, inverse, values, vectors))
    return passive, offset, blocks


def spectral(n, edges, fields, probes, times, factor):
    passive, offset, blocks = sector_spectra(n, edges, fields, factor)
    sector = np.arange(len(offset))
    output = []
    for p in probes:
        other = sector ^ bits(passive, p)
        total = np.exp(1j * times[:, None] * (offset - offset[other]))
        for group, indices, inv, values, vectors in blocks:
            move = indices ^ bits(group, p)
            # Equal pairs of longitudinal environments have the same trace.
            count = len(values)
            pair, expand = np.unique(inv * count + inv[other], return_inverse=True)
            left, right = pair // count, pair % count
            weights = np.swapaxes(vectors[left], 1, 2) @ vectors[right][:, move, :]
            weights = (weights * weights) / len(indices)
            gaps = values[left, :, None] - values[right, None, :]
            for j, t in enumerate(times):
                trace = np.einsum('sij,sij->s', weights, np.exp(1j * t * gaps))
                total[j] *= trace[expand]
        mean = total.mean(axis=1)
        assert max(abs(mean.imag)) < 5e-12
        output.append(mean.real)
    return np.array(output)


def diagonal(n, edges, fields):
    active = [i for i, g in enumerate(fields) if g]
    passive = [i for i in range(n) if not fields[i]]
    z = spins(active + passive)
    energy = sum(w * z[a] * z[b] for a, b, w in edges)
    return active, passive, energy.reshape(-1, 1 << len(active))


def krylov(n, edges, fields, probes, times):
    horizon = max(abs(times))
    if horizon == 0:
        return np.ones((len(probes),len(times))), [0]*len(probes)
    active, passive, energy = diagonal(n, edges, fields)
    ns, dim = energy.shape
    indices = np.arange(dim)
    sector = np.arange(ns)
    flips = [(indices ^ (1 << j), fields[i]) for j, i in enumerate(active)]
    initial = np.broadcast_to(np.eye(dim) / np.sqrt(ns * dim), (ns, dim, dim))
    output, orders = [], []
    for p in probes:
        rhs = energy[(sector ^ bits(passive, p))[:, None], indices ^ bits(active, p)]
        differences = energy[:, :, None] - rhs[:, None, :]
        previous = None
        q = initial
        offdiag, diag = [], []
        log_norm = 0.
        for m in itertools.count(1):
            v = differences * q
            for flip, g in flips:
                v += g * (q[:, flip, :] - q[:, :, flip])
            if previous is not None:
                v -= offdiag[-1] * previous
            alpha = np.vdot(q, v).real
            v -= alpha * q
            beta = np.linalg.norm(v)
            diag.append(alpha)
            # Gaussian quadrature for cos(t x). The squared norm of the monic
            # orthogonal polynomial of degree m is the product of beta_j^2.
            if beta == 0.:
                break
            log_norm += 2 * math.log(beta)
            bound = log_norm + 2*m*math.log(horizon) - math.lgamma(2*m + 1)
            if bound <= math.log(TOL / 4):
                break
            if m >= 128:
                raise ArithmeticError("Lanczos did not reach tolerance")
            previous, q = q, v / beta
            offdiag.append(beta)
        jacobi = np.diag(diag) + np.diag(offdiag, 1) + np.diag(offdiag, -1)
        values, vectors = np.linalg.eigh(jacobi)
        output.append(np.cos(times[:, None] * values) @ (vectors[0] ** 2))
        orders.append(m)
    return np.array(output), orders


def full_reference(n, edges, fields, probes, times):
    # Assemble by tensor products, with no sector labels or sparse actions.
    ident = np.eye(2)
    def word(ops):
        h = np.ones((1, 1))
        for i in reversed(range(n)):
            h = np.kron(h, ops.get(i, ident))
        return h
    z = np.diag([1., -1.])
    x = np.array([[0., 1.], [1., 0.]])
    h = sum(w * word({i:z, j:z}) for i, j, w in edges)
    for i, g in enumerate(fields):
        if g:
            h += g * word({i:x})
    values, vectors = np.linalg.eigh(h)
    gaps = values[:, None] - values[None, :]
    cosines = np.cos(times[:, None, None] * gaps)
    return np.array([cosines.reshape(len(times), -1) @
                     ((vectors.T @ vectors[np.arange(1 << n) ^ p])**2).ravel() / (1 << n)
                     for p in probes])


def fixtures(n):
    # An even cycle with mixed integer couplings. Placement changes, H_Z does not.
    return [(i, (i+1) % n, [1, -2, 1, 2, -1, 1, -2, 1][i % 8]) for i in range(n)]


def local_batches(edges, fields, probes):
    """Keep affected active components and passive endpoints of surviving edges."""
    groups = components([i for i,g in enumerate(fields) if g],edges)
    label = {i:c for c,group in enumerate(groups) for i in group}
    owner = [label.get(a,label.get(b)) for a,b,_ in edges]
    batches = {}
    for pos,p in enumerate(probes):
        cut = [bool(((p >> a) ^ (p >> b)) & 1) for a,b,_ in edges]
        touched = {c for c,crossed in zip(owner,cut) if c is not None and crossed}
        keep = tuple(i for i,c in enumerate(owner) if (cut[i] if c is None else c in touched))
        batches.setdefault(keep,[]).append((pos,p))
    for keep, requests in batches.items():
        sites = sorted({v for i in keep for v in edges[i][:2]})
        renumber = {v:i for i,v in enumerate(sites)}
        reduced = [(renumber[a],renumber[b],w) for i in keep for a,b,w in (edges[i],)]
        yield keep, sites, reduced, [fields[v] for v in sites], [(j,bits(sites,p)) for j,p in requests]


def independent_fields(n,edges,fields,probes,times):
    active = [i for i,g in enumerate(fields) if g]
    passive = [i for i,g in enumerate(fields) if not g]
    sz = spins(passive)
    sector = np.arange(1 << len(passive))
    offsets = np.zeros(len(sector))
    local_field = {i:np.zeros(len(sector)) for i in active}
    for a,b,w in edges:
        if a in sz and b in sz:
            offsets += w*sz[a]*sz[b]
        else:
            if a in sz:
                a,b = b,a
            if b not in sz:
                raise ValueError("independent-field formula requires isolated active sites")
            local_field[a] += w*sz[b]
    t = times[:,None]
    roots = {i:np.hypot(fields[i],h) for i,h in local_field.items()}
    trig = {i:(np.cos(t*v),np.sin(t*v)/v) for i,v in roots.items()}
    output = []
    for p in probes:
        other = sector ^ bits(passive,p)
        total = np.cos(t*(offsets-offsets[other]))
        for i,h in local_field.items():
            c,s = trig[i]
            sign = -1 if (p>>i)&1 else 1
            total *= c*c[:,other]+(fields[i]**2+sign*h*h[other])*s*s[:,other]
        output.append(total.mean(axis=1))
    return np.array(output)


def local(n, edges, fields, probes, times, use_krylov, closed=False):
    output = np.ones((len(probes),len(times)))
    for keep, sites, reduced, g, queries in local_batches(edges,fields,probes):
        if not keep:
            continue
        positions, masks = zip(*queries)
        if closed:
            values = independent_fields(len(sites),reduced,g,masks,times)
        elif use_krylov:
            values, _ = krylov(len(sites),reduced,g,masks,times)
        else:
            values = spectral(len(sites),reduced,g,masks,times,True)
        output[list(positions)] = values
    return output


def audit_locality():
    rng = np.random.default_rng(7701)
    stats = dict(graphs=0,probes=0,strict_shrink=0,omitted_target=0,
                 severed_but_visible=0,max_error=0.,max_omitted_target_gap=0.)
    times = np.array([1/16, 0.37, 0.75, 1.4])
    witness = None
    for n in [4,5,6] * 6:
        edges = [(a,b,int(rng.choice([-2,-1,1,2]))) for a in range(n) for b in range(a)
                 if rng.random()<0.48]
        if not edges:
            edges = [(0,1,1)]
        fields = [int(g) for g in rng.choice([0,0,0,1,-2],size=n)]
        probes = list(range(1,1<<n))
        flipped = [(a,b,-w if i==0 else w) for i,(a,b,w) in enumerate(edges)]
        references = [full_reference(n,e,fields,probes,times) for e in (edges,flipped)]
        for e,ref in zip((edges,flipped),references):
            result = local(n,e,fields,probes,times,False)
            stats['max_error'] = max(stats['max_error'],float(np.max(abs(result-ref))))
        gap = np.max(abs(references[0]-references[1]),axis=1)
        stats['graphs'] += 1
        for keep,sites,_,_,queries in local_batches(edges,fields,probes):
            for j,_ in queries:
                stats['probes'] += 1
                stats['strict_shrink'] += int(len(sites)<n)
                if 0 not in keep:
                    stats['omitted_target'] += 1
                    stats['max_omitted_target_gap'] = max(stats['max_omitted_target_gap'],float(gap[j]))
                a,b,_ = edges[0]
                # Target does not cross the probe cut but can still lie in its active component.
                if ((probes[j]>>a) & 1)==((probes[j]>>b) & 1) and gap[j]>1e-6:
                    stats['severed_but_visible'] += 1
                    if witness is None:
                        witness = dict(n=n,edges=edges,fields=fields,probe=probes[j],gap=float(gap[j]))
    assert stats['max_error'] < TOL and stats['max_omitted_target_gap'] < TOL
    stats['witness'] = witness
    return stats


def large_alternating():
    results = []
    for n in (32,128,512,2048):
        edges = [(i,(i+1)%n,1) for i in range(n)]
        fields = [1 if i%2==0 else 0 for i in range(n)]
        times = np.linspace(0.,2.,33)
        exact = 1 - 4/5 * np.sin(np.sqrt(5)*times)**2
        samples = []
        for rep in range(-1,5):
            start = perf_counter()
            values = local(n,edges,fields,[1],times,False,closed=True)[0]
            elapsed = (perf_counter()-start)*1000
            if rep >= 0:
                samples.append(elapsed)
        _,sites,_,g,_ = next(local_batches(edges,fields,[1]))
        error = float(np.max(abs(values-exact)))
        assert error < TOL and len(sites)==3
        results.append(dict(n=n,active=n//2,retained=sites,active_retained=sum(g),
                            samples_ms=samples,error=error))
    return results


def run():
    repeats = 5
    rows = []
    exact_inputs = []
    for n in (6, 8):
        edges = fixtures(n)
        probes = [1, 3, 5, 9, 17, 33]
        for r in (range(1, n+1) if n == 6 else [1, 2, 4, 6, 8]):
            layouts = {'adjacent':list(range(r))}
            spread = (list(range(0,n,2)) + list(range(1,n,2)))[:r]
            if sorted(spread) != layouts['adjacent']:
                layouts['spread'] = spread
            for layout, sites in layouts.items():
                fields = [([1,-1,2][i % 3] if i in sites else 0) for i in range(n)]
                largest = max(map(len, components(sites, edges)))
                reference_times = np.array([1/16, 1/8, 1/4, 3/8, 1/2, 5/8, 3/4])
                ref = full_reference(n, edges, fields, probes, reference_times)
                if n == 6 and r in (1,3,6):
                    exact_inputs.append(dict(n=n, edges=edges, fields=fields, probe=1, value=ref[0,0]))
                for nq, which in [(1,[0]),(1,[6]),(1,list(range(7))),(6,[6]),(6,list(range(7)))]:
                    times = reference_times[which]
                    methods = {'block':lambda: spectral(n,edges,fields,probes[:nq],times,False),
                               'krylov':lambda: krylov(n,edges,fields,probes[:nq],times)[0]}
                    if largest < r:
                        methods['components'] = lambda: spectral(n,edges,fields,probes[:nq],times,True)
                    methods['local_spectral'] = lambda: local(n,edges,fields,probes[:nq],times,False)
                    methods['local_krylov'] = lambda: local(n,edges,fields,probes[:nq],times,True)
                    if largest == 1:
                        methods['local_closed'] = lambda: local(n,edges,fields,probes[:nq],times,False,closed=True)
                    samples = {key:[] for key in methods}
                    errors = {}
                    for rep in range(-1,repeats):
                        names = list(methods)
                        order = (rep + 1) % len(names)
                        for name in names[order:] + names[:order]:
                            start = perf_counter()
                            values = methods[name]()
                            ms = (perf_counter()-start)*1000
                            err = np.max(abs(values-ref[:nq,which]))
                            if err > TOL:
                                raise AssertionError((n,r,layout,name,err))
                            if rep >= 0:
                                samples[name].append(ms)
                            errors[name] = float(err)
                    _, orders = krylov(n,edges,fields,probes[:nq],times)
                    retained = [None]*nq
                    for _,small,_,_,queries in local_batches(edges,fields,probes[:nq]):
                        for j,_ in queries:
                            retained[j] = len(small)
                    rows.append(dict(n=n,r=r,layout=layout,sites=sites,largest=largest,retained=retained,
                                     fields=fields,probes=probes[:nq],times=times.tolist(),
                                     reference=ref[:nq,which].tolist(),orders=orders,
                                     errors=errors,ms=samples,medians={k:statistics.median(v) for k,v in samples.items()}))
                print(f'n={n} r={r} {layout}', flush=True)
    script = """
      import {readFileSync} from 'node:fs';
      import {rationalTimeBounds,tf} from './transverse-probes.mjs';
      const rows=JSON.parse(readFileSync(0,'utf8'));
      console.log(JSON.stringify(rows.map(r=>rationalTimeBounds(r.n,tf(r.edges,r.fields),r.probe,0,1,16,16))));
    """
    certs = json.loads(subprocess.check_output(['node','--input-type=module','-e',script],
                                                cwd=HERE,input=json.dumps(exact_inputs),text=True))
    for item, (lo,hi) in zip(exact_inputs,certs,strict=True):
        assert lo-1e-15 <= item['value'] <= hi+1e-15
        item['interval'] = [lo,hi]
    output = dict(cpu=platform.processor(),python=platform.python_version(),numpy=np.__version__,
                  tolerance=TOL,repetitions=repeats,edges={n:fixtures(n) for n in (6,8)},
                  exact=exact_inputs,rows=rows,local_audit=audit_locality(),large=large_alternating())
    (HERE/'field-crossover-results.json').write_text(json.dumps(output,indent=2),encoding='utf8')


if __name__ == '__main__':
    run()
