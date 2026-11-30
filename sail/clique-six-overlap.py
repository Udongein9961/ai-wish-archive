"""Two red six-cliques meeting in four points, with no symmetry of the host assumed."""
import argparse
from itertools import combinations, permutations
from pathlib import Path
import runpy


search = runpy.run_path(str(Path(__file__).with_name('orbit-search.py')))['search']

def single_anchor(n, g, h, cross_clauses):
    def extra(edge, blocks, clause, pool):
        from pysat.card import CardEnc, EncType
        def color(x,y,red):
            clause([edge(x,y) if red else -edge(x,y)])
        def block(x,y,z):
            clause([blocks[tuple(sorted((x,y,z)))]])
        A,B = range(1,6),range(6,11)
        T = tuple(A) + tuple(B)
        red = set(T)
        nxt = 11
        for i in range(g):
            a,b = A[i],B[i]
            block(0,a,b)
            color(a,b,True)
            for j in range(5):
                if i != j:
                    color(A[j],b,False)
                    color(a,B[j],False)
        for group in (A,B):
            for t in group[g:]:
                q = nxt
                nxt += 1
                block(0,t,q)
                red.add(q)
                for v in group:
                    color(v,q,v==t)
        W = range(nxt,nxt+10)
        rest = range(nxt+10,n)
        for i in range(h):
            x,y = rest[2*i],rest[2*i+1]
            red.update((x,y))
            block(0,x,y)
        for v in range(1,n):
            color(0,v,v in red)
        for w,(x,y) in zip(W,combinations(A,2)):
            block(x,y,w)
            color(x,y,True)
            for v in A:
                color(v,w,v in (x,y))
        B_completers = list(W) + list(rest[2*h:])
        for x,y in combinations(B,2):
            color(x,y,True)
            clause([blocks[x,y,w] for w in B_completers])
        if cross_clauses:
            for i, a in enumerate(A):
                for j, b in enumerate(B):
                    if i == j and i < g:
                        continue
                    clause([-edge(a,b)] + [blocks[a,b,w] for w in rest[2*h:]])
        for v in range(1,n):
            side = red if v in red else (set(range(1,n)) - red)
            sign = 1 if v in red else -1
            row = [sign * edge(v,x) for x in sorted(side - {v})]
            for c in CardEnc.atmost(row,bound=len(side)//2,vpool=pool,encoding=EncType.seqcounter).clauses:
                clause(c)
            row = [edge(v,x) for x in range(n) if v != x]
            for lits in (row,[-x for x in row]):
                for c in CardEnc.atmost(lits,bound=20,vpool=pool,encoding=EncType.seqcounter).clauses:
                    clause(c)
    return extra

def edge_maps(m):
    pairs = tuple(combinations(range(m), 2))
    group = [tuple(pairs.index(tuple(sorted((pi[x],pi[y])))) for x,y in pairs)
             for pi in permutations(range(m))]
    seen = set()
    for phi in permutations(range(len(pairs))):
        if phi not in seen:
            yield phi
            seen.update(tuple(l[phi[r[i]]] for i in range(len(pairs))) for l in group for r in group)


def equality_anchor(n, r, phi):
    def extra(edge, blocks, clause, pool):
        from pysat.card import CardEnc, EncType
        def color(x, y, red):
            clause([edge(x, y) if red else -edge(x, y)])
        def block(x, y, z):
            clause([blocks[tuple(sorted((x, y, z)))]])
        k = 6 - r
        C, A, B = range(r), range(r,6), range(6,6+k)
        T = tuple(A) + tuple(B)
        reds = {i: (set(C) - {i}) | set(T) for i in C}
        nxt = 6 + k
        for x,y in combinations(C,2):
            p = nxt
            nxt += 1
            block(x,y,p)
            color(x,y,True)
            reds[x].add(p)
            reds[y].add(p)
            for w in T:
                color(w,p,False)
        for i in C:
            for t in T:
                q = nxt
                nxt += 1
                block(i,t,q)
                reds[i].add(q)
                for w in (A if t in A else B):
                    color(w,q,w==t)
        W = range(nxt,n)
        assert len(W) == len(tuple(combinations(A,2)))
        for i in C:
            for w in range(n):
                if i != w:
                    color(i,w,w in reds[i])
        for a in A:
            for b in B:
                color(a,b,False)
        for j,(x,y) in enumerate(combinations(A,2)):
            w = W[j]
            block(x,y,w)
            color(x,y,True)
            for v in A:
                color(v,w,v in (x,y))
        for j,(x,y) in enumerate(combinations(B,2)):
            color(x,y,True)
            if phi is None:
                clause([blocks[x,y,w] for w in W])
            else:
                w = W[phi[j]]
                block(x,y,w)
                for v in B:
                    color(v,w,v in (x,y))
        for v in range(n):
            row = [edge(v,x) for x in range(n) if x != v]
            for lits in (row,[-x for x in row]):
                for c in CardEnc.atmost(lits, bound=20, vpool=pool, encoding=EncType.seqcounter).clauses:
                    clause(c)
        for i in C:
            for v in range(n):
                if i == v:
                    continue
                side = reds[i] if v in reds[i] else (set(range(n)) - reds[i] - {i})
                sign = 1 if v in reds[i] else -1
                row = [sign * edge(v,x) for x in sorted(side - {v})]
                for c in CardEnc.atmost(row,bound=len(side)//2,vpool=pool,encoding=EncType.seqcounter).clauses:
                    clause(c)
    return extra

def three_anchor(edge, blocks, clause, pool):
    from pysat.card import CardEnc, EncType
    def color(x, y, red):
        clause([edge(x, y) if red else -edge(x, y)])
    def block(x, y, z):
        clause([blocks[tuple(sorted((x, y, z)))]])
    C, A, B = range(3), range(3,6), range(6,9)
    T = tuple(A) + tuple(B)
    for p, (x, y) in enumerate(combinations(C, 2), 9):
        block(x, y, p)
        color(x, y, True)
        for v in C:
            color(v, p, v in (x,y))
        for v in T:
            color(v, p, False)
    for i in C:
        for t in T:
            q = 12 + 6*i + t-3
            block(i, t, q)
            color(i, t, True)
            for c in C:
                color(c, q, c == i)
            for v in (A if t in A else B):
                color(v, q, v == t)
        for w in range(30,33):
            color(i, w, False)
    for a in A:
        for b in B:
            color(a, b, False)
    for i in range(3):
        w = 30 + i
        for group in (A,B):
            x, y = (v for v in group if v % 3 != i)
            block(w, x, y)
            color(x, y, True)
            for v in group:
                color(w, v, v % 3 != i)
    for v in range(33):
        row = [edge(v, x) for x in range(33) if x != v]
        for lits in (row, [-x for x in row]):
            for r in CardEnc.atmost(lits, bound=20, vpool=pool, encoding=EncType.seqcounter).clauses:
                clause(r)
    for i in C:
        red = (set(C) - {i}) | set(T)
        red.update(p for p, ij in enumerate(combinations(C, 2), 9) if i in ij)
        red.update(range(12 + 6*i, 18 + 6*i))
        for v in range(33):
            if v == i:
                continue
            side = red if v in red else (set(range(33)) - red - {i})
            sign = 1 if v in red else -1
            row = [sign * edge(v, x) for x in sorted(side - {v})]
            for r in CardEnc.atmost(row, bound=8, vpool=pool, encoding=EncType.seqcounter).clauses:
                clause(r)


def anchor(n, name, red_pairs):
    def extra(edge, blocks, clause, pool):
        from pysat.card import CardEnc, EncType
        def color(x, y, red):
            clause([edge(x, y) if red else -edge(x, y)])
        def block(x, y, z):
            clause([blocks[tuple(sorted((x, y, z)))]])
        C, T = range(4), range(4, 8)
        for p, (x, y) in enumerate(combinations(C, 2), 8):
            block(x, y, p)
            color(x, y, True)
            for w in C:
                color(w, p, w in (x, y))
            for w in T:
                color(w, p, False)
        for i in C:
            for j in T:
                q = 14 + 4*i + j - 4
                block(i, j, q)
                color(i, j, True)
                for w in C:
                    color(w, q, w == i)
                if (j - 4) // 2 < red_pairs:
                    color(4 + ((j - 4) ^ 1), q, False)
        for x, y in combinations(T, 2):
            red = (x - 4) // 2 == (y - 4) // 2 and (x - 4) // 2 < red_pairs
            color(x, y, red)
            if red:
                z = 31 if name == 'different' and x == 6 else 30
                block(x, y, z)
        extra_red = {}
        if name == 'same-one':
            extra_red[0] = (31, 32)
        elif name.startswith('free'):
            extra_red = dict(enumerate(tuple(combinations(range(30, n), 2))[:int(name[-1])]))
        for i in C:
            for w in range(30, n):
                color(i, w, w in extra_red.get(i, ()))
            if i in extra_red:
                block(i, *extra_red[i])
        fixed_colors = {}
        for i in C:
            red = set(C) - {i} | set(T)
            red.update(p for p, ij in enumerate(combinations(C, 2), 8) if i in ij)
            red.update(range(14 + 4*i, 18 + 4*i))
            red.update(extra_red.get(i, ()))
            fixed_colors[i] = red
        for v in range(n):
            if v not in C:
                row = [edge(v, x) for x in range(n) if x != v]
                for lits in (row, [-x for x in row]):
                    for c in CardEnc.atmost(lits, bound=20, vpool=pool, encoding=EncType.seqcounter).clauses:
                        clause(c)
            for i, red in fixed_colors.items():
                if v == i:
                    continue
                side = red if v in red else (set(range(n)) - red - {i})
                sign = 1 if v in red else -1
                row = [sign * edge(v, x) for x in sorted(side - {v})]
                for c in CardEnc.atmost(row, bound=len(side)//2, vpool=pool, encoding=EncType.seqcounter).clauses:
                    clause(c)
    return extra


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('n', type=int, choices=(31,33))
    cli.add_argument('--solver', default='cadical195')
    cli.add_argument('--budget', type=int, default=15000)
    cli.add_argument('--case')
    cli.add_argument('--red-pairs', type=int, choices=range(3), default=2)
    cli.add_argument('--overlap-three', action='store_true')
    cli.add_argument('--equality', type=int, choices=(1,2))
    cli.add_argument('--single', action='store_true')
    cli.add_argument('--cross-clauses', action='store_true')
    args = cli.parse_args()
    if args.single:
        for g in range(6):
            for h in range(g+1):
                key = f'{g}-{h}'
                if args.case and args.case != key:
                    continue
                print('center paired', key, flush=True)
                search(args.n,1,0,args.budget,solver=args.solver,
                       extra_clauses=single_anchor(args.n,g,h,args.cross_clauses))
        raise SystemExit(0)
    if args.equality:
        assert (args.n, args.equality) in ((31,1),(33,2))
        choices = [None] if args.equality == 1 else edge_maps(4)
        for i,phi in enumerate(choices):
            if args.case and str(i) != args.case:
                continue
            print('edge map', i, phi, flush=True)
            search(args.n, 1, 0, args.budget, solver=args.solver,
                   extra_clauses=equality_anchor(args.n, args.equality, phi))
        raise SystemExit(0)
    if args.overlap_three:
        assert args.n == 33
        search(33, 1, 0, args.budget, solver=args.solver, extra_clauses=three_anchor)
        raise SystemExit(0)
    if args.n == 31:
        names = ('same-zero',)
    elif args.red_pairs == 2:
        names = ('different', 'same-zero', 'same-one')
    elif args.red_pairs == 1:
        names = ('same-zero', 'same-one')
    else:
        names = tuple(f'free{i}' for i in range(4))
    for name in names:
        if args.case and args.case != name:
            continue
        print('case', name, flush=True)
        search(args.n, 1, 0, args.budget, solver=args.solver, extra_clauses=anchor(args.n, name, args.red_pairs))
