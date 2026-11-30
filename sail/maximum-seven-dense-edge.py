"""Table constraints on the six paired groups at a saturated edge of a minimum-deficit root."""
from itertools import combinations
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent

def complete_zero(state,g):
    for i in range(6):
        state.paint(2,9+i,1)
    for i,j in combinations(range(6),2):
        bit=int(bool(g[i]>>j&1))
        state.paint(9+i,9+j,bit)
        state.paint(3+i,9+j,1-bit)
        state.paint(3+j,9+i,1-bit)


def make(g,exact=None):
    local=runpy.run_path(str(HERE/"maximum-seven-local.py"))
    caps=local["density_caps"]()
    impose=runpy.run_path(str(HERE/"maximum-seven-incidences.py"))["impose"]
    def callback(state,bounds,roots,profiles,classes,edges,pool,formula,thresholds,triples):
        assert roots==2 and bounds[0]==(7,7) and len(g)==6
        profiles=list(profiles)
        losses=[]
        def cell(pairs,patterns):
            opts=[]
            for colors,cost in patterns:
                if any(state.g[1-c][x]>>y&1 for (x,y),c in zip(pairs,colors)):continue
                flag=pool.id();opts.append((flag,cost))
                for (x,y),c in zip(pairs,colors):
                    formula.append([-flag,edges[x][y] if c else -edges[x][y]])
            formula.append([v for v,c in opts])
            for level in (1,2):
                take=[v for v,c in opts if c>=level]
                if not take:continue
                var=pool.id();losses.append(var)
                formula.extend([[-v,var] for v in take])
                formula.append([-var,*take])
        for i in range(6):
            cell([(2,9+i)],[((1,),0),((0,),1)])
        for i,j in combinations(range(6),2):
            u,v=3+i,3+j;x,y=9+i,9+j
            if g[i]>>j&1:
                cell([(x,y)],[((1,),0),((0,),1)])
            else:
                cell([(u,y),(v,x),(x,y)],[((1,1,0),0),((1,0,0),1),((0,1,0),1),
                                          ((0,0,1),1),((0,0,0),2)])
        levels=thresholds(losses)
        if exact is not None:
            if exact>len(losses):formula.append([])
            else:
                if exact<len(losses):formula.append([-levels[exact]])
                if exact:formula.append([-thresholds([-v for v in losses])[len(losses)-exact]])
            color=int(bounds[1][0]==7)
            side=[v for v in range(31) if state.g[color][1]>>v&1]
            assert len(side)==14
            known=sum(bool(state.g[color][x]>>y&1) for x,y in combinations(side,2))
            free=[(1 if color else -1)*edges[x][y] for x,y in combinations(side,2)
                  if not (state.g[0][x]|state.g[1][x])>>y&1]
            available=49-exact-known
            if available<0:formula.append([])
            elif available<len(free):formula.append([-thresholds(free)[available]])
        for sel,prof in profiles:
            limit=caps(prof)
            if limit<len(levels):formula.append([-sel,-levels[limit]])
        def minimum(prof):
            n=14-2*caps(prof)-prof[9]-prof[10]
            assert n>=2
            return n
        impose(state,bounds,roots,profiles,classes,edges,pool,formula,thresholds,triples,minimum)
        local["root_table"](state,profiles,classes,edges,pool,formula,thresholds,triples,caps,
                            {1:bounds[1][0]},opposite_edges=True)
    return callback
