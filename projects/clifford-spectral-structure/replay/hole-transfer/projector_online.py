"""Pay for successive certified models using only elapsed fallback work."""
from time import perf_counter_ns
from projector_refine import Refine


# Frozen from the preceding H8 runs, in ns. The last upgrade may leave a direct fallback.
DEPTHS=(2,4,18)
PRICES=(65_000_000,125_000_000,560_000_000)
MODEL_NS=35_000


class Online:
    def __init__(self,h,v,o):
        self.model,self.training=Refine.progressive(h,v,o,DEPTHS)
        self.stage=0
        self.credit=0
        self.count=0
        self.events=[]
        self.charge=0

    def values(self,t):
        # Defer the purchase to the next actual call: stopping a stream costs nothing.
        if self.stage<len(PRICES) and self.credit>=PRICES[self.stage]:
            start=perf_counter_ns()
            depth=next(self.training)
            spent=perf_counter_ns()-start
            self.events.append(dict(query=self.count+1,depth=depth,credit=self.credit,ns=spent,
                                    nodes=sum(s['newNodes'] for s in self.model.stages)))
            self.credit=0
            self.stage+=1
            if self.stage==len(PRICES) or min(self.model.lookup)>=0:
                self.stage=len(PRICES)
                self.training.close()
        self.count+=1
        self.charge=0
        if self.stage==len(PRICES):
            return self.model.values(t)
        start=perf_counter_ns()
        result=self.model.values(t)
        if self.model.route=='direct':
            self.charge=max(0,perf_counter_ns()-start-MODEL_NS)
            self.credit+=self.charge
        return result
