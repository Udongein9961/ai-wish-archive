"""Reuse endpoint defects and slopes during adaptive linear interpolation."""
from dataclasses import dataclass
from model import np
from bounds import U,induced,tight
from witness import make


@dataclass
class Node:
    q: np.ndarray
    residual: np.ndarray
    derivative: np.ndarray
    cap: float
    pad: float
    dpad: float
    floor: float


class Checks:
    def __init__(self,sec,soft,amplitude,leave=None,*,witness=make):
        self.sec=sec
        self.soft=soft
        self.amplitude=amplitude
        self.leave=leave
        self.witness=witness
        n=len(sec.h)
        self.gamma=(n+12)*U/(1-(n+12)*U)
        self.eye=np.eye(n)
        center=round(float(np.median(sec.d.diagonal())))
        self.h=sec.h-center*self.eye
        self.d=sec.d-center*self.eye
        self.off=sec.h-sec.d
        self.soff=sec.slope-sec.ds
        self.scale=induced(sec.h)+induced(sec.d)+2*abs(center)
        self.norm=induced(self.h)+induced(self.d)
        self.snorm=induced(sec.slope)+induced(sec.ds)
        self.nodes={}
        self.groups=0

    def get(self,t):
        if t not in self.nodes:
            q,info=self.witness(self.sec,t,soft=self.soft,amplitude=self.amplitude,leave=self.leave)
            self.groups=max(self.groups,len(info['groups']))
            l=q-self.eye
            sl=self.soff+self.sec.slope@l-l@self.sec.ds
            r=(self.off+self.h@l-l@self.d)+t*sl
            size=induced(l)
            pad=self.gamma*self.norm*size+32*U*self.scale*(1+size)
            dpad=self.gamma*self.snorm*size+32*U*self.snorm*(1+size)
            orth=induced(q.T@q-self.eye)+self.gamma*induced(q)**2
            floor=np.sqrt(max(0,1-orth))-16*U
            pad+=abs(t)*dpad
            self.nodes[t]=Node(q,r,sl,tight(r)+pad,pad,dpad,floor)
        return self.nodes[t]

    def interval(self,lo,hi):
        l,r=self.get(lo),self.get(hi)
        length=hi-lo
        cross=.5*((l.residual+r.residual)+length*(l.derivative-r.derivative))
        rounding=.5*(l.pad+r.pad+length*(l.dpad+r.dpad))
        rounding+=16*U*(l.cap+r.cap+length*(induced(l.derivative)+induced(r.derivative)))
        cap=max(l.cap,r.cap,tight(cross)+rounding)
        # Every point is within half the chord length of at least one endpoint.
        floor=min(l.floor,r.floor)-.5*induced(l.q-r.q)-32*U
        return dict(bound=float(cap/floor)*(1+32*U) if floor>0 else float('inf'),
                    residual=cap,sigmaLower=floor,rounding=rounding)
