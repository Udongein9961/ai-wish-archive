"""Exploratory two-moment Gaussian approximation. Its candidates need certified replay."""
from fractions import Fraction as F
from math import comb, erfc

import numpy as np
from reference_readout import tiles, UNIT


def screen(delta, bonus, divisions=24):
    nets, _ = tiles(delta, 72)
    t = np.arange(divisions+1) / divisions
    basis = np.stack([comb(11,j)*t**j*(1-t)**(11-j) for j in range(12)], axis=1)
    curves = np.moveaxis(basis @ nets @ basis.T, (1,2), (0,1)).reshape(2,3,-1)/UNIT
    grid = np.arange(.012,.1491,.00005)
    # Within each short-moment bin keep the two joint-moment frontiers.
    frontier = []
    for h,(joint,short,_) in enumerate(curves):
        bins = np.rint(short * 40000).astype(int)
        ids, back = np.unique(bins, return_inverse=True)
        joint = joint + (.005 if h else -.005)
        extreme = np.full(len(ids), -1 if h else 1, dtype=float)
        (np.maximum if h else np.minimum).at(extreme, back, joint)
        frontier.append((extreme, ids/40000))
    boundary = []
    for a in grid:
        gaps = [np.maximum(0,abs(a-ref)-.005)**2 for _,ref in frontier]
        lo,hi = -.003,.009
        for _ in range(22):
            j = (lo+hi)/2
            pos = np.min(np.maximum(0,frontier[0][0]-j)**2+gaps[0])
            neg = np.min(np.maximum(0,j-frontier[1][0])**2+gaps[1])
            if (pos-neg)*500000 < bonus:
                hi = j
            else:
                lo = j
        boundary.append((lo+hi)/2)
    # Gauss-Hermite proposal for the error averaged over short-leaf fluctuations.
    xs,weights = np.polynomial.hermite.hermgauss(16)
    xs,weights = xs*np.sqrt(2),weights/np.sqrt(np.pi)
    zgrid = np.arange(-9.,9.001,.002)
    cdf = np.array([erfc(-z/np.sqrt(2))/2 for z in zgrid])
    fields = []
    for i in range(int(np.ceil(delta*8))):
        for j in range(i+1):
            for x in np.linspace(i/8,min((i+1)/8,float(delta)),divisions+1):
                for y in np.linspace(j/8,min((j+1)/8,float(delta)),divisions+1):
                    fields.append((x,y))
    rows = []
    for h,(joint,short,long) in enumerate(curves):
        picks = []
        mu = joint + (.005 if h else -.005)
        for shift in np.linspace(-.005,.005,11):
            a = short+shift
            std = np.sqrt(1-a*a)
            corr = (long-mu*a)/std
            sigma = np.sqrt(1-mu*mu-corr*corr)
            risk = np.zeros_like(mu)
            for x,weight in zip(xs,weights):
                cut = np.interp(a+std*x*.001,grid,boundary)
                z = ((cut-mu)*1000-corr*x)/sigma
                risk += weight*np.interp(-z if h else z,zgrid,cdf)
            k = int(risk.argmax())
            picks.append((float(risk[k]),fields[k],float(shift)))
        rows.append(max(picks))
    return rows


if __name__ == '__main__':
    print(screen(F('.866'),.15), flush=True)
