"""Standalone figure for the physical crossing and the end-to-end timings."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent


def load(file):
    return json.loads((HERE/file).read_bytes())


def main():
    result=load('result.json')
    control=load('checks.json')['injected']
    times=load('timing.json')
    fig,(a,b)=plt.subplots(1,2,figsize=(10,4.1),layout='constrained')
    root=control['t']
    for rows,color,label in [(result['samples'],'#17566e','Published N₂ model'),
                             (control['nearby'],'#b4452c','Added resonant coupling')]:
        ts=np.array([r['t'] for r in rows])
        err=np.array([r['error'] for r in rows])
        keep=abs(ts-root)<8.5e-9
        a.plot((ts[keep]-root)*1e9,err[keep]*1e9,label=label,color=color,lw=1.9)
    a.axhline(1,ls='--',color='.35',lw=1,label='Error budget')
    a.set(title='Inside one unsampled field interval',xlabel='Field relative to the crossing (10⁻⁹ a.u.)',
          ylabel='Maximum energy error (10⁻⁹ Hartree)',ylim=(.62,1.75))
    n=np.arange(1,len(times['grid'])+1)
    for method,color,label in [('spin','#686970','Total spin'),('verified2','#a16821','Two certified blocks + spin'),
                               ('verified8','#17566e','Eight certified blocks + spin'),('eight','#588769','Eight blocks + spin')]:
        records=[r for r in times['records'] if r['method']==method]
        curves=np.array([np.cumsum(r['steps'])+r['setup'] for r in records])
        lo,med,hi=np.quantile(curves,[.25,.5,.75],axis=0)
        b.fill_between(n,lo,hi,color=color,alpha=.11,linewidth=0)
        b.plot(n,med,color=color,lw=1.9,label=label)
    b.set(title='Cold setup and distinct full spectra',xlabel='Number of distinct fields solved',ylabel='Cumulative cost (ms)')
    for ax in (a,b):
        ax.legend(frameon=False,fontsize=8)
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.17)
    fig.savefig(HERE/'crossing-cost.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
