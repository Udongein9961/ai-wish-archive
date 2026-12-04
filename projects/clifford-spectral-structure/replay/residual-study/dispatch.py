"""Choose a witness per spin sector; the usual interval verifier decides acceptance."""
from experiment import BUDGET, WIDTH, first_step, finish_step, corrected, make, np, sector_coverage


def selected_sector(sector, width, limit, *, both=True, amplitude=1e-10, **coverage_options):
    choice = None
    probes = {}
    saved = {}

    def witness(sec, t, *, soft, **kwargs):
        nonlocal choice
        if choice is None:
            different = sec.labels[:,None] != sec.labels
            for endpoint in ((-width,width) if both else (-width,)):
                step = first_step(sec,endpoint,soft)
                _,gap,_,_,residual = step
                near = different & (abs(gap)<=1e-6)
                peak = float(np.abs(residual[near]).max(initial=0.))
                probes[endpoint] = peak
                if peak>limit:
                    choice = make
                    saved.clear()
                    break
                saved[endpoint] = step
            else:
                choice = corrected
        if t in saved:
            return finish_step(saved.pop(t))
        return choice(sec,t,soft=soft,**kwargs)

    row,nodes = sector_coverage(sector,width,limit,amplitude=amplitude,witness=witness,**coverage_options)
    row['pilot'] = list(probes.items())
    row['choice'] = {None:'direct',make:'resonant',corrected:'second'}[choice]
    return row,nodes
