"""Rebuild every solver separately for each of the seven smaller published cases."""
import json
import sys
from study import HERE,inputs
from adaptive import run


if __name__=='__main__':
    sys.path.insert(0,str(HERE.parent/'orbital-scan'))
    from validate import SpinSector
    _,cases=inputs()
    data={case[0]:run(case[1],case[2],[case],7) for case in cases if case[1]<9}
    (HERE/'cold.json').write_text(json.dumps(data,indent=1)+'\n')
