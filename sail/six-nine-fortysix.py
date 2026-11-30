"""Recheck the only degree-nine sum-46 six-clique pattern at order 33."""
from pathlib import Path
import json
import runpy
HERE=Path(__file__).resolve().parent
ds=(9,8,8,7,7,7)
cover=runpy.run_path(str(HERE/"six-high-sum-cover.py"))
states={(0,)*12}
for j in range(1,7):states=cover["extend"](states,ds[:j])
table=json.loads((HERE/"six-general-33-max9.json").read_text())["signatures"]
original={tuple(ms) for ms in table if tuple(5+sum(m>>k&1 for m in ms)//2 for k in range(6))==ds}
assert states==original and len(states)==242
final=[]
for ms in sorted(states):
    common=[[m for m in ms if m&q==q] for q in (3,5)]
    if any(len(row) not in (2,3) or any(m!=q for m in row) for row,q in zip(common,(3,5))):continue
    if sum(len(row)==2 for row in common)>1:continue
    obstruction=next((m for m in ms if m.bit_count()==4 and sum(m|a==63 for a in ms)<3),None)
    assert obstruction is not None
    final.append((ms,obstruction,sum(obstruction|a==63 for a in ms)))
assert len(final)==5
for row in final:print(*row)
print("242 independently regenerated degree-pattern states; five pass the 9-8 edge constraint; all five fail four-signature coverage")
