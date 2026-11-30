"""Check that exclusions at successive stages cover the indicated catalog branches."""
from collections import Counter
from pathlib import Path
import gzip
import json

here=Path(__file__).resolve().parent
def read(name):
    return json.loads((here/name).read_text())
def book(name):
    with gzip.open(here/name,"rt",encoding="ascii") as stream:
        return [json.loads(line) for line in stream]
def verify_shards(pattern,source):
    following=set()
    for shard in (0,1):
        records=book(pattern.format(shard))
        assert [row[0] for row in records]==sorted(source)[shard::2]
        for i,tag,trail in records:
            assert tag in ("excluded","open") and (tag=="excluded")==bool(trail)
            if tag=="open":following.add(i)
    return following

data=read("six-general-33-max7.json")["signatures"]
def degree_sevens(i):
    cols=[sum(m>>k&1 for m in data[i]) for k in range(6)]
    assert all(v in (2,4) for v in cols)
    return cols.count(4)
all_cases=range(len(data))
assert Counter(map(degree_sevens,all_cases))=={2:1271,3:4451,4:12312,5:22055,6:19534}
passed=read("six-seven-blue-survivors-r.json")
assert passed==sorted(set(passed))
assert Counter(map(degree_sevens,passed))=={4:114,5:4573,6:18436}
small=[i for i in passed if all(m.bit_count()<=3 for m in data[i])]
assert small==read("six-seven-small.json")
four=set(i for i in passed if degree_sevens(i)==4)
assert four==set(map(int,read("six-seven-blue-four-lp.json")["excluded"]))
five=set(i for i in small if degree_sevens(i)==5)
assert len(five)==1481
five=verify_shards("six-seven-five-{}.jsonl.gz",five)
assert sorted(five)==read("six-seven-five-open.json") and len(five)==257
five=verify_shards("six-seven-five-star-{}.jsonl.gz",five)
assert sorted(five)==read("six-seven-five-stars-open.json")
trail=book("six-seven-five-blue-rup.jsonl.gz")
assert [i for i,_ in trail]==sorted(five) and len(five)==5
print("all catalog cases with fewer than six degree-seven roots covered")
print("terminal RUP additions",sum(len(rows) for _,rows in trail))
