# Order 31 replay

Run from the repository root in the Python environment described in the supplement. `PYTHONPATH` should include `evidence/paired-neighborhood` so the replay can use the shared checker and paired-neighborhood module. The arguments connecting each count to a hypothetical host are in [the proof dependency note](ORDER31-CHAIN.md) and [the saturated-side proof](SATURATED31-ATLAS-FREE.md).

## Global codegree and the first population screen

Extract the order-31 endpoint archive in its own directory and the order-31 proof-chain archive at the repository root.

```powershell
python -m zipfile -e order31-codegree-rup.zip order31-codegree-rup
python -m zipfile -e order31-other-proof-chain.zip .
$e = 'evidence/degree-population'
python "$e/replay_clique_geometry31.py" --replay
foreach ($i in 0..2) { python "$e/replay_codegree8_31.py" $i --endpoints 9 9 9 --trace-root order31-codegree-rup --proof-only --fresh }
python "$e/replay_codegree8_31.py" 0 --endpoints 9 10 9 --trace-root order31-codegree-rup --proof-only --fresh
foreach ($i in 0..2) { python "$e/replay_codegree8_31.py" $i --endpoints 8 8 8 --trace-root order31-codegree-rup --proof-only --fresh --retain-short 6 }
foreach ($i in 0..2) { python "$e/replay_codegree8_31.py" $i --endpoints 8 8 9 --trace-root order31-codegree-rup --proof-only --fresh }
python "$e/replay_codegree8_31.py" 0 --endpoints 8 8 10 --trace-root order31-codegree-rup --proof-only --fresh
python "$e/replay_codegree8_31.py" 0 --endpoints 8 9 9 --trace-root order31-codegree-rup --proof-only --fresh
python "$e/replay_codegree8_31.py" 0 --endpoints 8 9 10 --trace-root order31-codegree-rup --proof-only --fresh
python "$e/replay_codegree8_31.py" 0 --endpoints 8 10 10 --trace-root order31-codegree-rup --proof-only --fresh
python "$e/replay_zero_deficit31.py"
foreach ($i in 0..3) { python "$e/replay_population31_conditional.py" $i 4 --replay }
```

The geometric replay checks four cases with a total of 1,271 RUP additions. The endpoint replays cover 427 graphs at codegree nine and 970 at codegree eight. The zero-deficit test covers 54 signings. Of these, 31 have packing capacity at most four, leaving 23 terminal checks. The first population screen checks 232 empty models and 683 exact separators and retains 83 degree distributions from 998.

## Case with no monochromatic six-clique

```powershell
foreach ($i in 0..3) { python "$e/replay_saturated31_cover.py" $i 4 }
python "$e/replay_saturated31_elementary.py"
python "$e/catalog_seven_profit10.py" --replay
python "$e/rebuild_seven31_without_atlas.py" --verify
python sail/packing-family-exterior.py "$e/31-seven-profit10-no-atlas.json" order31-seven-replay.json --order 31 --archive "$e/31-seven-profit10-no-atlas-proofs" --depth 2 --clique-cuts --mate-transport --replay
python "$e/replay_population31_conditional.py" 0 4 --cover
python "$e/check_population_pair_flags.py" sail/conditional31-perfect-profit-d1.json 0 --lp-cuts 12 --replay
```

The saturated-side replayers regenerate 243 signings, 9,963 labeled packed cases and all 40 corrected projected cases. The labeled cases comprise 9,532 direct pair contradictions and 431 marked isomorphism assignments. The seven-side replayer checks 104 graph cases and 109 packing-family nodes. The final population refinement checks 38 more integer separators, leaving 45 candidates. The exceptional population with two degree-seven and 29 degree-eight points has 1,600 columns, 255 Gram rows and a strict separating margin of 355,476,979,730.

## Case with a monochromatic six-clique

```powershell
python -m zipfile -e order31-six-clique-rup.zip "$e"
python "$e/rebuild_six31_from83.py" --verify
foreach ($i in 0..7) { python "$e/replay_six31_cover.py" --shards $i --replay }
```

The census checks 19,853 six-clique signatures and 2,141 five-root projections. The eight shards check 2,132 RUP refutations with 10,030,946 additions and nine exact degree-capacity exclusions. Every projection uses both color orientations of the 39 populations outside the 44-profile list. The two cases together give the upper bound of 44 candidates up to exchanging red and blue. Existence of a sail-free coloring at order 31 remains open.
