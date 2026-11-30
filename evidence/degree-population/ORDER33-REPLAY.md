# Reproduce the order-33 degree-population result

The [proof overview](ORDER33-PROOF.md) states the claim and its dependency order. The finite parts use exact integer separators and reverse unit propagation (RUP). A solver decision alone supplies no exclusion. This is AI-assisted computational research intended for independent review.

Run from the repository root. The checked environment used Python 3.14.7, `python-sat` 1.9.dev25, NumPy 2.5.2, SciPy 1.18.1 and Node.js. Use Python with assertions enabled. The PowerShell examples set the import paths for the two local module directories. Install the three Python packages in your own environment.

```powershell
$A = 'evidence/degree-population'
$P = "$A/atlas33_prereq"
$env:PYTHONPATH = "$A;./evidence/paired-neighborhood"
python -m zipfile -e order33-proof-chain.zip .
python -m zipfile -e order33-final-degree-profile-rup.zip $A
```

The [asset manifest](order33-proof-chain-manifest.json) supplies the SHA-256 for `order33-proof-chain.zip` and hashes of its companion source files after normalizing newlines to LF. The terminal `order33-final-degree-profile-rup.zip` has SHA-256 `c1569804b9eed45e0c680dc1c6e8fa47d12bec8a18b5b87ef6cecf59dfdba7ad`. Both archives consist of relative paths. The two published starting block-count bounds are pinned in the proof overview.

## Degree range and pair codegrees

The degree-moment argument and the additional neighborhood inequalities give degrees six through ten. The unrestricted 285 profiles are used only where the proof cites that broader screen. Rebuilding the list uses exact verification of the integer separators. The control is a known sail-free STS(27). [Degree argument](../../sail/NEIGHBOR-DEGREES.md) · [Counting constraints](../../sail/NEIGHBOR-TYPES.md)

```powershell
python sail/neighbor-types.py 33 --gram --control --out order33-general-profiles-rebuilt.json
python "$P/check_ten_six_populations.py"
python "$A/rebuild_clique_bounds.py" triangle 33 --replay
python "$A/rebuild_clique_bounds.py" triangle 33 --special --replay
python "$A/rebuild_clique_bounds.py" four 33 --replay
0..1 | ForEach-Object { python "$A/replay_codegree8_31.py" $_ --order 33 --endpoints 10 10 10 --proof-only --fresh }
0..7 | ForEach-Object { python "$A/rebuild_codegree33.py" 9 9 $_ 8 --replay }
0..1 | ForEach-Object { python "$A/rebuild_codegree33.py" 10 9 $_ 2 --replay }
python "$A/rebuild_codegree33.py" 10 10 0 1 --replay
```

The four-clique cases have 44,747 RUP additions. The two codegree-ten shards cover 93 and 92 endpoint graphs and check 1,100 and 310 additions. Codegree nine covers 2,336, 415 and 12 graphs for its three endpoint classes. This excludes all own-color pair codegrees above eight before any six-clique assumption.

## Six-cliques

For the clique exclusion use the separately regenerated finite covers for the maximum clique-color block degrees nine, eight and seven. The geometric and population prerequisites, the ten and six exclusions, and the exact cover counts are in the [geometric proof](atlas33_prereq/PREREQUISITES.md).

```powershell
python sail/six-nine-audit.py --regenerate --groups
Get-ChildItem $P -Filter 'six-nine-*-blue.jsonl.gz' | ForEach-Object {
    $pattern = $_.Name.Split('-')[2]
    python sail/six-eight-group-proof.py "sail/six-nine-$pattern-groups.json" $_.FullName --replay
}
python sail/clique-six-edge-book.py sail/six-edge-9-8-book.jsonl.gz --replay

python sail/six-high-sum-cover.py sail/six-high-sum-48.json sail/six-high-sum-47.json
python sail/six-clique-proofbook.py sail/six-high-sum-48.json sail/six-high-sum-48.jsonl.gz --replay
python sail/six-clique-proofbook.py sail/six-high-sum-47-four.json sail/six-high-sum-47.jsonl.gz --replay
python sail/six-eight-certify.py sail/six-eight-888886.json sail/six-eight-888886.jsonl.gz --labeled --replay
python sail/six-eight-certify.py sail/six-eight-888877.json sail/six-eight-888877-0.jsonl.gz sail/six-eight-888877-1.jsonl.gz sail/six-eight-888877-2.jsonl.gz sail/six-eight-888877-3.jsonl.gz --labeled --replay
python sail/six-eight-certify.py sail/six-eight-888866.json sail/six-eight-888866.jsonl.gz --labeled --replay
python sail/six-eight-certify.py sail/six-eight-888876.json sail/six-eight-888876-0.jsonl.gz sail/six-eight-888876-1.jsonl.gz --labeled --replay
python sail/six-eight-four.py --degrees 8886 --catalog sail/six-eight-four-8886.json --book sail/six-eight-four-8886.jsonl.gz --audit --replay
0..5 | ForEach-Object { python "$P/six_eight_recovery.py" --slice $_ 6 --replay }
0..5 | ForEach-Object { python "$P/six_eight_recovery.py" --one --slice $_ 6 --replay }

node sail/six-seven-blue.cjs six-seven-first-regenerated.json six-seven-small-regenerated.json
python -c "import json; from pathlib import Path; a=[('six-seven-first-regenerated.json','sail/six-seven-blue-survivors-r.json'),('six-seven-small-regenerated.json','sail/six-seven-small.json')]; assert all(json.loads(Path(x).read_text())==json.loads(Path(y).read_text()) for x,y in a)"
python sail/six-seven-ledger.py
python sail/six-seven-blue-lp.py --replay sail/six-seven-blue-four-lp.json
0..1 | ForEach-Object { python sail/six-seven-blue-lp.py --replay "sail/six-seven-five-$_.jsonl.gz" }
0..1 | ForEach-Object { python sail/six-seven-blue-lp.py --red-stars --replay "sail/six-seven-five-star-$_.jsonl.gz" }
python sail/six-seven-blue-cnf.py --input sail/six-seven-five-stars-open.json --book sail/six-seven-five-blue-rup.jsonl.gz --replay
0..3 | ForEach-Object { python "$P/recover_seven_terminal.py" $_ --replay }
```

The maximum-seven Node program regenerates 23,123 first-stage survivors from 59,623 signatures and 10,653 small-signature states. Both lists match the archived lists. The four terminal five-root shards cover 367 groups and 9,160 remaining states. The two large degree-eight runs check 326 four-root and 1,169 five-root records, then 35 four-root and 2,305 five-root records.

## Triangle and universal-vertex restrictions

```powershell
python sail/common-cycle-audit.py
python sail/common-five-cycle.py 33 1 sail/common-five-cycle-33-1.jsonl.gz --replay
python sail/common-five-cycle.py 33 2 sail/common-five-cycle-33-2.jsonl.gz --replay
python sail/common-five-cycle.py 33 0 sail/common-five-cycle-33-0-1.jsonl.gz --split 1 --replay
0..1 | ForEach-Object { python "$P/rebuild_triangle_cycle.py" cubes --slice $_ 2 --replay }
0..3 | ForEach-Object { python "$P/rebuild_triangle_cycle.py" closure --slice $_ 4 --replay }
4,5 | ForEach-Object {
    $case = $_
    0..1 | ForEach-Object { python "$P/rebuild_diamond_edge.py" $case --slice $_ 2 --replay }
}
0..1 | ForEach-Object { python "$P/rebuild_diamond_edge.py" 0 --slice $_ 2 --defer-graphs 38 42 --replay }
38,42 | ForEach-Object {
    $graph = $_
    0,1,2,5 | ForEach-Object { python "$P/rebuild_nine_four_roots.py" $graph $_ --replay }
    3,4 | ForEach-Object {
        $degree = $_
        0..6 | ForEach-Object { python "$P/rebuild_nine_four_roots.py" $graph $degree --row $_ --replay }
    }
}
```

The triangle-cycle cover has 75 replays. The degree-ten arithmetic uses the endpoint types `(10,7,7)` and `(10,8,8)`. For the remaining universal pair with degrees `(9,9)`, the two last graphs are 38 and 42. Their separate 36 cases contribute 295,857 RUP additions and four propagation contradictions. The host-to-formula implications are in the [degree-ten proof](atlas33_prereq/UNIVERSAL-TEN.md) and [degree-nine pair proof](atlas33_prereq/UNIVERSAL-NINE.md).

## Eight-pair profit

The [eight-pair proof](atlas33_prereq/EIGHT-PROFIT-CHAIN.md) binds the historical atlas and deficit inputs to the independent cover. The commands below regenerate the exact arithmetic prerequisites and handle the three saturated-side deficit cases. Replay both endpoint degree atlases with the grouped archive commands in the eight-pair proof, using each listed shard and the corresponding target table.

```powershell
0..7 | ForEach-Object { python "$A/replay_population33_without_deficits.py" $_ 8 --block-counts-only --replay }
python "$P/check_eight_profit_chain.py"
python sail/common-edge-anchors.py 7 8 8 sail/common-edge-anchors7-8-8.json --replay
python sail/common-edge-anchors.py 7 9 8 sail/common-edge-anchors7-9-8.json --replay
python sail/common-edge-lifts.py 7 "$A/33-atlas-88-64-direct.jsonl.gz" --degrees 8 8 --ids 64 --anchor --maxwise --replay
$waves = @(
    @{ Prefix = ''; Batch = 12; Shards = 4; Targets = '33-atlas-rebuild-targets.json' },
    @{ Prefix = 'round2-'; Batch = 3; Shards = 3; Targets = '33-atlas-round2-targets.json' },
    @{ Prefix = 'round3-'; Batch = 1; Shards = 2; Targets = '33-atlas-round3-targets.json' }
)
foreach ($a in 8,9) {
    foreach ($wave in $waves) {
        foreach ($shard in 0..($wave.Shards - 1)) {
            $book = "$A/33-atlas-$($wave.Prefix)$a-8-$shard.jsonl.gz"
            python sail/common-edge-aggregate.py 7 $a 8 $book --open-only --id-file "$A/$($wave.Targets)" --batch $wave.Batch --replay-present
        }
    }
}

python sail/maximum-eight-perfect-side.py sail/common-eight-star-filter2.json sail/maximum-eight-perfect-side2.json --replay
python sail/maximum-eight-perfect-host.py sail/maximum-eight-perfect-side2.json sail/maximum-eight-perfect-anchored.jsonl.gz --anchored --ids 111980 111981 --replay
0..1 | ForEach-Object { python "$A/replay_population33_without_deficits.py" $_ 2 --eight-minimum-deficit 1 --replay }
python sail/maximum-eight-one-deletion.py sail/common-eight-star-filter3.json sail/maximum-eight-one-deletion.json --replay
0..1 | ForEach-Object { python sail/one-deletion-host33.py sail/one-deletion-orbits33.json "sail/one-deletion-host33-$_.jsonl.gz" --slice $_ 2 --replay }
0..1 | ForEach-Object { python "$A/replay_population33_without_deficits.py" $_ 2 --eight-minimum-deficit 2 --replay }
python sail/two-deletion-signatures33.py sail/common-eight-star-filter3.json sail/two-deletion-signatures33.json --replay
python sail/two-deletion-host33.py sail/two-deletion-orbits33.json --replay-catalog
0..2 | ForEach-Object { python sail/two-deletion-host33.py sail/two-deletion-orbits33.json --proofs "sail/two-deletion-host33-$_.jsonl.gz" --slice $_ 3 --replay }
0..3 | ForEach-Object { python "$A/replay_population33_without_deficits.py" $_ 4 --deficit-three --replay }

0..2 | ForEach-Object { python sail/balanced-profit33.py 12 "$A/balanced-profit12-rebuilt-$_.jsonl.gz" --replay-present }
2389,2906,6825,6876,42218 | ForEach-Object {
    python sail/profit-deletion-orbits33.py 12 $_ "$A/balanced-profit12-orbits-$_.json.gz" --geometric --replay
    python sail/profit-pattern-host33.py "$A/balanced-profit12-orbits-$_.json.gz" "$A/balanced-profit12-host-$_.jsonl.gz" --replay
}
```

Run the six geometric signing replays using the Python snippet at the end of the eight-pair proof. The 23-sign terminal stage checks 125,003 RUP additions and one propagation contradiction. This supplies profit at most eleven.

## Seven-pair profit and the population list

The first seven-pair enumeration covers all 54 completed signings and regenerates the 111 possible graphs with profit at least ten. The first rooted table uses the 140 profiles and covers all seven graphs that also have capacity for profit eleven. With the resulting cap ten and the eight-pair cap eleven the exact population screen retains 39 profiles. Its smaller rooted table then covers the equality-ten cases, retaining every consistent degree assignment and packing.

```powershell
0..7 | ForEach-Object { python "$A/catalog_seven_profit10.py" --shard $_ --stride 8 --replay }
python "$A/rebuild_seven_profit33_from140.py"
python "$A/replay_order33_seven_first.py"
python "$A/check_seven_profit33_anchored.py" --indices 92 --profit 11 --fixed-packs --replay
0..3 | ForEach-Object { python "$A/replay_population33_without_deficits.py" $_ 4 --seven-profit 10 --eight-profit 11 --replay }
python "$A/rebuild_seven_profit33_from140.py" --refined
0..7 | ForEach-Object { python "$A/replay_refined_seven33.py" --slice $_ 8 --replay }
python "$A/replay_refined_seven33.py" --slice 55 111 --replay
45,92,93,94 | ForEach-Object {
    $g = $_
    0..1 | ForEach-Object {
        python sail/exterior-fixed-pack-orbits.py "$A/33-seven-profit10-from-refined.json" $g "$A/33-seven-fixed-$g-replay-$_.json" --order 33 --archive "$A/33-seven-profit10-refined-fixed-g$g-proofs" --slice $_ 2 --replay
    }
}
python "$A/replay_population33_without_deficits.py" 0 8 --profit-cover
```

The equality-ten stage covers 107 packing-family graphs and four fixed-packing cases across 123 orbits. The 1,120 final population relaxations yield 339 empty cases, 753 exact separators and a reproduced 28-row candidate list.

## Balanced population

```powershell
0..3 | ForEach-Object { python sail/neighborhood-cover-certificate.py "$A/near13-$_.jsonl.gz" --slice $_ 4 --replay }
0..3 | ForEach-Object { python sail/neighborhood-cover-certificate.py "$A/far13-$_.jsonl.gz" --slice $_ 4 --range 9 16 --replay }
python sail/balanced-neighborhood-count.py
0..3 | ForEach-Object { python "$A/replay_balanced_hosts.py" $_ 4 }
```

Each local shard covers 19 signings. Either a fourteen-edge six-set exists, in which case the 155 full-host formulas apply, or the local counts give exactly six monochromatic five-cliques in the chosen color through each of the 33 points. The latter would give 198 point–clique incidences, which is not divisible by five. [Balanced proof](../../sail/BALANCED-FOURTEEN.md)

## Population with fifteen elevated degrees

```powershell
python "$A/target33_saturation_bounds.py"
python "$A/replay_target33_tight_b_cover.py" --slice 0 2
python "$A/replay_target33_tight_b_cover.py" --slice 1 2
```

The [selector and terminal model](ORDER33-FINAL-PROFILE.md) reduce this population to 24 signings. Every signing has a checked refutation. The two full runs check 417,506 outer RUP additions, 299 deletion-orbit exclusions and the embedded exact or RUP subcertificates. Together with the balanced exclusion they reduce 28 candidates to 26 up to exchanging colors. Existence at order 33 remains open.
