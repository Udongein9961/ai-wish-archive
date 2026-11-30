# Packed replay traces

The five archives contain relative paths. They are attached to the [degree-population release](https://github.com/Udongein9961/steiner-sail-bounds/releases/tag/degree-population-v1).

| Asset | Contents | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| `order31-codegree-rup.zip` | 1,127 RUP proofs and 14 endpoint catalog indices | 950,867,039 | `46f6eca568f45176b194119ac1d56b81a6d4be59a181116f823430a2ae689b17` |
| `order31-six-clique-rup.zip` | 15 proofbooks and two six-clique catalogs | 324,801,501 | `9fbcd9dd319ea908ec30b7d13659f6b397447133402c644125bdeb05d928a3c7` |
| `order31-other-proof-chain.zip` | Remaining order-31 data for the positive deficit, saturated neighborhoods, profit and integer population screens | 220,547,558 | `2780683e307c61dcf3d7bb4376cdba4c59d25f14d1b477bc28bad56376bc4145` |
| `order33-final-degree-profile-rup.zip` | The 24 complete balanced-root signing proofs and their embedded subcertificates | 24,693,713 | `c1569804b9eed45e0c680dc1c6e8fa47d12bec8a18b5b87ef6cecf59dfdba7ad` |
| `order33-proof-chain.zip` | Order-33 geometric prerequisites, sign and host certificates and integer screens | 921,891,235 | `dcf190f360aa62a55eac4d42c9fb3b6a89d0fc789a52dcb1aed5ec52b8a3da5c` |

The order-31 archive stores the compressed proofs and endpoint indices. The replay regenerates each CNF from the bounded endpoint graph and checks every proof addition by reverse unit propagation. To run one of its endpoint families from the extracted asset, supply the location with `--trace-root` and include `--proof-only --fresh`.

```text
python -m zipfile -e order31-codegree-rup.zip order31-codegree-rup
python evidence/degree-population/replay_codegree8_31.py 0 --endpoints 8 9 10 --trace-root order31-codegree-rup --proof-only --fresh
```

This example checks one endpoint graph and 10,572 RUP additions. `ORDER31-CHAIN.md` enumerates the other relevant endpoint families and shards.

Extract the six-clique archive beside the degree-population replay scripts. The first command regenerates 19,853 signatures and checks their assignment to 2,141 projections. The second replays the complete projection cover, including the RUP proofs and the nine integer count exclusions.

```text
python -m zipfile -e order31-six-clique-rup.zip evidence/degree-population
python evidence/degree-population/rebuild_six31_from83.py --verify
python evidence/degree-population/replay_six31_cover.py --replay
```

Extract the order-33 asset beside the replay scripts. The two signing replays each check 12 of 12 signings.

```text
python -m zipfile -e order33-final-degree-profile-rup.zip evidence/degree-population
python evidence/degree-population/replay_target33_tight_b_cover.py --slice 0 2
python evidence/degree-population/replay_target33_tight_b_cover.py --slice 1 2
```
