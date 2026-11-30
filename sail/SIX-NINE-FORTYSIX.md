# An order-33 monochromatic six-clique has degree sum at most 45

Let the blocks of any Steiner triple system of order 33 be colored red and blue with no monochromatic sail. For a monochromatic six-clique in the pair graph, **the sum of the six block degrees in the clique color is at most 45**.

The earlier bound is 46, the maximum root degree is at most nine, and a degree-nine root has at most two degree-eight partners. All root degrees are at least six. With maximum eight, the two possible patterns at total 46 have been excluded. With maximum nine, a total of 46 forces exactly \((9,8,8,7,7,7)\). [Earlier sum bound](SIX-HIGH-SUM.md) · [Degree-nine edge reduction](CLIQUE-SIX-EDGE.md) · [Maximum-eight projections](SIX-EIGHT-VIEWS.md)

Label the roots by bits \(1,2,4,8,16,32\) in decreasing degree order. For the degree-nine root and either degree-eight root, there are two or three free common red neighbors, all of signature exactly those two roots, by the degree-nine/eight edge theorem. Both pairs cannot have only two free common neighbors.

An independent labeled-subset enumeration applied to this single degree pattern gives exactly the same 242 possible twelve-signature multisets as the archived maximum-nine table. Of those, only the five rows below pass the edge test. Each exhibits a size-four signature \(s\) and exactly two free points whose signatures cover its two missing roots. The six mandatory private-pair edges from the four-signature point require **at least three** free points covering the missing pair. This last necessity applies to arbitrary root degrees and excludes all five rows. [Counting proof](SIX-HIGH-SUM.md) · [Enumerator and all five witnesses](six-nine-fortysix.py) · [Original catalog](six-general-33-max9.json)

| Twelve free signatures | Four-signature mask | Free completions covering its missing pair |
|---|---:|---:|
| 2, 3, 3, 5, 5, 5, 25, 30, 41, 46, 49, 54 | 30 | 2 |
| 3, 3, 3, 5, 5, 5, 24, 30, 41, 46, 49, 54 | 30 | 2 |
| 3, 3, 3, 5, 5, 6, 25, 28, 41, 46, 49, 54 | 46 | 2 |
| 3, 3, 3, 5, 5, 12, 22, 25, 41, 46, 49, 54 | 46 | 2 |
| 3, 3, 3, 5, 5, 14, 22, 25, 41, 44, 49, 54 | 54 | 2 |

```sh
python sail/six-nine-fortysix.py
```
