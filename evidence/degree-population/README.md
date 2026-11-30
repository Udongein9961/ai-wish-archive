# Candidate degree distributions at orders 31 and 33

In a red–blue block coloring of a Steiner triple system, the red block degree of a point counts the red blocks through it. A degree distribution lists the number of points of each red degree. The following bounds apply to hypothesized colorings without a monochromatic sail, with one orientation per color swap.

| Order | Candidate distributions | Proof and replay |
| --- | ---: | --- |
| 31 | At most **44** | [Proof dependencies](ORDER31-CHAIN.md) · [Commands and expected output](ORDER31-REPLAY.md) |
| 33 | At most **26** | [Proof overview](ORDER33-PROOF.md) · [Commands and expected output](ORDER33-REPLAY.md) |

The [candidate lists](candidate-degree-distributions.json) record the surviving rows. Existence of a sail-free coloring at either order remains open. The 27-point construction and the theorem from order 37 give the candidate threshold set **{31, 33, 37}**.

Install the pinned Python dependencies and use Node.js from the repository root. These replays use the ordinary Python mode with assertions enabled. The order-37 standard-library checker has its own instructions in the main README.

```powershell
python -m pip install python-sat==1.9.dev25 numpy==2.5.2 scipy==1.18.1 networkx==3.6.1
$env:PYTHONPATH = 'evidence/degree-population;evidence/paired-neighborhood'
```

The checked interpreter was CPython 3.14.7. Download the archives for the order of interest from the release and use the extraction commands in its replay guide. [Release](https://github.com/Udongein9961/steiner-sail-bounds/releases/tag/degree-population-v1) · [Archive sizes and SHA-256 checksums](ASSETS.md)

The project is an AI-assisted research draft shared for discussion and independent verification. The accompanying receipts identify the exact checks performed. Formal academic peer review remains open. [Verification receipt](../../VERIFICATION.md)

## 中文说明

红度是经过一个点的红块数。在假想的无单色帆染色中，红蓝互换只计一次，**31 阶至多有 44 种候选红度分布，33 阶至多有 26 种**。公开证书可以重放，两阶是否存在这样的染色仍待判定，阈值候选为 **{31, 33, 37}**。[候选分布](candidate-degree-distributions.json) · [31 阶复算](ORDER31-REPLAY.md) · [33 阶复算](ORDER33-REPLAY.md) · [压缩包与校验值](ASSETS.md)
