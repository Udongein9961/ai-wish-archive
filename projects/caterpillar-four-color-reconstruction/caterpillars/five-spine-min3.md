# 五点主干每处至少三叶的全局四色重建

**定理。** 设毛虫树恰有五个非叶顶点，每个非叶顶点至少挂三片叶。若另一棵毛虫树有相同的普通四色主特化 $P_4$，则两棵树同构。竞争树的主干长度、最低挂叶数及最大挂叶数均不受限制。 [原猜想 6.2](https://arxiv.org/html/2610.31785v1#S6)

[五点主干长度定理](five-spine-longer-comparisons.md)迫使竞争树也有五点主干。[三叶门槛判据](five-spine-three-leaf-recognition.md)继而迫使竞争树每点至少三叶。因此只需列出五点三叶门槛内的比较。

| 待重建树的挂叶条件 | 已证明的覆盖 |
| --- | --- |
| 每处至少四叶 | [四叶重建](five-spine-min4.md) |
| 至少两处恰挂三叶 | [多处三叶重建](five-spine-multiple-threes.md) |
| 只有中央恰挂三叶 | [同中央值重建](five-spine-single-three-boundary.md#中央恰挂三叶) |
| 只有第二或第四位恰挂三叶 | [偶位三叶重建](five-spine-even-three-centers.md) |
| 只有一个端点恰挂三叶 | [同中央值](five-spine-single-three-boundary.md#端点恰挂三叶)、[不同中央值中较小值为四](five-spine-end-three-low.md)、[不同中央值均至少为五](five-spine-end-three-high-center.md) |

低次系数给出三叶位置的类型，防止不同类型间的碰撞。门槛判据还区分所有包含零、一或两叶位置的竞争树。必要时把序列反转，得到同一棵毛虫树。

各子证明使用精确整数计算重放。单位根与方差约束将整数参数保留在有限余数类型上，每个类型可含无穷多个挂叶序列。Lean 4 核验关键算术及指定余数证书，图着色和完整的类型遍历由组合论证与精确脚本覆盖。有限文献检索未发现相同的无界全局重建定理，发表优先权待独立确认。 [复现记录](VERIFICATION.md)
