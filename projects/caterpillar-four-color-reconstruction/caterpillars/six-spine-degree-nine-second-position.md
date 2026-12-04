# 第二点两叶的局部换序判据

设两棵六点主干毛虫树都可定向为 $(a,2,c,d,e,f)$ 的形状，其余各点至少七叶，并具有相同的普通四色多项式 $P_4$。记 $A=a+c+e$、$B=2+d+f$。假定已从共同数据确定无序对 $\{A,B\}$，且 $A\equiv B\pmod3$。若 $a\equiv1\pmod3$，或 $a\equiv2\pmod3$ 且 $d-c\not\equiv1\pmod3$，则这两棵树同构。

只在第二点取零的词及全正色词可能贡献至十二阶。记 $J_i=[q^i]P_4$，写 $z=d-c$。固定 $a,A,B$ 后，直接按这些词展开得到

$$
\begin{aligned}
J_{10}&=2(A+B)-a+20,\\
J_{11}&=U(a,A,B)+4z,\\
J_{12}&=V(a,A,B)+2c+2z^2+6z+4(A-a)z.
\end{aligned}
$$

交换 $A,B$ 后，$U$ 的变化是 $(a-8)(A-B)$，$V$ 的变化是

$$
-\frac{A-B}{2}\bigl((8-a)(A+B)+a^2-16a+18\bigr).
$$

树阶先给出 $A+B$，故 $J_{10}$ 固定 $a$。若两候选的有序 $A,B$ 都相同，$J_{11}$ 固定 $z$，$J_{12}$ 固定 $c$，从而恢复全部挂叶数。以上恒等式的总次数至多三，可用 56 个整数单纯形点精确重放。脚本另用 56 个完整多项式检验。[公式重放](check-six-spine-degree-nine-second-position.mjs)

否则记 $w=A-B\ne0$，第二棵树对应的有序交替和为 $B,A$。由等 $J_{11},J_{12}$ 得

$$
z'-z=-w(a-8)/4,\qquad c'-c=wC/16,\qquad
C=-(a-4)(a-8)w-4a^2+8az+12a-32z-24.
$$

记 $x=(a,2,c,d,e,f)$，则候选向量之差为 $wD/16$，其中

$$
D=(0,0,C,C-4(a-8),-16-C,16-C+4(a-8)).
$$

整数化方差是 $(x-\mathbf 3)^\mathsf{T}M(x-\mathbf 3)$，$M_{ij}=(-1)^{|i-j|}3^{5-|i-j|}$。两方差相同且 $w\ne0$，故将方差差乘 $256/w$ 得

$$
32(x-\mathbf 3)^\mathsf{T}MD+wD^\mathsf{T}MD=0.
$$

模三时，$w\equiv0$，矩阵 $M$ 只在两个端点相互配对的位置为 $-1$，且 $D_1=0$。故必须 $aD_6\equiv0$。另一方面

$$
D_6\equiv a^2+a-1-(2a-2)z\pmod3.
$$

若 $a\equiv1$，右端为一。若 $a\equiv2$，右端为 $2-2z$，所给条件下亦非零。因此有序 $A,B$ 无法交换。这给出了处理若干首项为 $4q^9$ 的整数格所需的排除式。[四色距离方差](ps4-variance.md) · [Lean 算术](SixSpineDegreeNineTwoLeafEndpoint.lean)
