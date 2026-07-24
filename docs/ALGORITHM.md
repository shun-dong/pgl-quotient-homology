# 算法与正确性边界

## 1. 输入模型与 $q=1$ 的语义边界

当 $q\ge2$ 是素数幂时，程序构造真实有限域 $\mathbb F_q$ 上的
$PG(R-1,q)$，自然群为 $PGL_R(q)$。

当 $q=1$ 时，Sage 不能也不应构造 `GF(1)`：普通域要求
$0\ne1$，所以不存在只有一个元素的域。本项目采用组合约定

$$
PG(R-1,1):=U_{R,R}.
$$

此时

$$
\operatorname{cl}(A)=A,\qquad
\mathcal L(U_{R,R})=2^{[R]},\qquad
\operatorname{Aut}(U_{R,R})=S_R.
$$

又因为每个 $[R]$ 上拟阵 $N$ 都满足

$$
\mathcal L(N)\subseteq2^{[R]}=\mathcal L(U_{R,R}),
$$

所以 $Q(U_{R,R})$ 恰是 $[R]$ 上全部带标号拟阵构成的 quotient
poset。

这不是把有限域公式机械代入 $q=1$，而是单独定义输入拟阵及其自然
群。两条分支在构造初始 flat lattice 和群作用后，统一进入同一个
quotient BFS、链复形、同调和 character 流程。报告分别标记
`finite_field_projective_geometry` 与
`F1_combinatorial_free_matroid`。

## 2. flat-family 是真值表示

底集 $E=\{0,\dots,n-1\}$ 固定并带标号。一个 flat 用 Python 整数的
bitmask 表示。一个拟阵由

$$
\{(F,r(F)):F\in\mathcal L(M)\}
$$

表示。

这里不能按抽象拟阵同构去重：$Q(M)$ 的对象都在同一个带标号底集
上。两个对象相同，当且仅当其 flat families 完全相同。自然群轨道在
完整枚举后另算。

固定底集的 quotient 判据是

$$
M\twoheadrightarrow N
\iff
\mathcal L(N)\subseteq\mathcal L(M).
$$

所以 flat-family inclusion 同时给出对象的真值、偏序比较和群作用后
的 canonical key。

## 3. elementary quotient 与 modular cut

设当前拟阵为 $A$。modular cut
$\mathcal C\subseteq\mathcal L(A)$ 满足：

1. 向上封闭；
2. 若 $F,G\in\mathcal C$ 是 modular pair，则
   $F\cap G\in\mathcal C$。

只枚举

$$
\varnothing\ne\mathcal C\ne\mathcal L(A).
$$

空 cut 对应 coloop extension，收缩后不降秩；整个 lattice 对应 loop
extension，也不给 proper elementary quotient。

相应 elementary quotient $A_{\mathcal C}$ 的秩函数可写为

$$
r_{A_{\mathcal C}}(X)
=
r_A(X)
-
\mathbf1_{\{\operatorname{cl}_A(X)\in\mathcal C\}}.
$$

实现使用等价的 flat 公式：

$$
\boxed{
\mathcal L(A_{\mathcal C})
=
\mathcal C
\cup
\{F\notin\mathcal C:
\nexists\,G\in\mathcal C,\ F\lessdot_A G\}.
}
$$

因此被删除的 flats 恰是

$$
\{F\notin\mathcal C:
\exists\,G\in\mathcal C,\ F\lessdot_A G\}.
$$

证明只需检查 flat 判据。若 $F\notin\mathcal C$，则新秩
$r'(F)=r_A(F)$。对 $x\notin F$，
$\operatorname{cl}_A(F\cup x)$ 覆盖 $F$。若这个 cover 落在
$\mathcal C$，它的秩同时下降一，于是加入 $x$ 不增新秩，$F$
不再是 flat；反之每个 $x$ 都增秩。若 $F\in\mathcal C$，向上
封闭保证它仍是 flat，但秩下降一。

这也给出一个简单符号检查：取 $\mathcal C=\{E\}$，结果是
truncation，原 hyperplanes 正是被删除的 flats。

## 4. 为什么 modular cuts 没有暴力扫描

定义有限集合上的闭包算子 $\phi$：

1. 对 seed 中每个 flat 加入其全部上方 flats；
2. 对当前集合内每个 modular pair 加入其 meet 的全部上方 flats；
3. 重复直到稳定。

modular cuts 恰是 $\phi$ 的闭集。`flat_matroid.py` 使用 Ganter
Next-Closure 枚举所有闭集，再排除空集和全集。它是完备且输出敏感
的，不需要预先扫描 flat lattice 的所有子集。

注意 modularity、join、cover 和 rank 都在“当前 quotient”的 flat
lattice 中重算，不能复用原始射影几何的数据。

## 5. 为什么 BFS 得到完整 $Q(M)$

从 $M$ 开始，对每个当前对象枚举全部 proper modular cuts，构造
全部 elementary quotients，并按 flat-family 去重。每条边下降一个
拟阵秩。

Higgs factorization 说明任意 corank $k$ quotient 都可以分解成
$k$ 个 elementary quotients。因此：

- 每一步确实是 quotient，传递性保证没有误收；
- 任意 quotient 都出现在某条 elementary-quotient chain 上，所以
  BFS 不会漏。

程序结束后还检查：任意 flat inclusion 且 rank 相差一的对象对，都
确实出现在生成的 Hasse edges 中。

## 6. 定义级 reference backend

有限集族 $\mathcal F\subseteq2^E$ 是某个拟阵的 flat family，当且
仅当：

1. $E\in\mathcal F$；
2. $\mathcal F$ 对交封闭；
3. 对每个 $F\in\mathcal F$，其所有 upper covers
   $G_1,\dots,G_s$ 的差集
   $$
   G_1\setminus F,\dots,G_s\setminus F
   $$
   两两不交并分割 $E\setminus F$。

`reference.py` 扫描所有满足
$E\in\mathcal F\subseteq\mathcal L(M)$ 的子族，并直接检查这三个
公理。它与 modular-cut BFS 不共享生成逻辑，适合作为极小参数的真值
oracle；代价是 $2^{|\mathcal L(M)|-1}$。

## 7. order complex 与链复形

proper poset 为

$$
P=\bar Q(M)=Q(M)\setminus\{0_E,M\}.
$$

$k$-单形是任意长度 $k+1$ 的严格链

$$
N_0<N_1<\cdots<N_k.
$$

程序枚举全部严格链，包括跳过中间秩的非饱和链；只枚举 Hasse 路径会
漏掉低维面。

边界是

$$
\partial_k[N_0<\cdots<N_k]
=
\sum_{i=0}^k(-1)^i
[N_0<\cdots<\widehat N_i<\cdots<N_k].
$$

约化链复形还包含 augmentation
$\partial_0:C_0\to C_{-1}$，把每个顶点送到 $1$。

在域 $K$ 上，

$$
\widetilde b_k
=
\dim C_k-\operatorname{rank}\partial_k
-\operatorname{rank}\partial_{k+1}.
$$

小规模 matrix 模式实际构造 Sage 稀疏矩阵，检查
$\partial_{k-1}\partial_k=0$ 并计算精确秩。

## 8. 大规模同调的 theorem boundary

proper quotient order complex 是纯 shellable 的，所以其积分约化同调
无挠且只集中在顶维

$$
d=R-2.
$$

因此

$$
\mu_Q
=
\widetilde\chi(P)
=
-1+\sum_{k=0}^d(-1)^k f_k,
\qquad
\widetilde b_d=(-1)^d\mu_Q.
$$

`shellable-euler` 模式只执行链计数和这个公式；它没有执行大矩阵秩。
JSON 中会记录理论来源。`both` 模式只在可承受的小例子中把它与真实
边界矩阵结果比较。

## 9. 对齐的自然群作用

对 $q\ge2$，令 $V=\mathbb F_q^R$。每个射影点使用“首个非零坐标
归一成 $1$”的规范代表。程序枚举 $V$ 的子空间来构造初始 flat
lattice。

再令 $GL_R(q)$ 的生成元作用在同一组规范点上，得到一个置换群。其
核恰为标量矩阵，所以程序检查

$$
|G|=\frac{|GL_R(q)|}{q-1};
$$
这个像就是 $PGL_R(q)$。没有加入 Frobenius automorphism，所以不是
$P\Gamma L$。

对 $q=1$，不执行上述任何有限域步骤。初始拟阵是 $U_{R,R}$，程序
直接使用 $S_R$ 对底集 $[R]$ 的自然置换作用。

若点置换为 $g$，则

$$
\mathcal L(gN)=\{gF:F\in\mathcal L(N)\}.
$$

flat-family canonical key 把它转换成 $Q(M)$ 上的置换。程序对群生成元
计算 quotient 轨道、轨道大小和稳定子阶。

程序也计算每个 chain basis 上的轨道大小和稳定子阶直方图。由

$$
C_k
\cong
\bigoplus_{[c]\in G\backslash\operatorname{Chains}_k}
\operatorname{Ind}_{G_c}^{G}\mathbf1,
$$

这些数据给出 chain permutation representations 的可人工核验中间
形式，而不会把所有 chains 或稳定子生成元写入报告。

## 10. 顶同调 character

对每个共轭类代表 $g$，设 $f_k(g)$ 是固定的 $k$-chains 数。
因为群作用保持 quotient rank，若一条链被集合意义保持，它的每个顶点
都必须被固定；因此 chain trace 就是 $f_k(g)$，没有 orientation
twist。

在顶维集中成立时，equivariant Euler–Poincaré/Hopf trace 给出

$$
\boxed{
\chi_{\widetilde H_d}(g)
=
(-1)^d
\left(-1+\sum_{k=0}^d(-1)^k f_k(g)\right).
}
$$

等价地，它是 fixed quotient poset 的 Möbius 数乘 $(-1)^d$。

如果没有 shellability/同调集中结论，同一个交错和只能称为虚同调
character，不能冒充某一维同调的实际 character。项目针对的 quotient
complex 有该理论保证，报告仍显式保留此边界。

最后由 Frobenius scalar product

$$
m_\psi
=
\frac1{|G|}
\sum_C|C|\chi(c)\overline{\psi(c)}
$$

得到不可约重数。程序检查所有重数为非负整数，并检查

$$
\sum_\psi m_\psi\dim\psi=\chi(1).
$$

在一般参数下，GAP 行号和完整 character vector 是可核验的真值；
同维数的不同不可约表示不会被合并。

对 $q=1$，程序还用 Specht representations 的实际 character vectors
匹配 $S_R$ 不可约表示，并输出分拆标签 $[\lambda]$；它不假定 GAP
character-table row 的顺序稳定。
