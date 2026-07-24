# Projective quotient homology and symmetry representations

这个项目用 SageMath 计算射影几何拟阵

$$
M=PG(R-1,q)
$$

的固定底集 quotient poset、proper order complex、约化同调，以及
自然对称群在顶同调上的复表示。对真实有限域 $q\ge2$，该群是
$PGL_R(q)$；对形式参数 $q=1$，程序使用下面明确说明的组合模型。

项目目录位于 `Desktop\development`，运行时缓存被定向到 WSL 的
`/tmp`；不会向 Obsidian vault 写枚举文件或缓存。

## 1. 采用的精确定义

所有拟阵都在同一个带标号底集 $E$ 上。程序采用

$$
N\le_Q M
\iff
M\twoheadrightarrow N
\iff
\mathcal L(N)\subseteq\mathcal L(M).
$$

这等价于恒等映射 $E\to E$ 是 strong map，不只是 weak map。
程序中的 proper part 是

$$
\bar Q(M)=Q(M)\setminus\{0_E,M\},
$$

其中 $0_E$ 是所有元素都是 loop 的唯一秩零拟阵。完整 $Q(M)$
若保留极大元或极小元，其 order complex 是锥，约化同调会平凡。

参数特意不用含混的 $r$：

- `--vector-rank R`（同义参数 `--matroid-rank R`）表示向量空间维数和
  拟阵秩；
- 射影几何是 $PG(R-1,q)=\mathbb P^{R-1}(\mathbb F_q)$；
- proper complex 顶维是 $R-2$；
- 也可以写 `--projective-dimension d`，此时内部取 $R=d+1$。

### $q=1$ 的组合约定

不存在阶为 $1$ 的普通有限域，所以程序不会调用 `GF(1)`。输入
`--q 1` 时采用

$$
PG(R-1,1):=U_{R,R},
$$

即 $R$ 个元素上的自由拟阵；其 flat lattice 是布尔格 $2^{[R]}$，
自然对称群是

$$
\operatorname{Aut}(U_{R,R})=S_R.
$$

因为任意 $[R]$ 上拟阵的 flat family 都包含于 $2^{[R]}$，所以
$Q(U_{R,R})$ 正是 $[R]$ 上全部带标号拟阵按 quotient relation
组成的偏序集。

因此 $q=1$ 与 $q\ge2$ 共享 quotient、链复形、同调和 character
计算流程，但不共享有限域/射影坐标构造。报告会标记
`F1_combinatorial_free_matroid`，不会把 $S_R$ 冒充为真实的
$PGL_R(1)$。

## 2. 运行

本机 SageMath 10.7 位于 WSL Conda 环境：

```text
/home/kaelvio/miniconda3/envs/sage/bin/sage
```

WSL 启动时当前会打印一条 localhost 代理/NAT 警告；本项目只做本地
计算，不受影响。若以后需要从 WSL 联网安装包，再单独处理代理配置。

从 PowerShell 在项目目录运行 Fano 例子：

```powershell
.\run_wsl.ps1 `
  --vector-rank 3 `
  --q 2 `
  --homology-mode both `
  --reference-check
```

运行 $PG(3,2)$：

```powershell
.\run_wsl.ps1 `
  --vector-rank 4 `
  --q 2 `
  --homology-mode shellable-euler `
  --representation character
```

运行 $\mathbb F_1$ 组合模型 $U_{4,4}$：

```powershell
.\run_wsl.ps1 `
  --vector-rank 4 `
  --q 1 `
  --homology-mode both `
  --reference-check
```

查看所有参数：

```powershell
.\run_wsl.ps1 --help
```

真实有限域默认把报告写到 `outputs/pg_rank_R_q_Q.json`；$q=1$
默认写到 `outputs/f1_uniform_rank_R.json`。只有加
`--dump-objects` 才会把每个 quotient 的全部 flat bitmask 写进 JSON。
仓库当前附有实际生成的 $U_{3,3}$、$U_{4,4}$、$PG(2,2)$、
$PG(2,3)$ 与 $PG(3,2)$ 报告。

## 3. 两种同调模式

`--homology-mode matrix` 会真正构造增广稀疏边界矩阵，检查
$\partial^2=0$，并在 `QQ` 或 `GF(p)` 上计算矩阵秩。它适合小例子。

`--homology-mode shellable-euler` 不计算大边界矩阵。它使用 proper
quotient complex 的纯性和 shellability，因而积分约化同调无挠且只
集中在顶维；顶 Betti 数由

$$
\widetilde\chi=-1+f_0-f_1+\cdots
$$

得到。JSON 会明确标出这个 theorem boundary，避免把理论推断误写成
已经执行的大矩阵计算。

`auto` 在单纯形总数不超过阈值时执行矩阵法，否则使用
shellability/Euler；`both` 会执行两者并交叉核验。

## 4. 表示如何计算

当 $q\ge2$ 时，程序从同一组规范射影坐标同时构造 $PG(R-1,q)$ 和
$PGL_R(q)$ 的点置换作用。不能直接混用 Sage 的
`matroids.PG(...)` 与 `PGL(...)` 的默认点标签，因为它们的标签未必
对齐。当 $q=1$ 时，底集就是 $U_{R,R}$ 的 $R$ 个元素，作用群直接
取 $S_R$。

对每个共轭类代表 $g$，程序计算固定的 quotient chains 数
$f_k(g)$。群作用保持拟阵秩，所以一条被集合意义固定的链会逐点
固定，没有 orientation sign。由 Hopf trace，

$$
\chi_{\widetilde H_{R-2}}(g)
=
(-1)^{R-2}
\left(
-1+\sum_{k=0}^{R-2}(-1)^k f_k(g)
\right).
$$

有限群的复表示由 character 唯一决定；因此无需构造巨大的同调作用
稠密矩阵。Sage/GAP 再把这个 character 分解为不可约 character。
报告保留 GAP character-table row、维数、重数和完整 character
vector；一般 $q,R$ 下不会擅自给各行附上 Steinberg 等族名。
在 $q=1$ 分支中，不可约 $S_R$-表示会另外用分拆
$[\lambda]$ 标记；标签通过实际 Specht character vector 匹配，而不
依赖 GAP 行顺序。

## 5. 代码结构

```text
quotient_homology/
  finite_geometry.py   q>=2 的 PG/PGL 与 q=1 的 U(R,R)/S_R 模型
  flat_matroid.py      flat bitmask、modular cut、elementary quotient
  quotient_poset.py    Higgs/modular-cut BFS、偏序、全部严格链
  homology.py          增广边界矩阵与 shellability/Euler 两种模式
  representation.py    对称群轨道、固定链 character、GAP 不可约分解
  reference.py         极小例子的定义级暴力真值后端
scripts/
  compute.py           命令行入口与 JSON 报告
tests/
  test_small.py        可重复回归测试
docs/
  ALGORITHM.md         数学公式与完备性说明
  VERIFICATION.md      本机实际运行过的核验
```

主算法不会只枚举线性投影 $V\to V/K$。一般 quotient 不必仍在
$\mathbb F_q$ 上可表示；只枚举子空间投影会在 $R=4$ 等情形漏掉
partial spreads 所对应的大量对象。

## 6. 自动报告的附加信息

除三项核心结果外，JSON 还包含：

- 射影点数、flat 总数及按秩分层；
- quotient 按秩分层、Hasse cover 数和按秩类型计数；
- 所有可比对按秩类型计数、proper $f$-vector、Möbius 数；
- 边界矩阵形状、秩、Betti 数和 $\partial^2=0$ 检查；
- 对称群阶、生成元、quotient 轨道大小及稳定子阶；
- 各链群的群轨道数、轨道大小和稳定子阶直方图，因此可审计
  $C_k=\bigoplus_{[c]}\operatorname{Ind}_{G_c}^G\mathbf1$；
- 每个共轭类的固定点、固定 quotient、固定链与同调 character；
- 不可约重数及维数重构检查；
- 各阶段运行时间和安全阈值。

## 7. 复杂度边界

modular cuts 用 Next-Closure 枚举，不会先扫描
$2^{|\mathcal L|}$ 个子集；但 quotient 数本身可能呈指数增长，所以
算法仍然是输出敏感、最坏指数的。`--max-quotients`、
`--max-cuts-per-object`、`--max-chains` 和 `--max-group-order` 会在
失控前停止。

`reference.py` 则故意扫描所有 flat 子族，只用于很小的真值核验。
它与实用后端在 $PG(2,2)$ 的全部 32 个 quotients 上逐对象一致。

更详细的正确性说明见 [docs/ALGORITHM.md](docs/ALGORITHM.md)，已执行的
数值核验见 [docs/VERIFICATION.md](docs/VERIFICATION.md)。
