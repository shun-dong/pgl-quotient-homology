# 已执行的核验

本文件只记录在当前 WSL SageMath 10.7 环境中实际运行过的检查。

## 1. 快速测试

命令：

```powershell
wsl.exe -d Ubuntu -- env `
  DOT_SAGE=/tmp/pgl-quotient-homology/sage `
  PYTHONDONTWRITEBYTECODE=1 `
  /home/kaelvio/miniconda3/envs/sage/bin/sage -python `
  /mnt/c/Users/liuSu/Desktop/development/pgl-quotient-homology/tests/test_small.py
```

结果：

```text
Ran 9 tests
OK (skipped=1)
```

默认跳过的是 $PG(3,2)$ 慢回归；其余实际执行并通过：

- $q=1$ 分支的 $U_{3,3}$、$U_{4,4}$、$S_3/S_4$ character 与
  Specht 分拆标签；
- $PG(1,2)$ 的 quotient 层数、四个 proper 顶点和
  $\widetilde H_0\cong\mathbb Z^3$；
- $PG(2,2)$ 的全部 quotient、链、边界矩阵和 PGL character；
- $PG(2,3)$ 的层数、$f$-vector 和顶 Betti 数；
- Fano 的定义级 flat-subfamily oracle 与 modular-cut BFS 逐对象一致。

随后还实际运行了：

```powershell
.\run_tests.ps1 -Slow
```

结果为 9 个测试全部通过；慢测试同时锁定 $PG(3,2)$ 的 quotient
层数、$f$-vector、14 个共轭类数据的多重集及全部不可约重数。

## 2. $q=1$：$U_{R,R}$ 与 $S_R$

这里没有调用 `GF(1)`。程序实际构造自由拟阵

$$
PG(R-1,1):=U_{R,R}
$$

并使用自然群 $S_R$。

### $R=3$

命令：

```powershell
.\run_wsl.ps1 `
  --vector-rank 3 `
  --q 1 `
  --homology-mode both `
  --reference-check
```

实际得到：

$$
|Q_i|=(1,7,7,1),\qquad
f=(14,22),\qquad
\widetilde H_1\cong\mathbb Z^9.
$$

真实边界秩为 $(1,13)$。定义级 flat-subfamily oracle 与
modular-cut BFS 在全部 16 个 quotients 上一致。$S_3$-表示分解为

$$
\widetilde H_1
\cong
2[3]\oplus3[2,1]\oplus[1,1,1].
$$

### $R=4$

命令：

```powershell
.\run_wsl.ps1 `
  --vector-rank 4 `
  --q 1 `
  --homology-mode both `
  --reference-check
```

实际得到：

$$
|Q_i|=(1,15,36,15,1),
$$

$$
f=(66,357,406),\qquad
\widetilde H_2\cong\mathbb Z^{114}.
$$

增广边界矩阵的秩依次为 $(1,65,292)$；定义级 oracle 与 BFS 在全部
68 个 quotients 上一致。$S_4$-表示分解为

$$
\widetilde H_2
\cong
8[4]\oplus17[3,1]\oplus10[2,2]
\oplus11[2,1,1]\oplus2[1,1,1,1].
$$

按共轭类 $1,(12),(12)(34),(123),(1234)$ 排列，同调 character 为

$$
(114,12,2,0,0).
$$

两个 JSON 都明确记录
`model_kind=F1_combinatorial_free_matroid`、
`is_actual_finite_field=false`，群名分别为 `S_3`、`S_4`。

## 3. $PG(2,2)$：真实边界矩阵与表示

端到端命令：

```powershell
.\run_wsl.ps1 `
  --vector-rank 3 `
  --q 2 `
  --homology-mode both `
  --reference-check `
  --validate-children `
  --output outputs/pg_rank_3_q_2.json
```

实际结果：

```text
quotient levels = (1,15,15,1)
proper f-vector = (30,78)
d0 shape/rank = (1 x 30)/1
d1 shape/rank = (30 x 78)/29
d0*d1 = 0
reduced H1 = Z^49
```

定义级 oracle 扫描了 $2^{15}=32768$ 个含 top 的 flat subfamilies，
恰有 32 个满足 matroid flat axioms，并与 BFS 的 32 个对象完全相同。

$PGL_3(2)$ 的共轭类数据：

| 元素阶 | 类大小 | 固定射影点 | $\chi_{H_1}$ |
|---:|---:|---:|---:|
| 1 | 1 | 7 | 49 |
| 2 | 21 | 3 | 9 |
| 4 | 42 | 1 | 1 |
| 3 | 56 | 1 | 1 |
| 7 | 24 | 0 | 0 |
| 7 | 24 | 0 | 0 |

GAP 分解实际得到

$$
H_1
\cong
2V_1\oplus4V_6\oplus V_7\oplus2V_8.
$$

这与
$\mathbb C[\mathscr P\times\mathscr L]$ 的预期分解一致。

## 4. $PG(2,3)$

端到端运行实际枚举得到

$$
|Q_i|=(1,27,27,1),
\qquad
f=(54,222),
\qquad
\widetilde b_1=169=13^2.
$$

这次 `--homology-mode both` 实际构造了边界矩阵：

```text
d0 shape/rank = (1 x 54)/1
d1 shape/rank = (54 x 222)/53
d0*d1 = 0
```

并得到 $PGL_3(3)$ 的不可约维数/重数

```text
1:2, 12:4, 26:1, 27:2, 39:1.
```

因此这不仅是 Euler 维数核验，也是 $q>2$ 的真实矩阵和 character
样例。

## 5. $PG(3,2)$：完整 quotient 与 PGL character

端到端命令：

```powershell
.\run_wsl.ps1 `
  --vector-rank 4 `
  --q 2 `
  --homology-mode shellable-euler `
  --representation character `
  --output outputs/pg_rank_4_q_2.json
```

实际 quotient/chain 枚举：

$$
|Q_i|=(1,66,1382,66,1),
$$

$$
f=(1514,28270,130112),
\qquad
\widetilde b_2
=
-1+1514-28270+130112
=103355.
$$

这次没有对 $28270\times130112$ 的大边界矩阵求秩；同调结构使用
shellability 的顶维集中与无挠结论。quotient 和全部 chains 则确实
完成了枚举。

另一次独立审计对全部 1516 个生成对象逐个检查了：

- flat family 对交封闭；
- 每个 flat 的 upper-cover differences 分割其补集；
- inclusion 下秩严格增加且每个 cover 增秩一；
- 每个对象的 flats 都包含于初始 $PG(3,2)$ 的 flats。

1516 个对象全部通过。

某次 Sage/GAP 运行的共轭类顺序下：

```text
element orders =
[1,3,2,6,7,7,2,4,3,6,4,5,15,15]

chi_H2 =
[103355,65,971,5,0,0,867,7,275,3,27,0,0,0]
```

GAP 的类枚举顺序在重新构造同一个置换群时可能变化；JSON 把每个类值
与元素阶、类大小、中心化子阶和固定点数放在同一行，测试也比较这些
行的多重集，而不依赖数组位置。

不可约分解（`维数:重数`）：

```text
1:28
7:66
14:129
20:164
21:111
21:98
21:98
28:164
35:162
45:191
45:191
56:317
64:327
70:360
```

三个 21 维行和两个 45 维行是不同的 GAP 不可约 character，不能按
维数合并。维数重构检查实际通过：

$$
\sum_\psi m_\psi\dim\psi=103355.
$$

本机一次完整运行的阶段时间约为：

```text
quotient BFS                 4.87 s
chains + Euler homology      0.21 s
PGL orbits + character       0.76 s
```

具体机器状态会使时间波动，JSON 中保留了每次运行的实测值。

## 6. 尚未声称完成的检查

- 没有对 $PG(3,2)$ 的大稀疏边界矩阵在 `QQ` 上求秩；
- 除 $q=1$ 的 Specht 分拆外，没有证明或计算一般 $R,q$ 的闭式
  不可约族标签；
- 没有尝试超出安全阈值的大 $q,R$；
- `reference.py` 的指数 oracle 已在 $U_{3,3}$、$U_{4,4}$ 和 Fano
  尺度实际运行，但没有用于更大的 flat lattices；
- character 确定复表示的同构类型，但项目默认不输出
  $103355\times103355$ 的显式同调作用矩阵。
