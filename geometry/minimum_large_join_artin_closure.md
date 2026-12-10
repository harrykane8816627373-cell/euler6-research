# 无分歧三次扩张排除最小大权数

后续又以秩零椭圆商无条件排除 $(343,5948)$ 和 $(7244,7587)$。当前大权数名单余四条。[后续证书](weighted_343_and_7244_elliptic_closure.md)

2026-12-11。**勾股参数 $(5076,5419)$ 的带权六次曲线已无条件全高度排除。** 对 40 个朝向直接证明其理想类无法三次提升。余下 24 个朝向用上轮的局部证书排除，并证明未知三挠类对所有见证模数的局部像无影响。原 11 条拼接只剩六条大权数待判定。五项正整数反例仍未找到。[全高度证书](../computation/data/minimum_large_join_artin.json)

## 从实镜像域构造无分歧三次扩张

沿用 $M=919666433241979614051942686779829045976549039077186$，$P=M/2$。记 $F=\mathbb Q(j)$、$j^2=-M$，$F^+=\mathbb Q(r)$、$r^2=D=3M$，以及 $L=F(\zeta_3)=F^+(\zeta_3)$。用三次虚单位群

$$
\mathcal V_3(E)=\{u\in E^\times:(u)=J^3\text{ 对某个分式理想 }J\}/E^{\times 3}.
$$

实、虚二次域的该空间维数分别是 $r_3(F^+)+1$ 与 $r_3(F)$。上轮构造的已知阶三理想 $T$ 在 $F$ 的两个 3 进嵌入上对应非立方虚单位，因此已严格得到 $r_3(F)=r_3(F^+)+1$。Scholz 反射中的 Kummer 对应把 $F$ 的无分歧三次特征嵌入 $\mathcal V_3(F^+)$。在 $L/F$ 的非平凡自同构下，三次单位根与镜像虚单位的立方类均反向。在 Kummer 配对中两个符号相抵，扩张下降到 $F$ 上的循环三次扩张。反过来，无分歧三次特征对应的根元可以取在 $F^+$，其理想估值均为 3 的倍数。由已证的维数相等，**本例中每个实镜像三次虚单位都给出无分歧特征**。[上轮秩差证明](minimum_large_join_cubic_lifts.md#精确的镜像域证据) · [Scholz 反射的 Kummer 证明](https://warwick.ac.uk/fac/sci/maths/people/staff/josephharrison/ellenberg__venkatesh_notes.pdf)

新筛选器生成 $x+r$ 的光滑范数关系。让 $x=b+At$，选 $b^2\equiv D\bmod A$，并让 $b$ 靠近 $\sqrt D$。对二次多项式 $(x^2-D)/A$ 做分块整除筛，最后逐项重乘核验完整因子分解。每个分裂素数固定一个 $r$ 的模根，两支的估值以相反符号进入关系矩阵。分歧素数直接记其唯一估值。

从 14,719 条不同的精确关系中找出模 3 依赖。证书用 2,334 个带指数的线性因子表示 $\alpha$。在每个分裂素数，两支估值的差是 3 的倍数。除去等于共轭支估值模 3 的有理素数幂后，两支估值同时为 3 的倍数。分歧素数的估值从矩阵直接读出，也为 3 的倍数。这样得到 $F^+$ 中的三次虚单位 $\alpha$，给出实际扩张 $L(\sqrt[3]{\alpha})$。验证器只需保存的因子和指数即可复算。

## 用 Artin 值排除 40 个朝向

已知 $T=(a,b+j)$，其中 $a=4700081260520022955883467$。范数的素因子为 $6521,70979,1026593,9891519041$，四个素数均在 $F$ 分裂，在 $F^+$ 惰性且同余于 $2\bmod3$。在每个素理想上固定 $j\equiv-b\bmod p$，并在 $\mathbb F_{p^2}$ 中以 $r/j$ 选定 $\sqrt{-3}$。有理校正因子在这些剩余域内都是立方，故可直接对保存的乘积读出 Artin 值。$\mathbb F_{p^2}$ 的 Frobenius 对应 $F$ 上 Frobenius 的平方。

| $p$ | $j\bmod p$ | Artin 指数（模 3） |
| ---: | ---: | ---: |
| 6521 | 2905 | 0 |
| 70979 | 53913 | 0 |
| 1026593 | 438258 | 2 |
| 9891519041 | 774424687 | 2 |

程序另在三次多项式 $Y^3-3nY-2a_\alpha$ 的剩余环直接计算 $Y^p$，用带朝向的 Vandermonde 核对四个指数。这里 $a_\alpha$ 为根元的有理部，$n^3=N\alpha$。四项相加给出 $\chi([T])=1\bmod3$，因此 $[T]\notin3\,\mathrm{Cl}(F)$。

上轮精确核验了 40 个朝向满足 $[I]^H=[T]^j$，$j=1$ 或 2，且 $H=27791761449065249043349512/3$ 互素于 3。因此这 40 个朝向的 $\chi([I])$ 均非零，各有 20 个取 1 和 2。任何理想类的三次幂在该特征下均为零，这 40 个朝向全高度排除。

## 让先前的局部证书覆盖余下 24 个朝向

对另 24 个朝向，上轮用 $T$ 的三个幂生成 144 个六次根代表并已排空。任意其他根类可与其中一个代表相差某个 3 挠类 $J$。因为已知 $T$ 的三次生成元在 3 处给出非零局部类，可以选择已枚举的 $T$ 幂，使余下的 $J$ 在 3 处是局部立方。写 $J^3=(\eta)$。这个 $\eta$ 对应实镜像域上的无分歧三次特征。

对 $p=31,5419,55131337$，新证书逐个证明镜像域的选定素理想类属于 $3\,\mathrm{Cl}(F^+)$。三项恒等式来自关系矩阵中分别等于相应单坐标向量的模 3 组合。共轭类也在 $3\,\mathrm{Cl}(F^+)$，所以这些素数在 $\eta$ 给出的无分歧扩张中完全分解。在 $P$ 上方，镜像域分歧理想的类阶至多为 2，也必完全分解。上轮使用的其他见证为模 81 和素数 $5,47,2099$。模 81 由已选的局部立方条件覆盖。后三个素数在 $F$ 分裂且等于 $2\bmod3$，其单位皆为局部立方。$\eta$ 的理想估值为 3 的倍数，故在这三个素数同样为局部立方。

因此对上一轮的每个见证素数，都可在漏掉的根类与一个已检查的代表间做精确的局部换元。若 $\eta=\theta^3$，换理想代表使六次生成元乘 $\eta^2=\theta^6$，可用根参数吸收。范数因子也保持，因 $N(\theta)^3=N(\eta)=N(J)^3$。这样三个立方坐标可以直接送回已经排空的同一带符号局部像。上轮的 4,608 个排除现覆盖全部根类，故这 24 个朝向亦全高度排除。[旧局部证书](../computation/data/minimum_large_join_cubic_lifts.json)

本轮无条件证明的是该带权曲线无解，以及所认证的三阶类 $[T]$ 无法成为某个阶九类的三次幂。实镜像域完整 3 秩及虚类群的全部九阶类仍待认证。它们已不构成这条曲线的未决条件。

## 复算

精确验证器需要 Python 和 SymPy。旧局部证书的逐类复跑另需 PARI/GP。

```sh
python computation/certify_minimum_join_artin.py --verify computation/data/minimum_large_join_artin.json
python computation/audit_large_join_cubic_lifts.py --gp gp --full --out /tmp/minimum-cubic-full.json
```

从生成阶段复跑可用下列命令。两个关系筛参数集分别使用普通因子基和强制 $55131337$ 的因子基。线程数只影响输出行的顺序，Python 在择取证书前按 $x$ 排序。

```sh
g++ -O3 -std=c++17 -fopenmp computation/sieve_mirror_norm_relations.cpp -lgmpxx -lgmp -o /tmp/mirror-sieve
python computation/certify_minimum_join_artin.py --base /tmp/mirror-base
python computation/certify_minimum_join_artin.py --base /tmp/mirror-base-forced --extra-prime 55131337
/tmp/mirror-sieve 0 36000 96 7000 11000 6 16 < /tmp/mirror-base > /tmp/mirror-rel-0
/tmp/mirror-sieve 36000 950000 96 7000 11000 6 20 < /tmp/mirror-base > /tmp/mirror-rel-main
/tmp/mirror-sieve 0 30000 96 6500 11000 4 16 55131337 < /tmp/mirror-base-forced > /tmp/mirror-rel-forced
python computation/certify_minimum_join_artin.py --relations /tmp/mirror-rel-0 /tmp/mirror-rel-main /tmp/mirror-rel-forced --out /tmp/artin-closure.json
```
