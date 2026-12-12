# 由共同三次核构造勾股五因子

2026-12-12。本轮把大支撑素数的约束移到勾股参数生成之前。新拼接 $(17480516,79556999)$ 通过五因子、镜像跨素数、二覆盖支撑和实二次下降的预筛。继续要求两个范数表示和镜像类在每个素数处指向**同一个射影点**，到模 1171 时全数排除。另有两种与勾股参数无关的整族证书，将已排除的权数从 2,923 个增至 6,079 个。五项正整数问题仍开放。

## 可逆的拼接与范围

设 $u_0^6+v_0^6=M d^6$，$0<m<n$ 互素且奇偶相异。记

$$
A=2mn,\quad B=n^2-m^2,\quad F=n^2+m^2,\quad P=ABF=G^3 K
$$

其中 $K$ 立方自由。恒等式 $F^6-A^6-B^6=3P^2$ 表明，若

$$
c^6+M s^6=3K^2z^6,\qquad csz\ne0,
$$

就可取绝对值、清分母并约去公因子，得到五项证书 $(Az,Bz,Gc,Gu_0s/d,Gv_0s/d,Fz)$。这只覆盖有上述勾股三边和双六次形状的解。本轮取平方自由的 $M\equiv2$ 分别模 $8,9,7$，其奇素因子均为 $1\bmod12$。参数生成限制为 $\gcd(K,42M)=1$，$K\equiv\pm1\bmod7$。表中的高度 $n$ 是勾股参数上界，固定拼接的全高度证明则允许 $c,s,z$ 为任意有理数。

## 先把右侧放宽成任意三倍平方

把 $Kz^3$ 换成任意 $W$。若有有理解，可设 $\gcd(c,s)=1$，此时 $W$ 的既约分母平方整除 3，所以 $W$ 为整数。模 8、9、7 依次推出 $c,s,W$ 都与 42 互素。若奇素数 $p\mid M$ 整除 $c$，左边估值恰为 1，矛盾。若 $p\mid c,W$，则 $p\mid Ms$，也不可能。

### 实二次域中的必要条件

在范数欧几里得环 $\mathbb Z[\sqrt3]$ 中，$c^3+W\sqrt3$ 的范数为 $-Ms^6$。两共轭因子在 2 以外互素，在 2 上分歧素理想的指数恰为 1。对每个 $p\mid M/2$ 取 $a_p^2-3b_p^2=p$，六次幂以外只需选一支和一个单位类。由[实二次下降](sqrt3_weighted_join_descent_and_lattices.md)，

$$
c^3+W\sqrt3=\delta g\beta^6,\quad |N\beta|=|s|,\quad
g=(1+\sqrt3)(2+\sqrt3)^k\prod_{p\mid M/2}(a_p+\sigma_p b_p\sqrt3)
$$

其中 $\delta,\sigma_p\in\{\pm1\}$，$0\le k<6$。写 $g=g_0+g_1\sqrt3$。以下三个检查无需知道 $K$。

1. 若 $\beta=x+y\sqrt3$，则 $3\nmid x$。$\beta^6$ 的常数项模 9 为 1，根号项系数模 3 为 0，故 $g_0\equiv\pm1\bmod9$。
2. 取 $r_p=a_p/(\sigma_p b_p)\bmod p$。在 $-r_p$ 这支 $g$ 为零，另一支给出 $2c^3=\delta(g_0+r_pg_1)(x+r_py)^6$。因此 $(g_0+r_pg_1)/2$ 必为非零立方。
3. 模 7 枚举 $(x:y)$，至少一个方向使 $g\beta^6$ 非零且常数项为立方。缩放方向只乘六次幂。

[上轮的反射证书](frontloaded_weighted_joins.md)先排除 2,923 个权数。余下 7,031 个的实类数分布如下，第一行的零类给出新证书。每个权数最多检查 $6\cdot 2^{\omega(M/2)}$ 个类，两个相反符号都已包含。

| 通过条件的 $g$ 数 | 0 | 4 | 8 | 12 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 权数个数 | 3,061 | 2,688 | 946 | 142 | 190 | 4 |

[3,061 份证书](../computation/data/weighted_sqrt3_family_witnesses.json)及[验证器](../computation/sieve_universal_sqrt3_classes.py)同时核对了已知三倍平方正点中满足本轮条件的 66 个取对实例。

### 同一个实类和同一个镜像指数

记 $r^2=3M$，$\alpha=9W+3rs^3$。由[镜像域证明](frontloaded_weighted_joins.md)，$N\alpha=(3c^2)^3$，$\alpha$ 的所有理想估值被 3 整除。在已认证的虚单位基上，设其模立方类为 $\varepsilon^e$。模 27 对 $W=Kz^3$ 的 $K=1,2,4$ 取并集，覆盖所有 3 进单位。对每个 $g$、符号 $\delta,\nu$ 及 $e$，在每个有读数的好素数 $5\le p\le53$ 上枚举同一个局部方向 $\beta$，同时要求

$$
c^3=\delta\,\operatorname{Re}(g\beta^6),\quad
W=\delta\,[\sqrt3]\left(g\beta^6\right),\quad s^3=\nu(N\beta)^3,\quad
\chi_p(9W+3rs^3)=\chi_p(\varepsilon^e).
$$

这里 $[\sqrt3]$ 取根号项系数。第一式要求常数项能开立方，零也保留。方向缩放使三项同时乘以六次幂。若分裂处一支为零，读共轭支的逆。两个分量不可能同时为零，因为 $p\nmid 6M$ 且 $(x:y)$ 非零。局部方向可以随素数改变，四元组 $(g,\delta,\nu,e)$ 必须固定。

在 219 个具备所需镜像数据的权数中，模 5、13、37 分别再排除 71、13、11 个。用相反的射影坐标图和逐次乘法独立重算了 95 份证书，并复查全部相关域的维数上界、基的理想估值和独立性。三批在同一 9,954 个权数池中互不相交，累计 $2923+3061+95=6079$，另有 3,875 个尚未被这些整族证书排除。后者中只有一部分运行了第三个检验。[同点证书](../computation/data/weighted_joint_family_witnesses.json) · [验证器](../computation/couple_free_weight_families.py)

## 由素数反推五个因子

设 $o$ 是 $m,n$ 中的奇数，$v$ 为偶数。五因子分解为

$$
P=o\cdot(2v)\cdot(o+v)\cdot|o-v|\cdot(o^2+v^2).
$$

互素和奇偶条件保证五块两两互素。特别要将 2 并入偶数块，例如 $v_2(v)=2$ 时 $2v$ 的 2 幂会被 $G^3$ 完全吸收。

若 $q\mid K$，在本原解上 $c,s$ 都是 $q$ 进单位。否则二者同被 $q$ 整除，而 $z$ 是单位，两边估值分别至少为 6 和恰为 2 或 4。故 $-M=(c/s)^6\bmod q$，且 $\alpha\equiv(rs)^3/M$ 在剩余代数中是立方。给每个整数块 $x$ 预先分配指数集合

$$
L(x)=\bigcap_{v_q(x)\not\equiv0\bmod3}
\{e:q\nmid42M,\ -M\in\mathbb F_q^{\times6},\
\chi_q(\varepsilon^e)=1\}.
$$

交集为空就不生成该块。生成下一块时必须和已有块保留**同一个指数**。所有指数对 $q^{3j}$ 都放行。对满足六次条件的 $q$，$3M$ 与 $-3$ 同平方类。分裂时两支特征互逆，惰性时在二次域中用 $(q^2-1)/3$ 次幂。紧凑基先乘有理立方清分母，再去掉系数公因子的立方。若分裂时 $a+br$ 一支为零，将其替换为 $a+br+(a-br)/(2a)^2$ 读取特征，另一个分量不变。

- [C++ 生成器](../computation/generate_kernel_blocks.cpp)对 $x\le2N$ 建表。若 $3\nmid o$，则 $v\equiv0,\pm o\bmod27$，因为 $3$ 不能整除 $F$ 且在乘积中只能有整立方估值。对 7，若五块都不含 7，则代入 $v/o=\pm2,\pm3\bmod7$ 得 $P\equiv\pm3\bmod7$，与 $K\equiv\pm1$ 矛盾。因 $7\nmid F$，仍须有一块被 $7^3$ 整除。若 $7\nmid o$，则 $v\equiv0,\pm o\bmod343$。若 $o$ 已含相应素数，由 $L(o)$ 和互素性处理。按这两个模数分桶，依次合并 $o,2v,o+v,|o-v|$，再检查去掉 7 幂后的乘积模 7 为 $\pm1$。
- [Python 驱动](../computation/construct_kernel_blocks.py)对 $F=o^2+v^2$ 逐个质因子交同一个核。对模 27 和不超过 421 的素数，按 $P$ 的局部立方类联筛镜像指数和第一直接商的二覆盖标签。因 $P/K$ 是立方，`--joint-first` 可在分解 $F$ 之前查表。对 $M$ 的奇支撑补做局部检查。
- 对 $q\mid K$，椭圆商 $Y^2=X^3+27M$ 上 $X=3(c/s)^2,\ Y=9K(z/s)^3$。只需考虑 $X^3=-27M$ 且 $3X$ 为平方的二挠点。沿每个根 $a$ 取 $X-a$ 的二次特征，$X=a$ 时取导数 $3a^2$。每条覆盖尝试 $t=0,\ldots,\min(q,64)-1$，无可用单位样本或分母有问题时放行该素数。最后检查镜像读数到 1,600 并包含全部 $q\mid K$。
- 每个权数都将 $n\le6000$ 的原生结果与逐项分解的 Python 枚举比较，另比对至 431 及四个大素数的掩码。上一轮 11 条在前四块即被拒绝。正对照 $5^6+17^6+43^6=3\cdot45991^2$ 在 $11,37,113$ 保留相容类。

二覆盖基由 PARI 提供，逐一复核了恒等式，未取得全部基的无条件完整性证书。预筛和权数排序用于寻找候选。以下全高度排除都另有独立证明，不能用窗口未命中推断窗口中所有勾股拼接均无解。

## 七个搜索窗口

[种子库和各段计数](../computation/data/kernel_block_search.json)保存参数范围、实际使用的权数、通过五块检查的记录、二覆盖基和新权数池。四块一列包括互素和模 7 条件。小素数联合一列已经同时要求五块共核，$M$ 支撑一列为再补完所有奇素因子后的数量。末列为继续通过大支撑二覆盖和实二次下降的数量。

| 权数来源 | 个数 | $n$ 区间 | 四块 | 小素数联合 | $M$ 支撑 | 末轮候选 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 上轮权数池 | 93 | 2 至 4,000,000 | 249,674 | 10 | 0 | 0 |
| 先排除 37 个实类为空的权数 | 56 | 4,000,001 至 16,000,000 | 1,326,821 | 25 | 0 | 0 |
| $95^6+233^6$ | 1 | 2 至 10,000,000 | 12,510 | 5 | 1 | 0 |
| 同上 | 1 | 10,000,001 至 50,000,000 | 173,713 | 63 | 9 | 0 |
| 同上 | 1 | 50,000,001 至 100,000,000 | 429,554 | 134 | 11 | 1 |
| 新权数评分前 16 位 | 16 | 2 至 24,000,000 | 1,297,150 | 201 | 22 | 0 |
| 余下 24 个正评分权数中先排除 5 个整族 | 19 | 2 至 24,000,000 | 1,043,621 | 37 | 2 | 0 |

[新权数选择](../computation/select_kernel_weights.py)从旧池以外取 $M/2$ 有两个不同素因子、$-M$ 模 5 为平方且有实类允许 $5\mid K$ 的 163 个权数。155 个算出二覆盖基，8 个超时列在 `cover_timeouts`。对每个镜像和二覆盖类组合，把模 27 的单位数和 $5\le p\le79$ 允许的勾股方向数相乘，取最大值排序。评分把乘积为零的方向暂按支撑处理，所以零分不构成排除证明。40 个正评分权数中，5 个被最后一批整族证书关闭，其余 35 个均已搜索。

七个窗口共 475 次小素数联合命中。补齐 $M$ 支撑后得到 **45 条不同且未在前几批记录过的 $(M,K)$**，全部通过镜像筛。43 条丢失了最后的二覆盖标签，例如 $(5637789,7816868)$ 在 $q=312899$ 失败。另两条保留标签，$(51108111,53680268)$ 的实二次下降为空。独立还原每条拼接，前 43 条的实二次下降也全部为空。故这 44 条都有全高度证明。[逐条记录](../computation/data/kernel_support_audit.json) · [重建程序](../computation/audit_kernel_hits.py)

## 最后一条拼接的全高度证明

对 $(m,n)=(17480516,79556999)$，

$$
\begin{aligned}
 M&=95^6+233^6=160740818430194=2\cdot31657\cdot2538787921,\\
 G&=42,\\
 K&=5\cdot6703\cdot4370129\cdot19407503\cdot79556999\cdot6634884529512257.
\end{aligned}
$$

镜像指数为 $(1,2),(2,1)$。按共轭合并后，小素数处的二覆盖标签为 $1,4,18,23$，在 $4370129$ 剩 $4,18$，在 $79556999$ 只剩 $18$。另一轮从普通素数方向推进至 1063，只剩 $4,23$。这个冲突提供了排除线索，但以下证明完全不使用二覆盖。

1. 由实类整族筛，恰有 4 个 $g$，与固定 $K$ 的实二次筛结果相同。在 $I=\mathbb Q(\sqrt{-M})$ 中
   $$
   (c^3+s^3\sqrt{-M})=\mathfrak A J^6 .
   $$
   范数是 $3K^2 z^6$。两共轭理想互素，在 3 和每个 $q\mid K$ 选一支，指数依次是 1 和 $2v_q(K)$。共 $2^7=128$ 个朝向。
2. 对判别式 $-4M$ 枚举约化正定二元二次型得到类数 $10\,137\,264$。逐素数验证所给生成元的阶及独立性，所生成的子群阶等于类数，故类群不变量为 $(2534316,4)$。只有 40 个朝向满足 $[\mathfrak A]\in6\operatorname{Cl}(I)$。每个有 $\gcd(6,2534316)\gcd(6,4)=12$ 个理想类根，共 480 个。[虚侧方法](joint_real_imaginary_weighted_descent.md)
3. 按[双侧支撑判据](weighted_join_support_and_oriented_norms.md)，每个理想类根与每个实类有 8 个符号选择，共 $480\cdot4\cdot8=15360$ 个组合。支撑 $5,6703,31657,4370129,19407503$ 依次排除 $7680,6400,640,320,160$ 个，余 160 个。再分别带上两个镜像指数，得到 320 个待核查组合。
4. 在每个好素数处枚举 $c^6+Ms^6=3K^2z^6$ 的全部射影点，按 $\chi_p(\alpha)$ 分组。每点把 $(c^3,s^3,z^3)$ 除以第一个非零坐标，同时保留该坐标的两种可能平方类。原因是射影缩放会乘一个任意立方，立方模六次幂有两类。要求**带固定符号的实侧像、虚侧像和固定镜像特征下的坐标像三者有公共元素**。每一步使用相同的全局类和符号，允许各素数取不同局部点。

| 加入的素数 | 初始 | 37 | 349 | 661 | 877 | 1171 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 剩余组合 | 320 | 64 | 48 | 32 | 16 | 0 |

程序分别用 $c=1$ 加 $c=0$ 边界、$s=1$ 加 $s=0$ 边界重算，逐点比较归一化集合和特征分组。带分母正对照 $1+2550042074=3\cdot85^2\cdot7^6$ 在 $(1,1,7)$ 保留 8 个带符号组合。至此该固定拼接无非零有理点。[证书](../computation/data/kernel_join_closure.json) · [复核程序](../computation/certify_common_kernel_join.py)

另做的[圆锥反解](../computation/data/kernel_focus_pencils.json)中，标签 4 的参数图在模 8 排除。标签 23 在实际高度 7,216,958 内检查了 2,202,388 个本原向量，未命中。第一张亏格二曲线图请求高度 30,000,000 时超时。这些计算均未用于全高度证明。

## 复算

从仓库根目录运行。需要 Python、SymPy、PARI/GP、GMP 和支持 OpenMP 的编译器，保留 Python 的断言。先核验证书，无需重做搜索。

```sh
g++ -O3 -std=c++20 computation/bound_quadratic_euler_product.cpp -lgmpxx -lgmp -o quadratic-euler-upper
g++ -O3 -std=c++17 -fopenmp computation/count_imaginary_reduced_forms.cpp -o kernel-count
python computation/sieve_universal_sqrt3_classes.py --verify computation/data/weighted_sqrt3_family_witnesses.json
python computation/couple_free_weight_families.py --gp gp --euler-exe ./quadratic-euler-upper --verify computation/data/weighted_joint_family_witnesses.json
python computation/audit_kernel_hits.py --gp gp --euler-exe ./quadratic-euler-upper --verify computation/data/kernel_support_audit.json
python computation/certify_common_kernel_join.py --gp gp --euler-exe ./quadratic-euler-upper --counter ./kernel-count --verify computation/data/kernel_join_closure.json
```

下面重建早期窗口、重点权数与新权数。存档中的 `family_stage` 为当时已用的整族排除批数。默认值 3 已启用三批。使用 `--joint-first` 时先查表再分解二次块，故 `four_joint` 与不带此选项时的 `five_kernel` 代表不同的中间步骤。PARI 超时或返回不同的覆盖基可能改变搜索顺序，证书复算使用存档基。

```sh
g++ -O3 -std=c++17 computation/generate_kernel_blocks.cpp -lgmpxx -lgmp -o kernel-blocks
python computation/prepare_joint_weight_tables.py --gp gp --euler-exe ./quadratic-euler-upper --seeds computation/data/joint_weighted_windows.json --window-index 1 --out prior.json
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds prior.json --family-stage 1 --n-max 4000000 --out w1.json
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds prior.json --family-stage 2 --n-min 4000001 --n-max 16000000 --joint-first --out w2.json

python computation/prepare_joint_weight_tables.py --gp gp --euler-exe ./quadratic-euler-upper --seeds computation/data/kernel_block_search.json --out focus.json
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds focus.json --family-stage 2 --n-max 10000000 --out w3.json
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds focus.json --family-stage 2 --n-min 10000001 --n-max 50000000 --joint-first --out w4.json
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds focus.json --family-stage 2 --n-min 50000001 --n-max 100000000 --joint-first --out w5.json

python computation/select_kernel_weights.py --out fresh.json
python computation/prepare_joint_weight_tables.py --gp gp --euler-exe ./quadratic-euler-upper --seeds fresh.json --out ready.json
python computation/select_kernel_weights.py --prepared ready.json --keep 40 --out ranked.json
python -c "import json; a=json.load(open('computation/data/kernel_block_search.json'))['windows']; json.dump(a[5]['selection'], open('first16.json','w')); json.dump(a[6]['selection'], open('rest24.json','w'))"
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds first16.json --fields ready.json --covers ready.json --family-stage 2 --n-max 24000000 --joint-first --out w6.json
python computation/construct_kernel_blocks.py --exe ./kernel-blocks --seeds rest24.json --fields ready.json --covers ready.json --n-max 24000000 --joint-first --out w7.json
python computation/couple_free_weight_families.py --gp gp --euler-exe ./quadratic-euler-upper --bank prior.json --bank ready.json --out families.json
python computation/screen_weighted_join_batch.py --gp gp --euler-exe ./quadratic-euler-upper --seeds computation/data/kernel_block_search.json --height 1000000000000 --budget 2500000 --pencil-prime-limit 1300 --genus-height 30000000 --class-seconds 90 --out pencils.json
```

## 下一步

优先把同一个实类 $g$ 也带入五块生成。对 $q\mid K$，除镜像读数为 1 外，要求存在 $\beta$ 使 $g\beta^6$ 为非零有理剩余立方，可复用 `pass_k_prime`。再将模 27 和好素数同点检验的结果反馈到 $(g,\delta,\nu,e)$ 的允许集合。这样可以先淘汰 44 条中那些各个素数单独有解、共同实类却为空的拼接，再为少数余项计算虚类群和定向理想。另可对本轮超时的 8 个权数跳过二覆盖排序，直接使用无条件的实类与镜像条件。
