# 从五项必要条件反推权数，先筛整族再拼接

2026-12-12。五项正整数问题仍开放。本轮证明，**一份虚二次域范数等式就能排除一个固定的双六次形状与任意第三项组成三倍平方**。9,954 个平方自由偶权数中已为 2,923 个找到这种证书。它们覆盖任意有理尺度，包含分母为 5 的 19 个和分母为 17 的 1 个。其余权数没有获得此证书，不能据此推断它们有点。[整数证书](../computation/data/weighted_family_witnesses.json) · [验证器](../computation/exclude_weighted_families.py)

## 一份整数证书排除所有右权数

给定 $u^6+v^6=M d^6$。若选定的两项和右端构成勾股三边 $A,B,F$，则 $F^6-A^6-B^6=3(ABF)^2$。分解 $ABF=G^3 K$，$K$ 立方自由，固定拼接需要

$$
c^6+M s^6=3K^2z^6 .
$$

正点清分母后得到 $(Az,Bz,Gc,Gu s/d,Gv s/d;Fz)$。先把 $K z^3$ 放宽为任意 $W$。以下判据也能用于任何以三倍平方为余数的右侧。

**判据。** 设 $M>0$ 平方自由，$M\equiv2\bmod 8$ 且 $M\equiv2\bmod9$。如果存在整数 $a,b,n,j$，满足

$$
a^2+Mb^2=n^3,\quad n>0,\quad \gcd(a,b)\mid M,\quad
j^2\equiv-M\bmod9,\quad a+jb\equiv2,4,5,7\bmod9,
$$

则 $c^6+Ms^6=3W^2$ 没有 $cs\ne0$ 的有理点。例取 $(u,v,d)=(1,11,1)$，$M=1771562$，有 $363^2+1771562\cdot7^2=443^3$，在 $j=4$ 处 $363-28\equiv2\bmod9$。

### 证明

写 $I=\mathbb Q(\sqrt{-M})$、$R=\mathbb Q(r)$，$r^2=3M$，$L=IR=I(\zeta_3)$。令 $V(E)$ 为 $E^\times/E^{\times3}$ 中所有有限理想估值均被 3 整除的类。记两域的类群 3 秩为 $i,t$。将元素的主理想取立方根后映入类群三挠，核为单位模立方，因此 $\dim V(I)=i$、$\dim V(R)=t+1$。

用到反射论证中的两个单射。$I$ 的无分歧三次特征给出 $V(R)$ 内一个 $i$ 维子空间，$R$ 的无分歧三次特征同样给出 $V(I)$ 内一个 $t$ 维子空间。两者对应的 Kummer 扩张在 $L$ 上都无分歧。具体地，将一个二次域上的无分歧循环三次扩张基变换到 $L$，次数仍为 3。原二次域的共轭在理想类上取逆，故在三次 Galois 群上也取逆。固定另一二次域的对合同时反转三次单位根与该群，故固定 Kummer 根元的模立方类。取范数后平方即可下降这个类，因为 $2\cdot2\equiv1\bmod3$。无分歧性迫使根元各处估值被 3 整除，且基变换的次数 2 不改变此条件。不同独立特征基变换后仍独立。这里仅需单射与维数。[Scholz 反射与 Kummer 论证](https://warwick.ac.uk/fac/sci/maths/people/staff/josephharrison/ellenberg__venkatesh_notes.pdf#page=5) · [先前的镜像论证](minimum_large_join_artin_closure.md)

1. $\tau=a+b\sqrt{-M}$ 属于 $V(I)$。分裂素数两支同时整除会使该素数整除 $a,b$，与公因子条件矛盾。其余素数的范数次数为 1 或 2，范数为立方已足够。特别地，分歧素数允许整除两个系数。这把实验中要求 $\gcd(a,b)=1$ 得到的 1,897 份证书增至 2,923 份。
2. 在指定的 3 进嵌入 $I\hookrightarrow\mathbb Q_3$ 下，$\tau$ 是模 9 不等于 $\pm1$ 的单位。若它在 $L$ 的相应完备化的无分歧扩张中有立方根，则也在某个 $\mathbb Q_3$ 的无分歧扩张中有立方根。事实上 $L$ 此处为 $\mathbb Q_3(\zeta_3)$，无分歧层来自 $\mathbb Q_3$，下取二次范数再用 $2$ 与 $3$ 互素即可。该根在剩余域中只能为 $\pm1$，故立方模 9 为 $\pm1$，矛盾。因此 $\tau$ 在上述 $t$ 维子空间之外，$i\ge t+1$。反向单射给出 $i\le t+1$。于是 **$V(R)$ 的每个类在 $L$ 上都给出无分歧或平凡的 Kummer 扩张**。
3. 若有有理点，可取 $\gcd(c,s)=1$，此时 $W$ 也是整数，因为其既约分母的平方整除 3。模 3、9 依次给出 $c,s,W$ 都是 3 进单位。令 $\alpha=9W+3rs^3$，其范数为 $(3c^2)^3$。对 $p\nmid6M$，若分裂两支同时整除，则 $p\mid W,s$，从而 $p\mid c$，矛盾。其余惰性或分歧素数由范数直接处理，所以 $\alpha\in V(R)$。
4. 在 $L$ 的 3 进完备化，$r$ 是一致化元，且
   $$
   \alpha/r^3=s^3/M+(W/M^2)r .
   $$
   这是单位，模 $r^2$ 的一次项非零。若在任一无分歧层有立方根，该根在剩余域只能为 $\pm1$，其立方模 $r^2$ 也为 $\pm1$。这与一次项矛盾。证毕。

此证明不依赖候选类群是否完整。GP 只负责寻找 $\tau$，独立复核只用整数、素性和模 9 运算。对有重复素因子的 $M$，这套整族证明没有直接套用。

## 将同一个三次类和二覆盖类带过每个素数

对尚未整族排除的 $M$，用[整数 Euler 上界](open_weighted_mirror_closure.md#类数上界的计算)把虚类群已证子群的指数压到 3 以下。逐个素因子在子群的 $p$ 挠空间上检查所有射影方向，排除生成元之间的遗漏关系。指数只能为 1 或 2，所以虚类群的完整 3 秩已知。由上面的单射有 $t\le i$，若有非平凡模 9 证据还可减一。在实镜像域把单位及三阶理想的主立方生成元写成紧凑乘积，核验所有理想估值，再以有限域特征证明线性独立。达到 $t+1$ 的已证上界才使用完整性。[镜像算法](../computation/screen_weighted_mirror.py) · [存档验证器](../computation/verify_frontloaded_joins.py)

取 $W=Kz^3$，用模 27 的单位群模立方先约束 $\alpha/r^3$。在好素数处枚举完整射影点，包括坐标为零的图。对 $p\equiv1\bmod3$ 的分裂处读取一支的三次特征，该支为零时读另一支的逆。对 $p\equiv2\bmod3$ 的惰性处在 $\mathbb F_{p^2}$ 取 $(p^2-1)/3$ 次幂。所有地方必须使用同一个全局指数向量。

**大支撑素数可以直接排除全局指数。** 若 $q\mid K$ 且 $\gcd(6M,K)=1$，本原解必有 $c,s$ 均为 $q$ 进单位。否则两者同时被 $q$ 整除，左边估值至少为 6，右边估值只有 2 或 4。故 $-M=(c/s)^6\bmod q$，且

$$
\alpha\equiv 3rs^3=(rs)^3/M\pmod q .
$$

因此对应读数必须为 1。这里无需枚举到 $q$ 的全部剩余类。实际筛查包含 $K$ 的全部支撑素数，即使它们超过了普通素数上限 1,600。

第一直接商 $Y^2=X^3+27M$ 上 $X=3(c/s)^2,\ Y=9K(z/s)^3$。在同一射影点读取三次特征和二覆盖标签，对两个标签组成的有序对取交集。$s=0$ 时椭圆像为无穷远点。将 $s$ 换号使三次类取逆，二类不变，因此可把共轭指数合并。对单位 $K$，乘以一个立方可由 $z$ 的变换吸收。分解 $P=ABF$ 前即可对 $P$ 的单位部分查表，$v_p(P)\not\equiv0\bmod3$ 则使用支撑表。二覆盖基的恒等式逐项检查，完整类群认证有超时，**这些前置表只用于选择搜索方向**。下文每条全高度排除均由独立的完整镜像证书给出。[二覆盖表](../computation/prepare_joint_weight_tables.py) · [原生枚举](../computation/construct_mirror_steered_joins.cpp) · [PARI 的 ell2cover](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

## 搜索结果与范围

### 先做实二次下降的对照组

两盒取紧凑双六次形状，分母池和高斯参数界采用 `collect_compact_seeds(v0,26)`。固定 $M$、$K$ 按数值去重，去掉前几轮记录。下表中的实二次下降指 $\mathbb Z[\sqrt3]$ 的六次类筛，具体算法沿用[实二次下降与格搜索](sqrt3_weighted_join_descent_and_lattices.md)。

| 搜索 | 权数个数 | 勾股参数范围 | 进入实二次下降 | 通过 | 去重新增 |
| --- | ---: | --- | ---: | ---: | ---: |
| $v_0\le480,\ M\le3\cdot10^{17}$ | 3,179 | $n\le156000$ | 3,227 | 11 | 11 |
| $v_0\le900,\ M\le10^{19}$ | 9,954 | $n\le90000$ | 4,217 | 7 | 5 |
| 从上述候选选出模 27 有可用类的权数 | 11 | $230001\le n\le1500000$ | 85 | 4 | 4 |
| 按实镜像 3 秩优先的试验 | 18 | $2\le n\le1050000$ | 12 | 0 | 0 |
| 高斯范数平方或立方 | 214 | $n\le130000$ | 14 | 0 | 0 |
| 先排除 2,923 个整族，再扩大第二盒 | 7,031 | $n\le130000$ | 5,089 | 8 | 8 |

前两盒分别有 309,174 和 104,033 个不同 $K$。最后一盒与 215,535 个不同 $K$ 交叉，新增的 8 条包含两条同为 $(45125,120736)$、但 $M$ 不同的拼接。共 **28 条**通过实二次下降的新拼接，均全高度排除。17 条仅用模 27 即可，其中第一盒为 8 条。另有 5 条在支撑素数 5 处、2 条在 11 处、1 条在 37 处关闭。其余 3 条在好素数 103 处关闭。探深时先用 12 个小素数的镜像读数，未涵盖 11 和 103。四条新命中都来自 $M=160740818430194=95^6+233^6$，因此后续将联合表扩展到 421。[逐条种子](../computation/data/frontloaded_weighted_joins.json) · [完整证书](../computation/data/frontloaded_weighted_certificates.json)

高斯构造取 $u+iv=(1+i)(r+is)^e$，允许符号和坐标交换。写 $H=r^2+s^2$，则 $M=2H^e(u^4-u^2v^2+v^4)$。取 $e=2$ 时 $H^2$ 可从镜像根式中提出。取 $e=3$ 时 $H^3$ 可从立方类中提出。平方参数 $r\le90$、立方参数 $r\le34$，平方自由根数至 $5\cdot10^{17}$，分别得到 204、10 条。此批只考察 $(M,K)=1$，含公共素数的情况另留。[种子库](../computation/data/weighted_gaussian_power_seeds.json)

### 先做镜像与二覆盖联合筛

`quadclassunit` 用于给紧凑池前 450 个权数排序。106 个候选的实镜像 3 秩为正，逐一重建虚单位空间并检验上界，93 个通过模 27。镜像秩高仍可能整族失败，另外 13 个在整族证书库中都有非平凡模 9 见证。下面两个窗口相交。

| 固定 $M$ | $n$ 上限 | CRT 参数对 | 联筛后至少有一个权数的参数对 | 匹配行 | 经普通支撑后 | 补齐镜像支撑后 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 2,000,000 | 51,997,988 | 47,508 | 51,529 | 8 | 0 |
| 93 | 850,000 | 9,353,841 | 16,707 | 19,367 | 4 | 0 |

去重后另得 **11 条**，其中 $(113292,621275)$ 两个窗口均命中。它们通过的是 421 以内的前置联筛与全部普通支撑检验。补查大素数后，9 条由惰性读数排除，2 条由分裂读数排除。逐条所需素数为 $641,1049,1217,1259,3449,5651,25771,142217,176041,259169,477809$。每条的完整模 27 指数集与该支撑处的核无交集，故每条都全高度排除。与上表合计 **39 条互异的 $(M,K)$**。其中 5 条的 $M$ 同时有整族证书，两个层级的数字不可相加。[联合表、正对照与逐条记录](../computation/data/joint_weighted_windows.json)

- 真实三项对照 $5^6+17^6+43^6=3\cdot45991^2$。$M=24153194$、$K=45991$ 时，取共轭代表后保留三次指数 $(0,1)$ 和二类 8、17。此 $K$ 的勾股来源已由五因子筛排除。
- 带分母对照 $1+2550042074=3\cdot85^2\cdot7^6$，$c/z=s/z=1/7$。在 300 以内双方读数均保留，且二类为 1。这两个对照只检验曲线点的保留。
- 原生生成器每次先在 $n\le8000$ 上逐行比较 Python 版的全部参数、掩码与计数。若同时通过两关和实二次筛，批处理器会转入 [Kummer 圆锥参数族](inverse_weighted_kummer_construction.md)，并从 $y^2=3x^6+3M$ 的正有理点提取 $y/3$ 的立方自由类，直接反解五项。

### 放开勾股关系与三倍平方条件

令两侧分别独立约为本原三元组。只假设正侧的三个底数 $c,d,e$ 都与 42 互素，令 $T=(c^6+d^6+e^6)/3$。若它们能与 $(F,A,B)$ 拼接，则
$$
R=F^6-A^6-B^6=3T(h/k)^6,\qquad h,k>0 .
$$
这里没有 $F^2=A^2+B^2$ 或 $T$ 为平方的假设。$T$ 在模 8、3、7 下均为 1。由 $R$ 为整数，$h/k$ 在三处赋值非负。若赋值为零，则 $R$ 在模 8、9、7 的相应读数各应为 3，与一项六次减去两项六次的可能值矛盾。因此有 $2^6 3^7 7^6\mid R$。由本原性，$F$ 是三处的单位，$A,B$ 在每处恰有一个单位。

交换 $A,B$ 使 $7\mid B$。先按 $A^6=F^6\bmod7^6$ 建表，再按 $B^6=F^6-A^6\bmod(2^6 3^7)$ 取交。用 $R/(3\cdot42^6)$ 和 $T$ 的 16 个素数处的赋值模 6 及单位六次类匹配，最后对既约比的分子分母分别精确开六次方。散列碰撞只会增加检查。$F\le2,000,000$、$c\le d\le e\le800$ 时共有 2,005,892 个正侧形状，545,783,544 个本原同余候选，524,539,701 个正余数，3,136,911 个通过单位检查。6 个匹配的分子和分母都不是六次方。16 个通过单位检查的 $R=3W^2$ 都来自勾股三边。[6 个既约比和 16 个平方](../computation/data/reverse_three_square_weights.json)

这两种高度分别限制**独立约分后**的两个形状，不是原方程的全局高度界。另一路固定 $T=W^2$，将后三项最大本原底数推至 60,000。839,818,084,140 个有序约束下的三元组得到 28 个本原精确种子，19 个的立方类支撑少于三个素数，其余 9 个的五因子分配全部排空。新增三元组为 $(18547,25825,53713)$、$(19193,36245,41863)$、$(38147,45043,46817)$。该排除允许任意高度的勾股三边。[28 条种子与分配](../computation/data/pythagorean_cube_classes_60000.json) · [五因子判据](pythagorean_cube_class_complements.md)

## 复算

从仓库根目录运行。Python 需要 SymPy，保留断言。第一个验证命令只使用整数证书，最后一个验证命令会从保存的 HNF 生成元和紧凑乘积重做 30 个镜像空间、39 条排除和两组正对照，不重跑参数盒。

~~~sh
python computation/exclude_weighted_families.py --verify computation/data/weighted_family_witnesses.json
g++ -O3 -std=c++20 computation/bound_quadratic_euler_product.cpp -lgmpxx -lgmp -o quadratic-euler-upper
python computation/verify_frontloaded_joins.py --gp gp --euler-exe ./quadratic-euler-upper
~~~

扩展时先用整族证书，再用带权生成器。此命令跳过已归档的 28 条及前两批的权数。若要重现本轮最后一盒，可先将种子库中 `campaign` 为 `post_family` 的 8 条从临时排除表去掉。最初两盒按表中参数分别运行，省去整族排除和本轮排除表。高斯试验改用 `--seed-bank gaussian.json`，省去整族排除。

~~~sh
python computation/exclude_weighted_families.py --gp gp --out families.json
python computation/construct_weighted_gaussian_powers.py --out gaussian.json
python computation/generate_inverse_weighted_joins.py --v0-bound 900 --max-m 10000000000000000000 --n-bound 130000 --family-witnesses families.json --exclude-bank computation/data/inverse_weighted_seeds.json --exclude-bank computation/data/inverse_weighted_seeds_low_m.json --exclude-bank computation/data/frontloaded_weighted_joins.json --out next.json
python computation/screen_weighted_join_batch.py --gp gp --euler-exe ./quadratic-euler-upper --seeds next.json --out next-audit.json
~~~

再生联合窗口的输入。`--window-index 0` 对应 17 个权数，改成 1 并使用 `--n-max 850000` 即为 93 个权数。存档保留两个窗口的全部输入形状，只保留复核命中与对照所需的基。要改选高秩池，使用 `select_mirror_rank_seeds.py --sample 450 --keep 106`。不加 `--cover-bank` 即使用十二个素数的早期镜像表。

~~~sh
g++ -O3 -std=c++17 computation/construct_mirror_steered_joins.cpp -o directions
python computation/prepare_joint_weight_tables.py --gp gp --euler-exe ./quadratic-euler-upper --seeds computation/data/joint_weighted_windows.json --window-index 0 --out tables.json
python computation/construct_mirror_steered_joins.py --seeds tables.json --mirror-audit tables.json --cover-bank tables.json --native-exe ./directions --n-min 2 --n-max 2000000 --exclude-bank computation/data/inverse_weighted_seeds.json --exclude-bank computation/data/inverse_weighted_seeds_low_m.json --out window.json
~~~

两个独立的反向窗口使用支持 `__uint128_t` 的编译器。输出重定向采用 UTF-8。

~~~sh
g++ -O3 -std=c++17 computation/search_reverse_three_square_weights.cpp -o direct
./direct 2000000 800 > direct.csv 2> counts.json
python computation/verify_reverse_three_square_weights.py direct.csv counts.json --out signed.json
g++ -O3 -std=c++17 computation/search_pythagorean_complements.cpp -o complements
./complements 60000 > triples.csv 2> triple-counts.json
python computation/verify_pythagorean_cube_classes.py triples.csv triple-counts.json --gp gp --json left.json
~~~

## 下轮优先级

对固定 $M$ 和模 27 允许的指数 $e$，预计算使 $e$ 的三次读数为 1 且 $-M$ 为六次剩余的素数。直接给 $m,n,n-m,n+m,n^2+m^2$ 分配支撑，要求同一个 $e$ 在五块上都成立。五块中有些素数可整次进入 $G^3$，不能直接禁止这些素因子。这样能先处理本轮 11 条都遇到的障碍。另一条独立路线是让正侧的三个本原底数在 2、3、7 处分属不同的单位图，扩大最后一节的双向匹配范围。
