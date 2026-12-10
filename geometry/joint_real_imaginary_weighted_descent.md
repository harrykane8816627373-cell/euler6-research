# 同一带权六次点的实、虚二次下降

后续在支撑素数处排除了下文余下的两条紧凑权数。当前名单只剩七条大权数。[最新证书与定向范数起点](weighted_join_support_and_oriented_norms.md)

2026-12-11。复算主分支 `606a217` 的五条旧匹配证书，五条均复现全高度排除。旧报告还留下 11 条通过实二次下降的勾股拼接。本轮对其中四条紧凑权数加上虚二次理想类条件，全高度排除两条。[上一轮下降与格窗](sqrt3_weighted_join_descent_and_lattices.md)

## 从完整反解倒推到两个范数

设勾股三角形满足 $F^2=A^2+B^2$，$ABF=G^3K$，已经构造的两项权数为 $u^6+v^6=M$，其中 $u,v$ 可以是有理数。如果找到正整数 $c,s,z$ 满足

$$
c^6+Ms^6=3K^2z^6,
$$

则 $(Az,Bz,Gc,Gus,Gvs;Fz)$ 清分母后即为五项反例，因为 $F^6-A^6-B^6=3(ABF)^2$。这个反解直接使用两项权数及勾股差恒等式。共享单平方与单立方种子可供生成权数，完整反解没有这项假设。

对本轮四条曲线，$M$ 为平方自由偶数，$M\equiv 2\pmod 8$ 且 $M\equiv 2\pmod 9$，$K$ 无立方因子且 $\gcd(6M,K)=1$。约去 $\gcd(c,s,z)$ 后，$c,s$ 互素。若素数 $p$ 同时整除 $c,s$，则 $p\nmid z$，左侧估值至少为 6 而右侧小于 6。对 $\ell\mid M$，若 $\ell\mid c$ 或 $\ell\mid z$，则两者同时被 $\ell$ 整除且 $\ell\nmid s$，两侧估值分别为 1 和至少 6。模 8 和模 9 检查还表明 $c,s,z$ 都是 2、3 处的单位。

实二次侧沿用 $N(c^3+Kz^3\sqrt3)=-Ms^6$，把全局因子写成

$$
c^3+Kz^3\sqrt3=\pm\gamma_R\beta_R^6,\qquad s=|N(\beta_R)|.
$$

虚二次侧令 $j^2=-M$，整数环为 $\mathbb Z[j]$。$c^3+s^3j$ 与共轭的主理想互素，因为公共素理想只能出现在 $2M$ 上方，或要求其下方素数同时整除 $c,s$。范数 $3K^2z^6$ 的全部素因子因此分裂。对 3 及每个 $\ell\mid K$，选定唯一吸收估值的素理想，得到

$$
(c^3+s^3j)=\mathfrak A\mathfrak B^6,\qquad
\mathfrak A=\mathfrak p_3\prod_{\ell\mid K}\mathfrak p_\ell^{\,2v_\ell(K)},\qquad
6[\mathfrak B]=-[\mathfrak A].
$$

枚举每个朝向和每个类群根。取根类的整理想代表 $I$，核对 $(\gamma_I)=\mathfrak A I^6$ 的 HNF，然后

$$
c^3+s^3j=\pm\gamma_I\beta_I^6,\qquad
z=N(I)N(\beta_I),\qquad \mathfrak B=(\beta_I)I.
$$

## 认证类群并联筛

类数由约化正定二元二次型直接计数。写 $[a,2b,d]$，则 $ad=M+b^2$。对 $0\le b\le\lfloor\sqrt{M/3}\rfloor$，枚举 $M+b^2$ 的因子 $a$ 满足 $\max(1,2b)\le a\le\lfloor\sqrt{M+b^2}\rfloor$。在 $b>0$ 且两个不等式都严格时计两种符号，边界只计一种。判别式 $-4M$ 为基本判别式，所有计入的型都本原。分块筛按 $b^2\equiv-M\bmod p$ 逐个剥除小因子。因子超过最大 $\lfloor\sqrt{M+b^2}\rfloor$ 时无法进入 $a$。计数器另用直接枚举校验了 $M<1800$ 的小型测试。

PARI/GP 提供候选循环因子和生成理想。对每个循环生成元用精确理想乘法及约化核对其阶关系。对每个素数 $\ell$，枚举候选群 $\ell$-挠子空间的所有射影直线，并对每条直线核验一个约化本原整理想，范数在 $1$ 和 $M$ 之间。若它是主理想，生成元的范数 $x^2+My^2<M$ 强制 $y=0$，而整数主理想本原时只能是单位理想，矛盾。由此候选生成元之间没有额外关系，再与约化型类数匹配即得完整类群。支持素数的类坐标也用精确理想约化回单位理想验证。这个认证不依赖 GRH。[PARI/GP 的理想与类群运算](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html)

在模 $p^k$ 检查同一射影三元组 $(C:S:Z)=(c^3:s^3:z^3)$。在两个二次环分别遍历本原参数图 $(1,t)$ 和 $(t,1)$，第二张图取 $p\mid t$。缩放参数在输出中只产生共同六次幂因子，因而可以比较按首个单位归一化后的三元组。程序取两种范数符号，在 2、3 处要求三个坐标为单位，逐个保留能与同一个实类在各模数相交的虚类。

若 $p\mid N(I)$，需要先去掉代表理想的人为支撑。选 $\theta$ 使它在 $p$ 上方各素理想的估值等于 $I$ 的估值，把 $(\gamma_I,N(I),\beta_I)$ 换成 $(\gamma_I/\theta^6,N(I)/N(\theta),\theta\beta_I)$。在分裂素数处可由 $\gamma_I$ 的两个 Hensel 嵌入估值除以 6 向下取整得到 $I$ 的估值，再用只在一个嵌入中有一次零点的局部元素组装 $\theta$。在实际解处，新的根参数局部本原，因为其局部理想就是 $\mathfrak B$ 且两共轭支撑互素。实侧参数为本原整数对。这个换代表步骤让小素数的剩余类可以直接比较，原解的三元组保持不变。

## 精确结果

| 勾股参数 $(m,n)$ | $M$ | 虚二次类数 | 虚类数与实类配对数 | 幸存配对 |
| --- | ---: | ---: | ---: | ---: |
| $(4663,13924)$ | 525950046734114 | 27300864 | $480\cdot 4$ | **0** |
| $(10976,29875)$ | 1064708323960682 | 20816448 | $768\cdot 4$ | **0** |
| $(10636,21949)$ | 1464879041089634 | 50177984 | $1024\cdot 4$ | 64 |
| $(5940,12239)$ | 49169079190446266 | 323915920 | $1024\cdot 4$ | 128 |

前两条分别在模 $37,43,81,277$ 与 $5,73,81$ 上排空。搜索总共检查了 13,184 个配对，剩下 192 个。模数包括模 32、81，所有 $5\le p\le997$ 且 $p\nmid MK$ 的素数模，以及 $5^3,7^3,13^2,19^2,31^2,37^2$ 中底素数满足同一条件者。实际加权解 $(c,s,z,M,K)=(1,1,7,2550042074,85)$ 通过联筛，包括模 $7^3$ 的分母图。证书记录每个模数排除的配对数及逐类详细输出的 SHA-256，`--full` 可恢复全部记录。[机器证书](../computation/data/imaginary_weighted_join_descent.json)

当前从原来的 11 条拼接中余下九条，两条为表中的紧凑权数，七条为系数较大的高斯范数权数。本轮的虚二次类群认证只覆盖紧凑权数，直接计数器支持平方自由偶数 $6\le M<10^{17}$。对剩余两个紧凑权数，下一步下降可从 192 个配对出发固定理想支撑和局部嵌入朝向。

## 有理圆锥起点与三张可反解的图

用 `qfsolve` 对旧名单的 11 个 $(M,K)$ 都求得了本原正整数圆锥坐标 $(C,S,Z)$，逐个核对 $C^2+MS^2=3K^2Z^2$。例如 $(10636,21949)$ 对应

$$
(C,S,Z)=(6686257227455239504357099163,\ 276396366054889623847,\ 5228225).
$$

沿过圆锥点的有理直线取第二交点可参数化整条圆锥。要提升到带权六次点，等价于要求两个尺度比同时为立方。先满足一个比例条件就得到下列亏格二模型。表中各列采用正坐标。

| $t$ | 曲线 | 对原坐标的剩余立方条件 |
| --- | --- | --- |
| $c/s$ | $y^2=3t^6+3M$ | $3K/y=(s/z)^3$ |
| $c/z$ | $y^2=-Mt^6+3MK^2$ | $y/M=(s/z)^3$ |
| $s/z$ | $y^2=-Mt^6+3K^2$ | $y=(c/z)^3$ |

在任一图满足最后一列，即可精确恢复 $(c/z,s/z)$ 并代回五项恒等式。三种反解都核验了 $(c,s,z)=(1,1,7)$ 的带分母正对照，使用实际权数时会再调用五项大整数校验器。

33 个模型全部完成 $t$ 的仿射有理高度 $\max(|\operatorname{num}t|,\operatorname{den}t)<2{,}000{,}000$ 的枚举，均无仿射点。余下九条拼接的全局存在性仍待判定。**五项正整数反例仍未找到。**[圆锥起点库与枚举证书](../computation/data/weighted_join_conic_probes.json) · [PARI/GP 的仿射有理点枚举](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#hyperellratpoints)

## 复算

在仓库根目录使用 Python、SymPy、PARI/GP 和支持 OpenMP 的 C++17 编译器。Windows 下将命令中的可执行文件路径换成实际路径。

```sh
g++ -O3 -std=c++17 -fopenmp computation/count_imaginary_reduced_forms.cpp -o /tmp/count_reduced
/tmp/count_reduced --selftest
python computation/audit_imaginary_weighted_joins.py --gp gp --class-counter /tmp/count_reduced --prime-limit 997 --out /tmp/joint-descent.json
python computation/probe_weighted_join_conics.py --gp gp --height 2000000 --out /tmp/conic-probes.json
```
