# 本原分解给出的附加 Selmer 行

设 $D=u^6+v^6>0$ 有两个非零有理数的表示。写 $u=c r,\ v=c s$，其中 $c\in\mathbb Q^\times$，$r,s$ 是互素整数。

$$
A=r^2+s^2,\qquad B=r^4-r^2s^2+s^4,\qquad
D=c^6 AB,\qquad \gcd(A,B)=1.
$$

沿用 $\beta=\operatorname{sf}(B)$ 与 $d=\operatorname{sf}(D)$。对正有理数，$\operatorname{sf}$ 是素因子估值为奇数的正素数之积。因此 $d/\beta=\operatorname{sf}(A)$。所有奇素因子 $q\mid A$ 均为 $1\bmod4$，所有素因子 $q\mid B$ 均为 $1\bmod12$。这节给出独立于四个下降类是否共享支撑的约束。

## 两条附加行（已证明）

记 $\ell_q$ 为 Legendre 符号的加法表示。对 $q\equiv1\bmod12$，沿用 [Selmer 矩阵](selmer_matrix.md) 中的 $\eta_q$。

**定理。** 假设 $D$ 为正整数，且 $d\equiv1\bmod8$、$d$ 的所有素因子为 $1\bmod4$。若 $D$ 有上述表示，则由 $\beta$ 得到的向量除满足旧矩阵 $M_d e=0$ 外，还满足下列条件。

1. 若 $q\equiv5\bmod12$ 且 $v_q(D)\not\equiv0\bmod6$，则 $\ell_q(\beta)=1$。
2. 若 $q\equiv1\bmod12$，$v_q(D)\equiv2$ 或 $4\bmod6$，且 $\ell_q(d)=\eta_q$，则 $\ell_q(\beta)=0$。

这两条分别是在 $q$ 处的仿射行与齐次行。设旧矩阵的列为 $p_1,\ldots,p_k$，它们共同的行形式为 $\sum_j \ell_q(p_j)e_j$。这两种新增行中 $q\notin\{p_j\}$，故符号有定义。对五项方程任何整除性分支的四个奇偶混合余数，都可以应用这些附加行。由于实际 $\beta>1$，整个系统没有非零解时便排除该余数。

**证明。** 若 $q\mid A$，则 $q\nmid B r s$，且 $B=A^2-3r^2s^2\equiv -3(rs)^2\bmod q$。因此 $(\beta/q)=(3/q)$，最后一步用 $q\equiv1\bmod4$。若 $q\equiv5\bmod12$，它不能整除 $B$，而 $v_q(D)\not\equiv0\bmod6$ 排除了整个赋值都来自 $c^6$。故 $q\mid A$，由二次互反律 $(3/q)=-1$。第一条同时涵盖 $v_q(D)$ 为偶数的情形，这时 $q$ 连旧矩阵的参数 $d$ 都不整除。

对于第二条，$q\nmid d$，且 $q\mid AB$。若 $q\mid A$，上式给 $\ell_q(\beta)=0$。若 $q\mid B$，则 $q\nmid A$，令 $t=r/s\bmod q$，其阶为 12。$A\equiv s^2(1+t^2)\bmod q$，故 $\ell_q(A)=\eta_q$。因为 $d/\beta$ 与 $A$ 是同一平方类，得 $\ell_q(\beta)=\ell_q(d)+\eta_q$。在该条的假设下此值仍为 0，遂无需知道 $q$ 属于哪一因子。若 $\ell_q(d)\ne\eta_q$，这两种归属对该二次符号给出相反条件，此论证不产生共同的行。

## 两种新行各有一个独立见证（精确证书）

| $D$ | $d$ | 旧矩阵允许的非平凡类 | 新行的冲突 |
|---|---:|---:|---|
| $633025=5^2\cdot25321$ | $25321$ | $\beta=25321$ | $(25321/5)=+1$，第一条要求 $-1$ |
| $6359977=13^2\cdot37633$ | $37633$ | $\beta=37633$ | $\ell_{13}(37633)=\eta_{13}=1$，第二条要求 $\ell_{13}(\beta)=0$ |

两个 $d$ 都是素数且为 $1\bmod24$，$3^{(d-1)/4}\equiv1\bmod d$，所以两张旧矩阵均为 $[0]$。第二个见证没有任何 $5\bmod12$ 的素因子，故其排除确实独立于第一条。

这两条纤维都有全非零的逐处点。两个 $D$ 都是 $1\bmod8$ 与 $1\bmod9$，故在 $p=2,3$ 选取适当单位六次根的近似，令第二项取足够小的非零值并用 Hensel 提升。对 $5\le p<400$，附带脚本搜索仿射模 $p$ 解且要求至少一个单位坐标。第一行的例外为 $13,37,73$，第二行为 $61$，这些素数处都有光滑无穷远点 $(i:1:0)$，其中 $i^2=-1$。令第三坐标为 $p$，再提升第一个坐标，可得全非零点。在两个 $D$ 的任一大素因子处，$(i:1:1)$ 为光滑模 $p$ 点；其余大素数处按 [Newton–Rouse 的局部判据](https://arxiv.org/html/2101.09390v2#S4) 用亏格 10 的 Hasse–Weil 界。实数点可取两个相等的正根。全局有理情形下，相等绝对值会要求 $D=2u^6$，与 $v_2(D)=0$ 矛盾。不等时唯一非平凡类被新行排除。

## 无穷个旧矩阵保留、新规则排空且处处局部可解的参数（已证明）

固定一个素数 $q\equiv5\bmod12$，或固定一个满足 $q\equiv1\bmod12,\ \eta_q=1$ 的素数。令 $M$ 为 $64\cdot27\prod_{5\le l<400}l$ 与 $q$ 的最小公倍数，其中乘积遍历素数。设 $b$ 是如下模 $M$ 单位类。

- $b\equiv(q^2)^{-1}\bmod(M/q)$。
- 第一种 $q$ 取 $b\equiv1\bmod q$；第二种 $q$ 取任一模 $q$ 的非平方单位。

因 $q^2\equiv1\bmod24$，有 $b\equiv1\bmod24$。令 $K=\mathbb Q(i,\sqrt[4]3)$，$L=K\mathbb Q(\zeta_M)$。由上一轮的 [二面体分裂域论证](selmer_matrix.md)，交域为 $\mathbb Q(\zeta_{12})$，扩张次数为 $2\varphi(M)$。分圆域上的自同构 $\zeta_M\mapsto\zeta_M^b$ 与 $K$ 上的恒等在交域上一致，故拼成 $L$ 上的一个中心元。由 Chebotarev，该 Frobenius 类给出密度 $1/(2\varphi(M))$ 的素数 $p$。排除有限多个 $p\le\max(400,q)$。对每个剩余 $p$，

$$
p\equiv b\bmod M,\qquad 3^{(p-1)/4}\equiv1\bmod p,\qquad D=q^2p .
$$

此时 $d=p$，旧矩阵为 $[0]$。第一种 $q$ 的新增行要求 $(p/q)=-1$，与选定的 $b$ 矛盾。第二种 $q$ 有 $\ell_q(d)=\eta_q=1$，新增行要求 $(p/q)=1$，也与 $b$ 矛盾。$D$ 对所有小素数 $l\ne q$ 满足用于 Hensel 提升的 $D\equiv1\bmod l$（在 $2,3$ 处分别模 $64,27$）。在 $q,p$ 处有四次单位根提供光滑仿射点，其余大素数处沿用 Hasse–Weil。故全族处处局部有点，均没有两个非零有理六次幂的表示。密度断言针对素数 $p$，固定一个 $b$ 后成立。参见 [Lenstra 对 Chebotarev 密度定理的叙述](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)。
