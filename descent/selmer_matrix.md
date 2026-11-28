# 奇余数的指定 2-同源 Selmer 矩阵

设 $D=u^6+v^6$ 是由五项方程中唯一奇数与一个偶数产生的余数，写 $D=d h^2$，其中 $d>0$ 无平方因子。此时 $D\equiv u^6\bmod64$，从而 $D\equiv d\equiv1\bmod8$。由[第一轮证明](pair_isogeny.md)，$d$ 的素因子均为 $1\bmod4$，而且有非平凡的同源 Kummer 类 $[\beta]$，其中 $\beta\mid d$ 且 $\beta$ 的每个素因子都为 $1\bmod12$。下面的定理适用于任意满足这些关于 $d$ 的假设的候选。

## 精确矩阵（已证明）

设 $p_1,\ldots,p_r$ 为 $d$ 中同余于 $1\bmod12$ 的素数。令 $\ell_p(a)\in\mathbb F_2$ 表示 Legendre 符号的指数，即 $(a/p)=(-1)^{\ell_p(a)}$。对 $p\equiv1\bmod12$，令 $(-1)^{\eta_p}$ 为 $T^2-3T+3$ 的任一模 $p$ 根的 Legendre 符号。这一定义无二义性，两根不同、均非零，且乘积 3 是模 $p$ 的平方。

以 $E_d:y^2=x^3+d^3$ 表示二次扭转模型，平移横坐标得 $y^2=z(z^2-3dz+3d^2)$。令 $\phi:E_d\to E'_d$ 为以 $(0,0)$ 为核的标准 2-同源，$\widehat\phi$ 为其对偶。将 $\operatorname{Sel}^{\widehat\phi}(E'_d/\mathbb Q)$ 看成 $\mathbb Q^\times/\mathbb Q^{\times2}$ 的子群。则其与 $\langle[p_1],\ldots,[p_r]\rangle$ 的交恰好对应于 $\ker M_d$，其中

$$
(M_d)_{ij} =
\begin{cases}
\ell_{p_i}(p_j) & (i\ne j),\\
\ell_{p_i}(d/p_i)+\eta_{p_i} & (i=j).
\end{cases}
$$

矩阵和向量均在 $\mathbb F_2$ 上。向量 $e=(e_j)$ 对应 $\beta=\prod_j p_j^{e_j}$。若 $M_d$ 满列秩，则 $D$ 不能是奇偶混合的两项余数。$r=0$ 时核也是平凡的。该检验在五项的全部分支上适用于含唯一奇数的四个余数。

### 证明

将 $E_D$ 的坐标分别除以 $h^2,h^3$ 得 $E_d$，保持 Kummer 平方类。标准 2-同源下降把类 $[\beta]$ 的局部可解性化为

$$
N^2=\beta U^4-3dU^2V^2+(3d^2/\beta)V^4,\qquad (U,V)\ne(0,0).
$$

在有限素数处可按权重缩放，使 $U,V$ 均整且至少一个为单位。以下局部条件都是充要条件。

1. **$p\mid d,\ p\nmid\beta$。** 若 $U$ 为单位，右端是模 $p$ 的 $\beta$ 乘以四次幂。若 $p\mid U$，则 $V$ 是单位，右端估值恰为 2，其单位部分的平方类是 $3/\beta$。反过来可用 $V=0$ 或 $U=0$ 得到局部点。因此要求 $(\beta/p)=1$ 或 $(3\beta/p)=1$。当 $p\equiv5\bmod12$ 时，由二次互反律 $(3/p)=-1$，条件自动满足。当 $p\equiv1\bmod12$ 时，条件为 $\ell_p(\beta)=0$。
2. **$p\mid\beta$。** 写 $\beta=pb,d=ph$。除去公共因子 $p$ 后，若恰有一个 $U,V$ 是单位，括号为单位，右端估值为 1，不可能为平方。因此两者都是单位，且 $T=(b/h)(U/V)^2\bmod p$ 必须是 $T^2-3T+3$ 的根。等价于 $\ell_p(d/\beta)=\eta_p$。若满足，可取 $V=1$，对括号中关于 $U$ 的单根用 Hensel 提升，取 $N=0$。导数非零，因为两个 $T$ 根互异且 $U\not\equiv0\bmod p$。
3. **其余处。** 在实数及 $p=3$，$\beta$ 为平方，可取 $V=0$。在 $p=2$，若 $\beta\equiv1\bmod8$ 也取 $V=0$；若 $\beta\equiv5\bmod8$，取 $U=V=1$，右端为 $5-3+3\cdot5\equiv1\bmod8$。对 $p\nmid6d$，右端二元四次式在代数闭包上有四个不同零点，因为导向 $U^2/V^2$ 的二次式判别式为 $-3d^2$ 且首尾系数为单位。其光滑射影双覆盖为亏格 1，有限域的 Hasse 界保证有光滑点，故可提升。

对 $p=p_i$，若 $e_i=0$，第一种情形就是该行非对角项与 $e$ 的内积为零。若 $e_i=1$，第二种情形相当于该内积等于 $\eta_{p_i}+\ell_{p_i}(d/p_i)$。合并即得矩阵。本文使用同源 Selmer 的局部 Kummer 定义。通过全部局部条件的类仍需做全局提升。参见 [Schaefer–Stoll 对同源下降及局部像的处理](https://ftp.mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf)。

对角项可直接由模幂计算。取一个 12 阶元 $t\in\mathbb F_p^\times$，则 $1+t^2$ 是 $T^2-3T+3$ 的根，且 $(t+t^{-1})^2=3$。因此在 $\mathbb F_p$ 中有

$$
(-1)^{\eta_p}=(1+t^2)^{(p-1)/2}
=(-1)^{(p-1)/12}\,3^{(p-1)/4}.
$$

## 处处局部可解且含合格素因子的见证（已证明）

取 $D=d=408241$。它是素数，模 $64,9,7$ 分别为 $49,1,1$，满足奇偶混合余数的局部条件和第一轮指定素因子支撑的条件。唯一可能的非平凡类为 $\beta=d$。精确计算 $3^{(d-1)/4}\equiv-1\bmod d$，且 $d\equiv1\bmod24$，所以矩阵为 $[1]$，排除该类。由于 $v_2(D)=0$，相等的非零绝对值表示也不可能。

该纤维 $u^6+v^6=Dw^6$ 有全非零的实点和所有 $\mathbb Q_p$ 点。对 $p=2,3$，模 64 的六次幂单位恰为 $1,9,\ldots,57$，模 27 的六次幂单位为 $1,10,19$，可先选适当单位近根，再将第二个变量取为足够小的非零值并用 Hensel 提升。对 $5\le p<400$，代码检验有仿射模 $p$ 解且有一个单位坐标，故可提升。其余好素数处，亏格 10 曲线的 Hasse–Weil 下界 $p+1-20\sqrt p>0$，光滑点提升后可避开有限个坐标截点。在 $p=D$ 处，取模 $p$ 的四次单位根 $i$，有 $i^6+1=0$，可提升 $(i:1:1)$。见 [Newton–Rouse 的一般局部判据](https://arxiv.org/html/2101.09390v2#S4)。

因此矩阵排除了一个满足第一轮素因子支撑要求且有逐处六次幂表示的纤维。此处没有断言该参数能作为某个五项本原候选的补余。

同一个矩阵也给出已知局部可解参数 $D=2017$ 的简短无有理表示证书。它是素数，模 $64,9,7$ 分别为 $33,1,1$，且 $3^{504}\equiv-1\bmod2017$，因此同样得到矩阵 $[1]$。在 $5\le p<400$ 的有限检查中，只有 $p=37$ 没有仿射模 $p$ 解；在该处 $(i:1:0)$ 为光滑模 $p$ 点（$i^2=-1$）。取第三坐标为 37 再提升第一个，得到全非零的有理局部点。有关 $2017$ 的局部可解性亦见 [Newton–Rouse 定理 5 后的讨论](https://arxiv.org/html/2101.09390v2#S4)。

## 无穷多个处处局部可解的排除例（已证明）

取 $M=64\cdot27\prod_{5\le q<400,\ q\text{ 为素数}}q$。下列素数 $d>400$ 构成正密度集合，且每个 $D=d$ 都给出处处局部可解、但无全非零有理点的纤维。

$$
d\equiv1\bmod M,\qquad 3^{(d-1)/4}\equiv-1\bmod d.
$$

令 $\alpha=\sqrt[4]3$、$K=\mathbb Q(i,\alpha)$，这是 $T^4-3$ 的分裂域。Eisenstein 判别和 $\mathbb Q(\alpha)\subset\mathbb R$ 得 $[K:\mathbb Q]=8$。转动 $r:\alpha\mapsto i\alpha,\ i\mapsto i$ 与复共轭生成二面体群，交换子群为 $\langle r^2\rangle$。故最大阿贝尔子域为 $\mathbb Q(i,\sqrt3)=\mathbb Q(\zeta_{12})$。设 $L=K\mathbb Q(\zeta_M)$。因为 $12\mid M$，两域的交恰是该子域，$[L:\mathbb Q]=2\varphi(M)$。在交域上 $r^2$ 与恒等一致，故存在 $\sigma\in\operatorname{Gal}(L/\mathbb Q)$ 在两个子域上分别等于 $r^2$ 与恒等。它是中心元。Chebotarev 密度定理给出密度 $1/(2\varphi(M))$ 的非分歧素数，Frobenius 为 $\sigma$。对这些素数，分圆域完全分裂，$d\equiv1\bmod M$。同时 $r^2$ 令 $\alpha\mapsto-\alpha$，故约化后 $\alpha^d=-\alpha$，等价于 $3^{(d-1)/4}=-1$。反过来，这两个模条件也刻画该 Frobenius：第一项固定分圆域，故在 $K$ 上只可能是恒等或 $r^2$；第二项排除恒等。

在所有小素数处，$d\equiv1\bmod M$ 允许在 $(u,v)=(1,0)$ 附近提升非零坐标。大素数沿用上面的 Hasse–Weil 或在 $p=d$ 的四次单位根论证。$24\mid M$，故 $\eta_d=1$，矩阵 $[1]$ 全局排空非零有理表示。密度定理的输入是有限 Galois 扩张与已验证的单元素共轭类。参见 [Stevenhagen–Lenstra 对 Chebotarev 定理的叙述](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)。
