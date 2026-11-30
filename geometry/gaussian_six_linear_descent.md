# Eisenstein 下降排除最后两个低高度联动比例

本轮证明了 $7:2$ 和 $10:9$ 的两个亏格 4 模型 $X^3=W^6-N$ 都只有唯一的有理无穷远点。其中 $N=CG$ 沿用[联动族记号](gaussian_genus_four_split.md)。因此 $1\le j<i\le 10$ 的全部 31 个既约联动比例均已排除，坐标高度任意。五项欧拉方程的整体存在性仍未判定。

## 1. 从分母得到完整的 Eisenstein 有限覆盖

写 $W=a/b$，其中 $(a,b)=1$、$b>0$。等式 $X^3=W^6-N$ 迫使 $c=b^2X$ 为整数。两例 $N$ 都与 6 互素，各素因子指数至多 2，故 $a,c$ 互素。若素数同时整除 $a,c$，它就不整除 $b$，但要以至少三次幂整除 $N$。令

$$L=a^2-c,\qquad \alpha=a^2-\omega c,\qquad
L\operatorname{Norm}(\alpha)=Nb^6,
\quad \omega^2+\omega+1=0.$$

$L$ 与 $\operatorname{Norm}(\alpha)$ 的公因子只能在 3 上。$\alpha$ 与共轭的公共素理想也只可能在 3 上，因为二者之差为 $-(\omega-\bar\omega)c$ 且 $a,c$ 互素。若 $3\mid b$，则 $a^2\equiv c\not\equiv 0\bmod3$，从 $\operatorname{Norm}(\alpha)=3a^4-3a^2L+L^2$ 得 $v_3(\operatorname{Norm}\alpha)=1$。若 $3\nmid b$，范数在 3 处为单位。

利用 Eisenstein 环的唯一分解，可写 $\alpha=K\gamma^6$。常数 $K$ 是六个单位之一乘上可选的 $1-\omega$，并对每个 $p\equiv1\bmod3$ 且 $p\mid N$ 选择 $1,\pi_p^{v_p(N)},\bar\pi_p^{v_p(N)}$ 中的一项。惰性素数不整除 $\operatorname{Norm}(\alpha)$。支撑外的素理想指数均为 6 的倍数。由 $a,c$ 互素，若 $\gamma=P+Q\omega$ 则 $(P,Q)=1$。再令 $M=\operatorname{Norm}K$，有

$$ M L=N s^6,\qquad s=b/\operatorname{Norm}\gamma\in\mathbb Z.$$

最后的整性来自 $v_p(N/M)\le 2$。若 $s$ 在某处有负赋值，就会使 $L=(N/M)s^6$ 非整。这里允许 $3\mid b$ 和 $3\nmid b$ 两图，也允许两种取向的每一个分裂素数。[Eisenstein 唯一分解与先前六次下降](../descent/eisenstein_sixth_lifts.md)

对 $m=32,81,5$，穷举原始 $(P,Q)$ 模 $m$ 的六次幂值。若 $K\gamma^6=A+B\omega$，则要求 $A$ 是平方剩余类、模底素数的 $A,B$ 不同时为零，且 $M(A+B)$ 落入 $N$ 倍的六次幂像。因式分解的每个素因子均用 PARI `isprime` 认证，并回乘验证。两次枚举都只剩 $K=1-\omega$。

| 比例 | $N$ | 初始 $K$ | 模 32 后 | 模 81 后 | 模 5 后 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $7:2$ | $90901420383515381331355$ | 36 | 6 | 2 | 1 |
| $10:9$ | $-296254688238814717490903525$ | 972 | 108 | 3 | 1 |

## 2. 唯一的 Eisenstein 类给出六个有理线性因子

令 $\gamma^3=A+B\omega$。则 $B=3PQ(P-Q)$、$2A-B=(P+Q)(2P-Q)(P-2Q)$，而 $\alpha=(1-\omega)\gamma^6$ 的两系数之和为 $3B(2A-B)$。因此

$$ L=9F(P,Q),\qquad F=P Q(P-Q)(P+Q)(2P-Q)(P-2Q).$$

此处 $M=3$，故 $3L=Ns^6$ 且 $3\mid s$。记 $t=s/3$，得到 $F(P,Q)=27Nt^6$。所有这六个线性值都非零。

因为 $v_{1-\omega}(\alpha)=1$，$\gamma$ 在 $1-\omega$ 处是单位，即 $3\nmid P+Q$。所以 $P,Q,P-Q$ 正好一个被 3 整除，另外三条线性式全是 3 单位。乘适当的 $\omega$ 的幂只轮换这三个条件而保留 $\gamma^6$，故可选 $3\mid Q$。此时 $v_3(Q)\equiv3\bmod6$，尤其 $Q\equiv0\bmod27$。再乘 $-1$ 可令 $Q>0$。

在 2 处，恰有两个偶因子。它们是 $(Q,2P-Q)$、$(P,P-2Q)$ 或 $(P-Q,P+Q)$ 之一。各对中恰一个的赋值为 1，另一个的赋值与其相加必须被 6 整除，故固定模 6 赋值为 5。对 $p\ge5$，原始 $(P,Q)$ 所对应的六个根在射影直线上互异，故至多一个因子被 $p$ 整除。于是对每一个 $p\mid N$，其 $p^{v_p(N)}$ 必须全分配给一个因子。$p\nmid 6N$ 的指数都是 6 的倍数。

因此六个因子每个都等于 $\delta_i$ 乘一个正整数六次幂。常数 $\delta_i$ 由上述分配、固定的 3 因子及实符号决定。$Q>0$ 后按 $P/Q$ 在 $-1,0,1/2,1,2$ 之间的位置选符号。六个区间中每个 $N$ 恰有三个符合积的符号。这个枚举覆盖原始 $(P,Q)$ 的每个分母图。

## 3. 比较同一个射影尺度，只剩一个分配

先用 3 处的事实 $Q\equiv0\bmod27$。其余五个六次幂底数都是 3 单位，六次幂模 9 为 1，所以

$$\delta_P\equiv\delta_{P-Q}\equiv\delta_{P+Q}\equiv\delta_{P-2Q}\pmod9,
\qquad \delta_{2P-Q}\equiv2\delta_P\pmod9.$$

代码用三进编码快速找可能的 2 进图，再逐项核对带符号模 9 等式。关闭这一加速步骤后也可直接遍历全部分配。

然后对每个 $p\mid N$ 应用共同尺度检验。设 $u_iP+v_iQ$ 是分到该素数的因子。原始 $(P,Q)$ 模 $p$ 必须是 $\lambda(-v_i,u_i)$，其中 $\lambda\ne0$。对其余每个因子 $j$，$u_j(-v_i)+v_j u_i$ 和 $\delta_j$ 都是单位。其比值在 $\mathbb F_p^\times/(\mathbb F_p^\times)^6$ 中必须都相等，因为同一个 $\lambda$ 要同时使五个因子可表示。这只用模幂，连 $52509564311$ 也无需遍历有限域。

| 比例 | 全部带符号分配 | 模 9 后 | 共同尺度后 |
| --- | ---: | ---: | ---: |
| $7:2$ | 139968 | 522 | 1 |
| $10:9$ | 30233088 | 27972 | 1 |

按 $(P,Q,P-Q,P+Q,2P-Q,P-2Q)$ 排列，两例的唯一形式都是

$$ (\sigma,864|N|,\sigma,\sigma,2\sigma,\sigma),\qquad \sigma=\operatorname{sgn}N.$$

筛只使用必要条件，所以留下一个分配的含义是任何解都必须进入该分配。正对照一用 $2^6-3^3=37$ 检查真实 Eisenstein 类可通过；正对照二用 $(P,Q)=(59,27)$ 得到真实六线性因子恒等式，验证带符号分配及共同尺度检验保留它。

## 4. 全局矛盾与光滑模型的完整有理点集

上述唯一分配令 $P,P-Q,P-2Q$ 同号，且绝对值皆为非零六次幂。由于 $Q>0$，除去共同符号后得到三个互异的正立方，且成等差数列。若 $u^3+w^3=2v^3$ 且 $u,v,w>0$，则

$$\left(\frac{24v}{u+w},\frac{72(u-w)}{u+w}\right)\in\{y^2=x^3-1728\}(\mathbb Q).$$

PARI/GP 和独立的 Magma 都核实这条曲线严格秩为 0、挠群阶为 2。唯一仿射有理点是 $(12,0)$，强制 $u=w$，与互异矛盾。故两条亏格 4 曲线均无 $W\ne0$ 的仿射有理点。$W=0$ 需要 $X^3=-N$，两例的 $N$ 均非立方。无穷远换成 $s=1/W,\ U=X/W^2$，$U^3=1-Ns^6$ 在 $s=0$ 有三个几何点，只有 $U=1$ 有理。这就确定了两个光滑模型的全部有理点。

另用 Magma 试验了单独的第一系数平方曲线 $y^2=P^6+6P^5-30P^4+20P^3+15P^2-12P+1$，其亏格 2 Jacobian 的严格秩为 2。仅凭这个商不能用普通 Chabauty 得到本轮的排除。共同尺度和有理立方等差数列提供了直接证书。[PARI 秩与挠点](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) · [Magma 计算器](https://magma.maths.usyd.edu.au/calc/)

```sh
python computation/verify_gaussian_six_linear.py --gp gp
python computation/verify_gaussian_six_linear.py --gp gp --direct
```

## 5. 放开平方和系数后的构造入口

封闭的是联动条件 $\Delta=3(r^2+s^2)/2$ 下的 $i\le10$ 范围。仍可保留两组比例联动，同时取 $r=i^3+j^3$、$s=i^3-j^3$、$(u,v)=(iz,jz)$、$k=f^2-a^2=3\lambda^2d$，令 $\lambda$ 为非零有理参数。此时

$$z^6=C_\lambda+9\lambda^2 (fa)^2,\qquad
C_\lambda=(27\lambda^6-2)d^2-24(ij)^6.$$

$T=f+a$ 仍给出右式为 $C_\lambda+(3\lambda/4)^2(T^2-k^2/T^2)^2$。对应的两个可能退化常数 $C_\lambda$、$C_\lambda-9\lambda^2k^2/4$ 都非零。若任一个为零，移项后等式两边的 3 进赋值会分别为 $3+6v_3(\lambda)$ 和 0。取 $T=(3\lambda/4)t^3$ 并使 $|t|$ 当地足够大，主项就是 $((3\lambda/4)t^2)^6$，余下修正接近 1。因此每个这类新纤维仍有全非零的局部点，可以实质地改变平方和系数，再寻找全局构造种子。$\lambda=1$ 是本轮已审计的固定系数。[上一轮的可逆联动](right_first_linked_norm.md#3-联动比例得到处处局部可解的亏格-19-曲线)

续篇给出可变系数的七商全高度证书，以及水平有理曲线和椭圆曲线的投影次数下界。[可变系数研究](lambda_multisections.md)
