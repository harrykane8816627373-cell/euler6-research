# 由三次剩余矩阵给出的三同源秩上界

令 $D>1$ 为无立方因子整数，且 $3\nmid D$。考虑
$$
E_D:\ Y^2=X^3-432D^2,\qquad E'_D:\ V^2=U^3+16D^2 .
$$
标准的对偶三次同源连接这两条曲线。定义
$$
\alpha(Y)=[Y-12D\sqrt{-3}]\quad\text{及}\quad \beta(V)=[V-4D],
$$
分别取值于 $K^\times/K^{\times3}$ 与 $\mathbb Q^\times/\mathbb Q^{\times3}$，其中 $K=\mathbb Q(\omega)$、$\omega^2+\omega+1=0$。无穷远取单位类。$E'_D$ 上 $V=\pm4D,U=0$ 的两点给出 $[D]^{\mp1}$。两下降同态的核分别为对方在同源下的像。$E_D(\mathbb Q)$ 没有非零 3-挠点，因为 3-分点多项式或要求 $Y^2=-432D^2$，或要求 $D$ 为立方。$E'_D\to E_D$ 的核有三个有理点，且与对偶同源像交于零。由复合同源为乘 3 得
$$
\operatorname{rank}E_D(\mathbb Q)=
\dim_{\mathbb F_3}\operatorname{im}\alpha+\dim_{\mathbb F_3}\operatorname{im}\beta-1 .
$$
同源和两个核的公式使用 Cohen–Pazuki 的命题 1.4 与下降同态定理。本文只求两个像的上界，以下局部行无须构成完整 Selmer 检验。[Cohen–Pazuki 的原文](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)。

## Eisenstein 数域的行

改用 $u^3+v^3=Dw^3$ 的本原整数坐标。由 $D$ 无立方因子，$(u,v)=1$。除去 3，线性因子 $u+v$ 与范数因子 $(u+\omega v)(u+\omega^2v)$ 互素，两共轭因子也互素。由[立方曲线的幂类公式](k3_cubic_rank.md)，$\alpha=[\omega^{-1}(u+\omega v)/(u+\omega^2v)]$。它只有以下生成元需要考虑：
$$
\omega,\qquad \rho_p=\pi_p/\bar\pi_p\quad (p\mid D,\ p\equiv1\bmod3),
$$
其中 $p=\pi_p\bar\pi_p$。事实上，在 $p$ 不整除 $3D$ 时，赋值只可能来自 $w^3$，因此模 3 为零。惰性素数不能同时整除 $u+\omega v$ 的两个整数系数。3 上方的唯一赋值在共轭之比中消掉。Eisenstein 环的唯一分解遂给出所列生成元。

对于 $p\mid D$ 的分裂素数，在 $\pi_p$ 处根 $\omega$ 的剩余记为 $r_p$，并令 $e=v_p(D)\in\{1,2\}$。如果 $p$ 进入 $u+v$，则上面的幂类为立方。如果分到范数因子，则在该完备化中，幂类是 $[D]$ 或 $[D]^{-1}$。这一点来自相消分量的恒等式
$$
\omega^{-1}\frac{u+\omega v}{u+\omega^2v}
=\frac{Dw^3}{\omega(u+v)(u+\omega^2v)^2},
$$
以及 $u+\omega^2v\equiv-\omega(u+v)\bmod\pi_p$。所以候选 $g=\omega^j\prod_q \rho_q^{t_q}$ 必须使 $g/D^{t_p/e}$ 成为局部立方，指数 $t_p/e$ 按模 3 取代表。去掉一个 3 的倍数的 $p$ 赋值后，在 $\mathbb F_p$ 检验单位。因为 $\rho_p=p/\bar\pi_p^2$，本列可取 $\bar\pi_p^{-2}(D/p^e)^{-e^{-1}}$ 的三次特征，其余列直接约化。这条计算不用三次互反律。

若 $p\mid D$ 且 $p\equiv2\bmod3$，则 $p$ 只进入 $u+v$，所以 $\alpha$ 在 $\mathbb F_{p^2}$ 中的剩余为立方。取 $\omega,\rho_q$ 的三次特征即得一行，包含 $p=2$ 的情况。

当 $D\equiv\pm2\bmod9$ 时，$u,v$ 都是 3-单位。若只有一个单位，模 9 将要求 $w$ 为单位且 $D\equiv\pm1$。若 $u\equiv v\bmod3$，则分母 $u+\omega^2v$ 在 $\lambda=1-\omega$ 处为单位，且
$$
\omega^{-1}\frac{u+\omega v}{u+\omega^2v}-1
=\frac{(\omega^2-1)(u-v)}{u+\omega^2v}
$$
的赋值至少为 3。若 $u\equiv-v\bmod3$，则 $1+v_3(u+v)=3v_3(w)$，故 $v_3(u+v)\ge2$。分母的 $\lambda$ 赋值为 1，而上述代表加 1 后的 $\lambda$ 赋值至少为 3。所以两种情形下的代表模 $(3)$ 都是 $\pm1$。模 3 的 Eisenstein 单位立方是有理常数。对任一生成元 $a+b\omega\bmod3$，加法型特征可取 $b/(a+b)\bmod3$，要求其和为零即得 3 处的一条必要行。

## 有理数的行

由 $(V-4D)(V+4D)=U^3$，$\beta$ 只需考虑 $D$ 的有理素因子。若 $p\nmid8D$，两个有理因子的差为单位，故正赋值必为 3 的倍数。若坐标在 $p$ 处有分母，则 $v_p(U)<0$、$v_p(V)$ 本身是 3 的倍数，且等于 $v_p(V-4D)$。另若 $D$ 为奇数，$p=2$ 也不额外贡献。$v_2(U)=1$ 会给出 $V^2$ 奇赋值。$v_2(U)=0$ 时两因子均为单位。$v_2(U)\ge2$ 时 $v_2(V)=2$，写 $V=4H$，$H\pm D$ 的最低赋值为 1，且两者赋值之和为 $3v_2(U)-4$，故 $v_2(V-4D)$ 是 3 的倍数。

对 $p\mid D$ 的分裂素数，两个因子若有不同赋值，其较小值为 $e=v_p(D)$，对应的单位剩余等于 $\pm8D/p^e$，所以局部值为 $[D]$ 或其逆。若赋值相同，二者的赋值必须是 3 的倍数。此时共有的首项在模 $p$ 满足 $V_0^2=U_0^3$，故 $V_0$ 是立方。于是候选 $h=\prod_q q^{t_q}$ 也必须使 $h/D^{t_p/e}$ 在 $p$ 局部是立方。其本列单位为 $(D/p^e)^{-e^{-1}}$，其它列直接取模。

若 $D\equiv\pm1\bmod9$，$\beta$ 的 3 处类必须是立方。对于 3-进整数坐标，$3\mid V$ 时会有 $U\equiv-1\bmod3$，从而 $V^2\equiv-1+16D^2\not\equiv0\bmod9$，矛盾。因此 $V-4D,V+4D$ 恰有一个被 3 整除，且其赋值至少 3。另一因子模 9 为 $\pm8D$，是立方。对于有 3 分母的坐标，可先提出 $V$ 的 3 的倍数赋值，再由 $V_0^2\equiv U_0^3\bmod9$ 得同样结论。于是可添加模 9 的单位立方行。

## 可复算的秩一参数

取 $(F,A)=(11577313,11569537)$、$R=F^6-A^6$。有 $v_2(R)=v_3(R)=6$，$A$ 为 7 的倍数，且
$$
D=R/6^6=5^2\cdot13\cdot462937\cdot10303400890789\cdot133944171269473 .
$$
两矩阵各有 5 列，在 $\mathbb F_3$ 上各为秩 4。因此 $\operatorname{rank}E_R(\mathbb Q)\le1$。差式点给出非平凡类，故秩恰为 1。[证书](../computation/verify_k3_cubic_rank.py) 核验所列因子、两矩阵及以下整局部数值。

在 2、3 处，证书分别给出模 8、27 的解，且一个坐标为单位，所以相应偏导赋值为 1，足以用 Hensel 提升。对于 $5\le p<421$，证书检查 $Z=0$ 或 $Z=1$ 的非零模 $p$ 点。对于 $p\mid D$ 且 $p\ge5$，它核对 $p\equiv1\bmod4$，所以 $-1$ 是模 $p$ 六次幂，有 $Z=0$ 的可提升光滑点。对于 $p\ge421$ 且 $p\nmid6D$，光滑平面六次曲线的 Hasse–Weil 下界大于 6，保证一个 $Z\ne0$ 的点。提升时可使三个坐标非零。实数解由 $D>0$ 直接得到。因此 $u^6+v^6=D$ 在所有完备化有非零解。[大素数局部论证参见 Newton–Rouse](https://arxiv.org/html/2101.09390v2#S4)。

因 $v_2(R)=6$，[三项秩障碍](k3_cubic_rank.md) 要求任意有理两项表示使 $E_R$ 秩至少为 2，遂排除这条固定比例。
