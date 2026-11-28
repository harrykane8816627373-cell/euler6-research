# 二次分圆因子的三次幂障碍

设 $f>a>0$ 为整数，$g=(f,a)$，$F=f/g$，$A=a/g$。令
$$
Q_\pm=F^2\pm FA+A^2,\qquad R=f^6-a^6,\qquad
\eta=v_3(Q_+)-v_3(Q_-).
$$
除 3 外，两个 $Q_\pm$ 的素因子均为 $1\bmod3$。它们互素，且与线性因子 $F\pm A$ 互素，均指除 2、3 以外的素数。$3$ 在两个 $Q_\pm$ 中总共至多出现一次。因而存在一个 $q\equiv1\bmod3$ 整除 $Q_+Q_-$ 且 $3\nmid v_q(R)$，当且仅当
$$
\tau=\frac{Q_+}{3^\eta Q_-}
$$
不是有理立方。$g^6$ 不改变这个判断。

**定理。** 对每对整数 $f>a>0$，$\tau$ 都不是有理立方。因此 $Q_+Q_-$ 至少有一个素因子 $q\equiv1\bmod3$，其在 $R$ 中的赋值不被 3 整除。这涵盖五项方程的所有分支。分支编号见[第一轮证明](../theory/independent_round1.md)。

## 当 $3\mid FA$ 时的全局定理

此处 $\eta=0$。若 $Q_+/Q_-=s^3$，令 $t=F/A>1$，则 $s>1$ 且
$$
t+t^{-1}=\frac{s^3+1}{s^3-1}.
$$
令 $Y=(s^3-1)(t-t^{-1})$，得亏格 2 曲线
$$
C:\quad Y^2=-3s^6+10s^3-3.
$$
取 $U=s+s^{-1}$、$V=Y(s-1)/s^2$，则
$$
V^2=(U-2)(-3U^3+9U+10).
$$
因 $s>1$，有 $U>2$。令 $W=1/(U-2)$、$Z=V/(U-2)^2$，再令 $X=4W-9,\ Y_E=4Z$，得到椭圆曲线
$$
E:\quad Y_E^2=X^3-315X-2154
$$
上的一个仿射有理点。

[PARI/GP 证书](../computation/verify_cyclotomic_cubes.gp) 给出 E 的代数 2-下降返回值 $[0,0,0,[]]$，前两项是 Mordell–Weil 秩的下界与上界。这一步依赖 PARI/GP 的秩界实现，不使用 BSD 猜想或数值 $L$ 值。挠群也可直接核对。模 5、7 的好约化点数分别为 6、9，挠群阶数至多 3。除去首项系数 3 的 3-分点多项式为
$$
(X+9)(X^3-9X^2-549X-3675).
$$
三次因子模 13 无根，故无有理根。$X=-9$ 给出 $Y_E^2=-48$。所以 $E(\mathbb Q)=\{\mathcal O\}$，与仿射点矛盾。[PARI/GP 的 ellrank 文档](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellrank)。

## 当 $FA$ 是 3-单位时的扭转

令 $\epsilon_3\in\{1,-1\}$ 满足 $F\equiv\epsilon_3 A\bmod3$，则 $\eta=\epsilon_3$。假设 $\tau$ 为立方。取 $t=\epsilon_3 F/A$，此时 $|t|>1$，且存在 $s\in\mathbb Q$ 使 $(t^2+t+1)/(t^2-t+1)=3s^3$。令 $Y=(3s^3-1)(t-t^{-1})$，同样比较 $t+t^{-1}$ 给出
$$
C_3:\quad Y^2=-27s^6+30s^3-3.
$$
[显式 Jacobian 下降和模 41 证书](cubic_twist_points.md) 证明 $C_3(\mathbb Q)=\{(1,0)\}$。在这个点，$t+t^{-1}=(3s^3+1)/(3s^3-1)=2$，故 $t=1$，与 $|t|>1$ 矛盾。这就排除了此前仅由 Faltings 定理保证有限的所有例外比例。

## 分支及项数的后果

- 在五项 B2 中，$7\mid A$ 且 $7\nmid F$，故 $\tau\equiv3^{-\epsilon_3}\bmod7$，是模 7 非立方。分解 $\tau$ 可再保证至少一个上述 $q$ 本身为模 7 非立方。
- 在五项情形，按[四项余数整局部判据](four_sixth_local.md)，7、31 在 $R$ 中的赋值均为 6 的倍数。因此 $q\ge13$，且 $q\ne31$。这一结果同时覆盖 B1–B5。
- 对四项方程，按[三项余数整局部判据](three_sixth_local.md)，新的 $q$ 避开 $7,31,67,79,139,223$。对三项方程，余数为两个平方之和 $(b^3)^2+(c^3)^2$，任何 $p\equiv3\bmod4$ 的赋值为 6 的倍数，因此新的 $q$ 必为 $1\bmod12$。

[奇赋值定理](odd_cyclotomic_trigger.md) 仍给出至少一个赋值为奇数的分圆素数。两条证明分别选取素数，尚未证明总能取同一个赋值与 6 互素的素数。
