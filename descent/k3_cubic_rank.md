# 三项方程在同一立方曲线上的秩障碍

设 $f^6=a^6+b^6+c^6$ 是本原正整数解，$a$ 为唯一奇数项。由[已有三项分支定理](../theory/k3_branch_audit.md)，$a$ 同时是唯一的 3-单位，且只余 B1、B2。置
$$
R=f^6-a^6,\quad F=f/(f,a),\quad A=a/(f,a),\quad
E_R:\quad Y^2=X^3-432R^2.
$$

**定理。** 若 $\operatorname{rank} E_R(\mathbb Q)=1$，则以下条件同时成立。

1. $v_2(b)=v_2(c)$，因而 $v_2(R)\equiv1\bmod6$。
2. $v_3(b)=v_3(c)=m$，且 $(b/3^m)^2\equiv(c/3^m)^2\bmod9$。特别地，$R/3^{v_3(R)}\equiv2\bmod9$。
3. 在 B1，若 $F\equiv\pm A\bmod7$，则 $v_7(b)=v_7(c)=n$，且 $(b/7^n)^2\equiv(c/7^n)^2\bmod7$。
4. 在 B2，至少存在一个素数 $q\equiv13,61,73\bmod84$，满足
   $$
   e=v_q(R)\equiv3\bmod6,\qquad R/q^e\bmod q\ \text{为立方剩余}.
   $$

因此，任一条件失败都迫使 $\operatorname{rank} E_R(\mathbb Q)\ge2$。第 4 条把奇赋值、三次幂类和模 7 的二次特征联系在同一个候选素数上。它不依赖第 1、2 条是否排除了某组参数。

## 有理点的三次幂类

同一平面立方曲线 $x^3+y^3=R$ 上有差式点 $P=(f^2,-a^2)$ 和假设的和式点 $S=(b^2,c^2)$。用标准变换
$$
X=\frac{12R}{x+y},\qquad Y=36R\frac{x-y}{x+y}
$$
将它们置于 $E_R$。令 $\omega^2+\omega+1=0$、$z=1+2\omega$，在 $K=\mathbb Q(\omega)$ 的三次幂类群中定义
$$
\kappa(x,y)=
\left[\omega^{-1}\frac{x+\omega y}{x+\omega^2y}\right]
=[Y-12Rz].
$$
后一等式来自
$$
Y-12Rz
=24(1-\omega)(x+\omega^2y)^2(x+\omega y),\qquad
24(1-\omega)=(-2(1-\omega))^3\omega^{-1}.
$$
它是群同态。事实上，令 $s=12Rz$。一条非竖直直线 $Y=mX+t$ 与曲线的三次交点满足 $\prod_i(Y_i-s)=(t-s)^3$，将 $X=(s-t)/m$ 代入交点的首一三次多项式即可得到。水平线直接成立。竖直线上的两项乘积为 $-X^3$。故弦切群律给出同态，并令无穷远点的类为 1。

曲线上无非零有理 3-挠点。3-分点多项式为 $3X(X^3-1728R^2)$。$X=0$ 不能给出有理 $Y$，其它根需要 $R$ 为立方。若 $R$ 为立方，则 $a^2,f^2$ 与该立方根违反三次 Fermat 定理。于是 $\kappa$ 的像是 $E_R(\mathbb Q)/3E_R(\mathbb Q)$ 的商，其维数不超过秩。

已证[分圆三次幂定理](cyclotomic_cubes.md)保证存在 $q\equiv1\bmod3$，使 $F^4+F^2A^2+A^4$ 中的 $q$ 赋值不被 3 整除。因为 $F,A$ 互素，$F^2-\omega A^2$ 与其共轭在 $q$ 的两个上方素理想处分开。$\kappa(P)$ 的对应赋值非零，所以 $\kappa(P)\ne1$。若秩为 1，$\kappa(S)$ 必落在 $\kappa(P)$ 生成的一维空间中。

## 2、3、7 处的分离

比值 $\kappa$ 不受 $x,y$ 的共同缩放影响。以下在每个素数处先除去 $b,c$ 的共同最低赋值。

- **2 处。** $K$ 的剩余域为 $\mathbb F_4$，一个单位为立方当且仅当剩余为 1。$P$ 的两个坐标同奇，故 $\kappa(P)$ 局部为立方。在 $S$ 中，若恰一个归一化坐标为单位，其 $\kappa$ 剩余为 $\omega$ 或 $\omega^2$，必不为立方；若两个都是单位，剩余为 1。这证明第 1 条。
- **3 处。** 取一致化元 $\lambda=1-\omega$，则 $v_\lambda(3)=2$。对 $P$，由 $v_3(F^2-A^2)=v_3(R)-1\ge5$，以及
  $$
  \kappa(P)+1=\frac{-\omega(F^2-A^2)}{F^2-\omega^2A^2}
  $$
  （式中使用幂类的显式代表），知右侧的 $\lambda$ 赋值至少为 9，故 $\kappa(P)$ 为局部立方。若 $S$ 的归一化后仅有一个 3-单位，代表值与 $\omega^{\pm1}$ 只相差一个 $1+\lambda^5\mathcal O_{K_\lambda}$ 中的因子，故类非零。若两个归一化坐标都是单位，记其平方为 $x,y$，则
  $$
  v_\lambda\!\left(\omega^{-1}\frac{x+\omega y}{x+\omega^2y}-1\right)=1+2v_3(x-y).
  $$
  这里规定 $x=y$ 时为无穷大。$1+\lambda^5\mathcal O_{K_\lambda}$ 中的元素是立方，由 Hensel 引理可得。而一个模 $\lambda$ 为 1 的单位立方必为 $1\bmod\lambda^4$，因为 $(1+\lambda t)^3\equiv1+\lambda^3(t^3-t)\pmod{\lambda^4}$。所以当且仅当 $x\equiv y\bmod9$ 时类为零。这给出第 2 条。
- **7 处。** 若 $F\equiv\pm A\bmod7$，则 $\kappa(P)\equiv-1$，为模 7 立方。在 $S$ 中，恰一个单位时 $\kappa(S)$ 非立方。两个都是单位时，平方比只能在 $\{1,2,4\}$ 中，取 $\omega=2$ 或 $4$ 代入，恰有平方比 1 给出立方。于是 B1 的条件 3 成立。B2 中恰一个 $b,c$ 为 7-单位，所以 $\kappa(S)$ 必为非零全局类。

## B2 的指数 3 障碍

若 B2 秩为 1，$\kappa(S)$ 等于 $\kappa(P)$ 或其逆。取互素整数 $r=b/(b,c),s=c/(b,c)$，并置
$$
B=r^4-r^2s^2+s^4,\qquad C=\frac{F^4+F^2A^2+A^4}{3}.
$$
两者在 7 处都是单位。$B$ 模 7 是平方，因为 $r,s$ 中恰一个为单位，$C$ 模 7 则为 $F^4/3$，是非平方。

对任意 $p>3$ 且 $3\nmid v_p(R)$，分圆范数内的素数支撑能由 $\kappa$ 在上方素理想处的赋值判断。若 $p$ 分到范数因子，则一个赋值为 $\pm v_p(R)\bmod3$，否则两个赋值皆零。$K$ 中惰性素数不会进入两个范数因子。因 $\kappa(S)=\kappa(P)^{\pm1}$，$B,C$ 对所有这类 $p$ 的支撑相同，贡献的指数都同余于 $v_p(R)\bmod3$。两者也都与 6 互素。因此 $B/C$ 是有理立方。

由于 $B/C$ 模 7 非平方，存在 $q$ 模 7 非平方，且 $v_q(B/C)$ 为奇数，因而为 $3\bmod6$。若 $q$ 同时整除 $B,C$，两者的赋值都等于 $v_q(R)$ 模 6，矛盾。所以 $q$ 恰出现在一个范数因子中。它必为 $1\bmod3$，又因 $R=b^6+c^6$ 的任何 $3\bmod4$ 素因子赋值都是 6 的倍数，得 $q\equiv1\bmod12$。结合模 7 非平方，得到 $q\equiv13,61,73\bmod84$ 以及 $v_q(R)\equiv3\bmod6$。

还可确定这一素数的单位条件。在 $x^3+y^3=R$ 上，若 $x,y$ 在 $q$ 处归一化后为单位，且 $q$ 分到 $x+y$，则 $\kappa(x,y)\equiv-1$，是局部立方。若 $q$ 分到 $x^2-xy+y^2$，则在 $K$ 的一个上方完备化中
$$
\left[\omega^{-1}\frac{x+\omega y}{x+\omega^2 y}\right]=[R]^{\pm1}.
$$
证明可取 $x+\omega y$ 为相消分量，此时 $x+\omega^2y\equiv-\omega(x+y)$，并使用 $(x+y)(x+\omega y)(x+\omega^2y)=R$。另一分量由共轭得到。共同缩放 $(x,y)$ 只会让 $R$ 乘立方。由于 $q$ 在 $B,C$ 中恰进入一个，秩为 1 意味着两种指定的局部类均为立方，故 $R/q^{v_q(R)}$ 必为模 $q$ 立方。这证明第 4 条。

## 可复现的秩一见证

[三同源矩阵](cubic_rank_bounds.md) 给出一个严格见证。固定 $(F,A)=(11577313,11569537)$，有 $v_2(R)=v_3(R)=6$，两项六次幂余数在所有完备化上可解。三同源下降给出 $\operatorname{rank} E_R\le1$，而差式点的非零类给出反向界。若有两个有理六次幂的表示，第 1 条的同赋值要求便与 $v_2(R)=6$ 冲突。这个固定比例因此被全局排除。旧 Eisenstein 六次幂筛也会排除同一个参数。
