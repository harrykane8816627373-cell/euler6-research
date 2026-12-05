# 乘积商的共同平方类与五个平移覆盖

继续研究等比三加二纤维
\[
PT^6+QS^6=F^6,\qquad Q=x^6+y^6,\quad P=x^{12}+x^6y^6+y^{12}.
\]
记 $D=PQ$、$d=4D$、$\theta^3=d$、$K=\mathbb Q(\theta)$。九组未决参数满足 $D\equiv1\bmod 8,9$，且 $D$ 的素因子赋值均为 1 或 2。整个研究盒的 29 组中，20 组已经全高度排除。[共同类的前轮证明](shared_reciprocal_class_field.md)

## 乘积商也取同一个二下降类

在 $F\ne0$ 时写 $u=T^2/F^2,\ v=S^2/F^2$，并允许比较有符号原式 $Pu^3+\varepsilon Qv^3=1$，其中 $\varepsilon=\pm1$。乘积商
\[
E_\times:Y^2=X^3+d^2,\qquad
X=-\varepsilon d u v,\qquad Y=d(Pu^3-\varepsilon Qv^3)
\]
的二下降元素为 $X+\theta^2$。在 $K^\times/K^{\times2}$ 中有
\[
[X+\theta^2]=[\theta^2(1-\varepsilon\theta uv)]=[1-\varepsilon\theta uv].
\]
以 $F$ 为分子的倒数商 $E_{F,\varepsilon}:Y^2=X^3-\varepsilon d$ 取 $X_F=1/(uv)$，给出的类为 $[X_F-\varepsilon\theta]=[1-\varepsilon\theta uv]$，其中利用了 $uv$ 为平方。结合前轮恒等式，正六次点的四个商共同给出这个类。取 $\varepsilon=-1$，将 $(u,v)=(1/x^4,y^2/x^4),(1/y^4,x^2/y^4)$ 代入，乘积商旧点的两个二下降值正是前轮已知的两个独立类，点的次序互换。

这把 $(532,243)$、$(633,266)$ 的类群障碍传给有已知秩上界的乘积商。若有正六次点，它的共同类在乘积商上也独立于旧两点，所以两例的乘积商有理秩均至少为 3。两例根数为 $+1$。由 $p$-奇偶性，$2^\infty$-Selmer 余秩至少为 4，$3^\infty$-Selmer 余秩恰为 4，后一上界来自原先的两条三同源。若有理秩仅为 3，则 2、3 主 Tate–Shafarevich 群都须有正余秩。$(798,761)$ 的乘积商原有必要秩 3，且其 $3^\infty$-Selmer 余秩恰为 3。[奇偶性定理](https://annals.math.princeton.edu/2010/172-1/p11) · [本轮有限域与根数核验](../computation/data/product_kummer_link.json)

## 用两个二下降分离类群条件

令 $E_+:Y^2=X^3+d$、$E_-:Y^2=X^3-d$。三个商的二挠域使用同一个 $K$，分别以 $-\theta^2,-\theta,\theta$ 为三次根。定义 $V$ 为 $K^\times/K^{\times2}$ 中范数为平方、所有有限处赋值为偶数的子空间。将元素 $(\alpha)=\mathfrak a^2$ 送到 $[\mathfrak a]$，得到类群二挠，核由平方范数单位类组成。任何偶赋值元素的范数绝对值已是平方，通过乘 $-1$ 可取正范数。$K$ 有一个实嵌入和一对复嵌入，故单位秩为 1，$\dim V=\mathrm{rk}_2\mathrm{Cl}(K)+1$。

在每个奇坏素数处，$K$ 的局部完成是三次域，范数核的平方类平凡。在良奇素数处，局部 Kummer 像恰是范数为平方的单位类。可分约化保证来自椭圆点的赋值为偶数。反向由局部群阶给出，单位类范数核与椭圆群模 2 的阶相同，均为 $2^{r-1}$，其中 $r$ 是局部三次代数的分量数。唯一实处的范数条件已满足局部要求。因此三个二 Selmer 群从同一个 $V$ 出发，只需施加 2 处的 Kummer 直线条件。[局部 Kummer 像](https://intlpress.com/api/bgcloud-front/resource/pdf/volume/1806601872339267586-1806601872339267586-d977787ae6f21177d2be4babf8289aad.pdf)

因为 $D\equiv1\bmod8$，$D$ 在 $\mathbb Q_2$ 中有六次根，可在局部缩放到 $D=1$。设 $\pi^3=2$，则 $\theta=\pi^2$。每个椭圆群在 2 处模二的维数为 1。以 $E_\times$ 的 $X=1$ 和 $E_+$ 的 $X=4$ 读到同一非平凡类 $[1+\pi^4]$。两点的纵坐标平方分别为 17 和 68。$E_-$ 的点 $(2,2)$ 读到 $[\pi-1]$。这两个类各自和乘积都可在 $\bmod\pi^7$ 判断为非平方。程序在 $\mathbb Z_2[\pi]/(\pi^7)$ 枚举单位平方，独立核验这一点。

令 $U$ 为全局无分歧且实处裂开的平方类空间，维数是普通类群二秩 $h_2$。在 2 处，范数为平方的无分歧类只能为平凡类，所以 $U$ 是 $V$ 的二进局部化的核。由不同的二进直线得
\[
\begin{aligned}
\mathrm{Sel}_2(E_\times)&=\mathrm{Sel}_2(E_+),\\
\mathrm{Sel}_2(E_\times)\cap\mathrm{Sel}_2(E_-)&=U.
\end{aligned}
\]
九例中，每例的 $E_\times$、$E_-$ 根数相反。椭圆曲线的 Cassels–Tate 配对在除去最大可除部分后交错，加上无有理二挠及 $2$-奇偶性，故两边二 Selmer 维数奇偶相反。两空间的维数因而恰是 $h_2$ 与 $h_2+1$，其和等于 $V$。若找到 $E_-$ 上一个实现非平凡二进类的有理点，则 $\mathrm{Sel}_2(E_\times)=U$。这样在 $(532,243)$、$(633,266)$ 上可推出 $h_2$ 为偶数，结合原六次正点所需的 $h_2\ge3$，类数的必要整除将从 8 提高到 16。现有根数和局部计算尚未选定 $V$ 实际所占的二进直线。[Cassels–Tate 配对](https://arxiv.org/abs/math/9911267) · [根数与 Selmer 奇偶](https://annals.math.princeton.edu/2010/172-1/p11)

## 用二次范数寻找能选定二进直线的点

在 $E_-$ 上取 $X=2m b^2,\ Y=2a$，其中 $m$ 为正的平方自由整数，$m\equiv1\bmod4$，$b$ 为正奇数。只要找到一点，$v_2(X)=1$ 就使 $(X-\theta)/\theta$ 在局部带有非零的一次 $\pi$ 项，给出要求的非平凡类。方程为
\[
a^2-2m(mb^3)^2=-D.
\]
限制 $\gcd(m,6D)=1$。对 $p\mid m$，$-D$ 必须是模 $p$ 平方。对 $D$ 的每个奇赋值素因子 $p$，$2m$ 必须是模 $p$ 平方。$m=1$ 在九例均有明确惰性素数障碍，其中三个重点例可以分别用 157、5、2861。其余候选在小判别式实二次域中先认证类群，再求范数 $-D$ 对正范数单位的全部轨道。若以 $A+B\sqrt{2m}$ 表示轨道元素，按正单位指数的两侧单调完整枚举 $|B|\le m L^3$，再检验 $|B|/m$ 是否为奇立方。轨道元素的系数绝对值与 $|\alpha|+D/|\alpha|$ 成正比，故从极小处沿两侧枚举即可覆盖有限窗。$D=m=1$ 的对照精确恢复 $(2,2)$。

在 $m\le50\,000$、$b\le10^{60}$ 内，九组共取得并认证 217 个通过必要条件的二次范数参数，枚举 335,278 个轨道元素，未取得指定二进类的新点。$(532,243)$ 另以 PARI 的约化生成多项式和较轻的零旗标重试三次域类群，初始栈 320 MB、最大栈 750 MB、95 秒到时后仍未返回类群。因而三个重点三次域的二秩上界仍待证。[范数参数、单位、轨道计数及结果](../computation/data/negative_dyadic_line.json)

## $(798,761)$ 的五类翻译成两个有理点模型

互补商 $E_C:Y^2=X^3+n$ 已证秩为 3。其二下降中，$G,H$ 的位掩码为 5、7，剩余五类为 1、2、3、4、5。设 $\gamma_4:C_4\to E_C$ 是位掩码 4 的二覆盖。对有理点做平移直接加上它的二下降类，从而覆盖公式为

| 二下降类 | 映射 |
| --- | --- |
| 1 | $\gamma_4+G$ |
| 2 | $[2]+(G+H)$ |
| 3 | $\gamma_4+H$ |
| 4 | $\gamma_4$ |
| 5 | $[2]+G$ |

每一行覆盖类中所有有理点。这里没有假定倒数商的共同类属于已知二维空间。对 2 和 5，用 $u:v$ 和 $w^2=v(u^3+n v^3)$ 表示倍点前的普通椭圆点 $(u/v,w/v^2)$，另精确检查无穷远。对 1、3、4，复用原来的四次式 $w^2=R(u,v)$ 和映射 $(H_4/w^2,G_6/w^3)$，在有限域中把原六次点的完整射影像反向平移，再与覆盖点的约化比较。保留四次式约化为零的分支，由其它素数和精确验收判定。两种模型都枚举 $\gcd(u,v)=1$、$v\ge0$、$\max(|u|,v)\le L$ 的完整参数窗。

| 类 | 参数高度 $L$ | 本原向量 |
| --- | ---: | ---: |
| 1 | 187,821 | 225,907 |
| 2 | 104,551 | 227,186 |
| 3 | 185,593 | 229,242 |
| 4 | 3,369,628 | 206,918 |
| 5 | 274,460 | 205,628 |

五窗合计 1,094,881 个本原向量，全部在筛中排除。各类高度属于各自映射的参数。当共同类已知为 $H$ 或 $G+H$ 时，前轮额外联筛在类 4 上有更大的条件窗口。五项正整数反例仍未找到。[全部平移、逐素数方向数与整格窗口](../computation/data/translated_complementary_covers.json)

后续以负号直接商全高度排除了 $(399,314)$ 和 $(633,266)$，并将乘积商立方类与二下降联成具体三同源覆盖。[新排除、覆盖与正立方种子](negative_direct_and_isogeny_pullbacks.md)

## 复算

~~~sh
python computation/verify_product_kummer_link.py --gp /path/to/gp --out product-link.json
python computation/search_negative_dyadic_line.py --gp /path/to/gp --out negative-line.json
python computation/search_translated_complementary_covers.py --gp /path/to/gp --out translated.json
~~~
