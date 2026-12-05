# 有理第三项的分母窗与椭圆曲线的定向分母

给定八组固定的 $F,A,B$，记 $R=F^6-A^6-B^6$。上轮关闭了第三项为整数的窗口。本轮把第三项改为 $a/d$，并允许最后两项使用任意有理分母。另从一条经筛选出现的四次扭曲曲线生成三条真正带分母的双六次幂表示。五项正整数反例仍未找到。[八组输入](ternary_sixth_frontier.md) · [上轮整第三项结论](target_norm_classes_and_local_cover.md)

## 有理第三项的完整分母窗

取 $\gcd(a,d)=1$ 且 $a>0$，待补的两项余数为
$$
N_d=R d^6-a^6>0.
$$
若 $a/d$ 能参与原三项表示，任何整除 $d$ 的素数都整除三项的最小公分母。清分母以后，本原三项的六次幂和须在该素数处为零。模 8、9、7，以及模 $31,67,79,139,223$，都不存在三个分量中至少一个为单位的零和。因此可以直接跳过含这些素数的 $d$。[原共同分母证明](ternary_sixth_frontier.md#1-共同分母和三个单位位置)

对其余 $d$，先计算 $a^6<Rd^6$ 的精确整数上限。在 2、3 及 $p\equiv3\bmod4$ 的小素数处，从 $Rd^6-a^6$ 的允许局部类反推 $a$ 的同余进程。进程保留零读数，后面再去掉实际的公六次幂。最稀疏的几个小模数先用 CRT 相交，余下的模数只检查格中已生成的 $a$。程序以朴素逐点枚举检验小窗的覆盖，也复现分母 5 的正对照 $(146,35,322)/5$。

对通过完整基础筛的 $N_d$ 做严格素因子分解，按同一有理比例分配二次与四次范数的六次类。Euler 四次式、高斯朝向和 Eisenstein 朝向依次排除剩余分配。表中的计数是已固定一项的目标记录，每个目标最后两项的有理高度不限。

| 第三项的既约分母 | 正既约分数 | 因分母支撑直接排除 | 通过基础筛且完整分解 | 通过二次与四次范数首筛 | 高斯筛后 | 最终未决 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2–19 | 1,843,005 | 913,761 | 2,807 | 498 | 2 | 0 |
| 20–37 | 4,832,091 | 3,190,421 | 4,352 | 792 | 1 | 0 |
| 38–64 | 12,823,626 | 7,588,867 | 14,421 | 2,388 | 7 | 0 |
| 合计 | 19,498,722 | 11,693,049 | 21,580 | 3,678 | 10 | 0 |

结合整第三项的结论，**八条三项余数若有正有理解，三个底数各自的既约分母都至少为 65**。这个推论可对任一底数应用，因为三个待补项互换对称。大于 64 的分母及其他左侧形状仍开放。[分窗统计、报告哈希及最后十条目标](../computation/data/rational_third_leg_certificate.json)

### 最后的高斯朝向

十条目标在高斯筛后合计留下 11 个朝向。固定四次费马因子的支撑分配后，Eisenstein 整数中的 $u^2+\omega v^2=\eta\pi H^6$ 仍要求同一个 $\eta\pi$ 同时满足两个平方及其和的六次类。证书逐个记录模 16、27、7 和坏支撑的首个失败位置。以 $(F,A,B,a,d)=(2173,1806,1974,11718,13)$ 为例，最后两个单位朝向在模 19 失败。其四次因子 $Q=52520714952532652261833489$ 还给出独立的秩零商 $Y^2=X(X^2-QX+Q^2)$。秩界为 $[0,0]$，有理挠群仅有 $O,(0,0)$，原正比值须有 $X>0$。[逐朝向记录与秩界](../computation/data/rational_third_leg_certificate.json) · [PARI/GP 秩证书定义](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

## 把分母深度变成椭圆指标条件

另一个目标 $(2245,1050,1680,4494,5)$ 虽被 Eisenstein 支撑排除，却提供了可继续构造的四次平方类 $Q=2353$。设
$$
E:\ Y^2=X(X^2-QX+Q^2),\qquad
P=(Q/49,5536609/343),\qquad T=(18100,2293270).
$$
$P$ 来自比例 $1:7$，因为 $1-7^2+7^4=2353$。标准二下降的横坐标类是群同态。令 $S=aP+bT$，取 $a$ 奇、$b$ 偶，则 $X(S)/Q$ 为有理平方，可恢复本原正比例 $u:v$，且 $u^4-u^2v^2+v^4$ 精确落在 $Q$ 的平方类。[奇倍和二下降的前置构造](cayley_sixth_pairs.md#2-固定非单位类再预先生成两个真六次底数)

现在要求某个良素数 $q\equiv1\bmod12$ 给出真正的分母。先在 $E(\mathbb F_q)$ 中令 $S$ 约化为横坐标非零的二挠点。在给定的约化陪集里写
$$
S=S_0+j\,A P+k\,B T
$$
其中 $A,B$ 分别是相应约化阶与 2 的最小公倍数。令形式参数 $z=-X/Y$。由于 $a_1=a_3=0$，取负把 $z$ 变成 $-z$，形式群加法没有总次数 2 的项。在 $q$ 的核中因此可以模 $q^3$ 直接相加。除去已知的一次 $q$，目标成为
$$
z(2S_0)/q+j\,z(2AP)/q+k\,z(2BT)/q\equiv0\pmod{q^2}.
$$
这是一条线性同余，可在给定的指标盒中完整求解。非零二挠点附近，$Y$ 是局部参数，倍点保留它的赋值，因为 2 是单位。所以这条同余强制 $v_q(Y(S))\ge3$。$u,v$ 在当地都是单位，椭圆方程随即给出 $q^6\mid u^4-u^2v^2+v^4$。[两项有理六次幂的椭圆商背景](https://doi.org/10.4153/S0008439522000157) · [指标同余与精确反算](../computation/construct_steered_reciprocal_seeds.py)

在 $|a|,|b|\le320$ 的盒中得到以下结果。命中的三条都以精确整数验证。定义
$$
M=(u^6+v^6)/q^6=\left(\frac u q\right)^6+\left(\frac v q\right)^6.
$$
每条的 $M$ 都是正整数，且 $q$ 是两个有理底数的既约分母。

| 指定分母 $q$ | 盒中指标对 | 取出的 $(a,b)$ | 两个分子的十进制位数 | $M$ 位数 |
| ---: | ---: | --- | --- | ---: |
| 37 | 8 | $(51,148)$ | 18,570、18,570 | 111,409 |
| 61 | 0 | — | — | — |
| 73 | 2 | $(9,-264)$ | 71,767、71,767 | 430,589 |
| 97 | 2 | $(51,-168)$ | 36,514、36,515 | 219,077 |

三条的四次范数在对应 $q$ 处赋值恰为 6。它们构成新双六次种子库。种子的正整数 $M$ 尚未与任何五项左余数完成匹配。仓库保存椭圆点、倍点指标、位数和 SHA-256，复算可导出完整整数。[三条种子及分母 61 的空窗](../computation/data/steered_reciprocal_norm_seeds.json)

对三个命中的素数，独立核对的有限域群阶依次为 44、84、96。用完整坐标再次计算了本原性、四次因子的赋值、两项六次和与整数摘要。[精确导出脚本](../computation/construct_steered_reciprocal_seeds.py)

## 可逆的亏格二桥

对于一般分配 $u^2+v^2=Lh_1^6,\ V(u,v)=Q_1 h_2^6$，令 $x=u/h_1^3,\ y=v/h_1^3,\ r=xy,\ w=h_2/h_1^2$。则
$$
x^2+y^2=L,\qquad 3r^2+Q_1 w^6=L^2 .
$$
若找到 $r,w>0$ 的精确有理桥点，只需共同检验 $L+2r$ 和 $L-2r$ 是平方。取它们的非负平方根 $s_+,s_-$，最后两个有理底数是 $(s_+\pm s_-)/(2w)$。这一步可逆，能同时检查平方过渡和原六次幂恒等式。桥的两个椭圆读数为
$$
\begin{aligned}
(-3Q_1w^2,9Q_1r)&\in \{Y^2=X^3+27(LQ_1)^2\},\\
(3L^2/w^2,9L^2r/w^3)&\in \{Y^2=X^3-27L^4Q_1\}.
\end{aligned}
$$
第二条用到指定分配中的 $L,Q_1$。三个新种子都回代了两张椭圆图和平方逆式。在原目标上，两个椭圆读数和两条平方须由同一个 $r,w$ 给出。[生成和正向、逆向核验](../computation/construct_steered_reciprocal_seeds.py)

后续联合读出 5、13、181 和 31 的条件，排除了四次平方类 2353 匹配当前 383 个勾股权数的所有方式。改用高斯范数自动限制支撑后，产生两个处处局部的指定勾股权数。[后续证书与新种子](weighted_local_joins_and_triangle_square_norms.md)

## 复算

~~~sh
python computation/audit_rational_third_leg.py --lower-den 2 --upper-den 19 --gp /path/to/gp --out classes1.json
python computation/audit_rational_third_leg.py --lower-den 20 --upper-den 37 --gp /path/to/gp --out classes2.json
python computation/audit_rational_third_leg.py --lower-den 38 --upper-den 64 --gp /path/to/gp --out classes3.json
python computation/steer_split_norm_lattices.py --input classes1.json --search-cap 0 --out charts1.json
python computation/steer_split_norm_lattices.py --input classes2.json --search-cap 0 --out charts2.json
python computation/steer_split_norm_lattices.py --input classes3.json --search-cap 0 --out charts3.json
python computation/certify_rational_third_leg.py --window classes1.json charts1.json --window classes2.json charts2.json --window classes3.json charts3.json --gp /path/to/gp --out rational-third.json
python computation/construct_steered_reciprocal_seeds.py --gp /path/to/gp --out norm-seeds.json --coordinates full-coordinates.json
~~~
