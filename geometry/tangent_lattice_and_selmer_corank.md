# 对角三次的切线格、Selmer 余秩与倒数椭圆商

研究对象是等比三项形状 $(x^2,xy,y^2)$ 和两项形状 $(x,y)$ 给出的方程 $P T^6+Q S^6=F^6$，其中 $Q=x^6+y^6$、$P=x^{12}+x^6y^6+y^{12}$。前两轮已全高度关闭 29 组中的 20 组。$(798,761)$ 仍开放。其六次式若可解，乘积椭圆商 $E_\times:Y^2=X^3+16(PQ)^2$ 必须为秩 3。这个秩条件已等价化为固定对角三次曲线的有理点问题。[此前的等价式和证书](rank_three_isogeny_cubics.md)

## 将三个支撑条件和模 $7^4$ 的切线一起做成整格

记三次型为 $f(\mathbf v)=A a^3+B b^3-C c^3$。三个系数两两互素且立方自由。若 $p^e$ 恰好出现在一个系数中，$e=1,2$，则任意本原零点的另两个坐标必都是 $p$ 进单位。由此可把两坐标的比限制在 $p^e$ 下的全部三次根上。三个系数的支撑都可如此使用，合并后每个三维格的指数恰为 $ABC$。

在良素数 7 处，再取 $m=7^2$。每个本原解在模 $m$ 有唯一的射影方向 $\mathbf v_0$，取最后一个 7 进单位坐标为主坐标 $j$，约化为 $v_{0,j}=1$。于是
\[
\mathbf v=\lambda\mathbf v_0+m\mathbf w,\qquad \lambda=v_j,\qquad w_j=0.
\]
因为 $\lambda$ 是单位，$f(\mathbf v)\equiv0\bmod m^2$ 等价于
\[
\lambda f(\mathbf v_0)+m\,\nabla f(\mathbf v_0)\cdot\mathbf w\equiv0\bmod m^2.
\]
这是整数线性同余。由光滑性和 Euler 齐次公式，在两个非主坐标中至少有一个偏导为 7 进单位，两条模 $m$ 的方向条件和这条额外切线条件给出指数 $m^3$。程序用 Hensel 逐层生成全部方向，保留所有射影图。相交后每个格的指数为 $ABC\,49^3$。格基用行列式、支撑同余和切线同余共同核验，再以精确 Gram–Schmidt 枚举包含坐标盒的球。遇到长格线，则用三次多项式的临界点分割再求全部整数零点。[近似曲线的格枚举方法](https://arxiv.org/abs/math/0005139) · [本轮的精确整格实现](../computation/search_ternary_tangent_lattices.py)

对 $(798,761)$ 的三个等价模型，每个模型都有 63 个模 49 的射影方向，配合各自的系数支撑得到 5,103 个格。三个模型的本原坐标盒均完整查至
\[
\max(|a|,|b|,|c|)\le 50\,526\,189\,573\,390\,366\,155.
\]
其中均衡系数
\[
(A,B,C)=(228506620927986073,\ 452462591149635025,\ 676418561371283977)
\]
的上一轮比例界是 $1\,178\,729\,349\,004$。新界限制三个既约整数坐标。三个模型合计检查了 625,475 个经过格线处理后的本原向量，另有 7,683 条长格线用整数零点检验。零命中。轴点也无法发生，因为任意两个系数之比都不是有理立方。[三个坐标窗、格数及模根](../computation/data/rank_three_tangent_lattices.json)

均衡系数三次曲线处处局部可解。整格的支撑根本身给出坏素数处可 Hensel 提升的光滑点。3 处三个系数均为 $1\bmod9$，取 $a=0,c=1$ 并开 $C/B$ 的 3 进立方根。其余有限处为光滑平面三次，Hasse 界给出有限域点，可再提升。实点由实立方根得到。此结论也和下文的 Selmer 维数一致。

同一工具另检查了 $(203,114)$、$(633,266)$、$(931,48)$ 的九个有理三同源模型。限制支撑格数时保留覆盖并选取较强的条件，各组三个本原坐标窗分别至 49,629,003,041,564、624,507,416,204,312,014 和 79,949,936,105,785,797，均无命中。[九条额外模型的范围](../computation/data/geometric_other_tangent_lattices.json)

## 乘积商的 $3^\infty$-Selmer 余秩恰为 3

将一般模型缩放到 $E_\times:Y^2=X^3+16D^2$，其中 $D$ 是 $PQ$ 的无立方因子部分。本轮输入的 $D$ 都是奇数且与 3 互素。在无穷远和 2 处根数分别为 $-1,+1$；3 处根数在 $16D^2\equiv7\bmod9$ 时为 $-1$，否则为 $+1$。对每个 $p\mid D$，其余局部根数为 $(\frac{-3}{p})$。逐处计算又由 PARI 独立核对。九条仍开放的乘积商中，只有 $(798,761)$ 的根数为 $-1$。[局部根数公式](https://msp.org/ant/2011/5-5/ant-v5-n5-s.pdf) · [逐素数计算](../computation/data/geometric_selmer_parity.json)

记 $r_3$ 为 $3^\infty$-Selmer 群的 $\mathbb Z_3$ 余秩。两条三同源的局部行给出的 Selmer 维数上界为 $(3,1)$。由 $[3]=\hat\phi\circ\phi$ 的 Selmer 正合列，完整 $3$-Selmer 的 $\mathbb F_3$ 维数至多为 4。有理三挠贡献一维，所以 $r_3\le3$。两个已知独立点保证 $r_3\ge2$。Dokchitser–Dokchitser 的奇偶性定理令 $(-1)^{r_3}$ 等于根数，从而 $r_3=3$，完整 $3$-Selmer 的维数恰为 4。两个三同源 Selmer 维数也恰为 $(3,1)$。[既有局部行](../descent/cubic_rank_bounds.md) · [奇偶性定理](https://annals.math.princeton.edu/2010/172-1/p11) · [三同源 Selmer 正合列](https://www.impan.pl/shop/publication/transaction/download/product/112589#page=2)

这给出了两个明确的情形。若乘积商有理秩为 3，则均衡系数的三次曲线有有理点，$\Sha(E_\times)[3^\infty]=0$。若有理秩为 2，则这个三次类仍缺少有理点，$\Sha(E_\times)[3^\infty]$ 的余秩为 1。因此**若 3-主部分有限，乘积商必为秩 3**。有限搜索的零命中没有判定这两个情形。

## 第三个椭圆商给出独立的秩条件

从 $PT^6+QS^6=F^6$ 可得到倒数映射
\[
E_{\rm rec}:Y^2=X^3+4P Q^4,\qquad
X=\frac{Q^2 S^4}{T^2 F^2},\qquad
Y=\frac{Q^2(PT^6+F^6)}{T^3 F^3}.
\]
它利用 $S$ 所在的系数以四次幂进入常数。把 $QS^6$ 改负后，常数仍相同。由两个已知的有符号表示得到此商上的两个点
\[
\bigl(Q^2x^4/y^4,\ Q^2(P+y^{12})/y^6\bigr),\qquad
\bigl(Q^2y^4/x^4,\ Q^2(P+x^{12})/x^6\bigr).
\]
当常数中有整数六次幂时，同步缩放两个坐标。有限域中枚举 $F=1,T\ne0$ 以及 $T=0,F=0$ 两类各自的射影边界，两类边界均在可解时映到无穷远。九组仍开放的参数全部得到点的独立性、无挠及所用素数上的饱和性证书，并且已知子群与射影像不相交。因此九组若有正六次点，**倒数商的有理秩也须至少为 3**。对这九个模型用两个已知点作二下降的输入。单阶段最长 18 秒，使用 640 MB 与 1280 MB 栈，结果均为超时或栈不足，因而未取得秩上界。对 $(798,761)$，模 11 和 23 即足以排除已知子群。三个商模 7 的点数分别为 9、12、3，故它们在有理数上两两不同源。[倒数商的秩条件、模像和点数](../computation/data/geometric_reciprocal_quotients.json)

后续把三个倒数商的二下降联到同一个三次域，给出两条参数的类数必要条件和 $(798,761)$ 的指定四次覆盖。[共同类与覆盖](shared_reciprocal_class_field.md)

## 复算

~~~sh
python computation/search_ternary_tangent_lattices.py --out tangent.json
python computation/search_ternary_tangent_lattices.py --other-covers --depth 1 --budget 25000 --max-support-lattices 81 --out other.json
python computation/verify_geometric_selmer_parity.py --gp /path/to/gp --out parity.json
python computation/verify_geometric_reciprocal_quotients.py --gp /path/to/gp --out reciprocal.json
~~~

五项正整数反例仍未找到。本轮的有限窗、Selmer 余秩和真有理点群的秩条件分别记录。
