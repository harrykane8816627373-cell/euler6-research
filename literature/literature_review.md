# 文献、公开代码与可主张的范围

查阅日期 2026-11-28。以下用 $(6,1,k)$ 表示一个六次幂等于 $k$ 个正整数六次幂之和。文献中的“非平凡”以及是否允许零项须按原文使用。

## 现状和计算记录

- $k=2$ 无解，直接使用三次 Fermat 定理。检索到的资料中，没有找到 $k=3,4,5$ 的正整数解或完整无解定理。原始 Euler 猜想在其他指数已有反例。更广义的 Lander–Parkin–Selfridge 猜想预测 $k=3,4$ 无解，但允许 $1+5=6$ 的边界。参见 [Lander–Parkin 的五次幂反例](https://www.ams.org/bull/1966-72-06/S0002-9904-1966-11654-3/S0002-9904-1966-11654-3.pdf) 及 [Lander–Parkin–Selfridge 的原始综述](https://doi.org/10.2307/2003249)。
- Lander–Parkin–Selfridge 在第 451 页记录 $1141^6=74^6+234^6+402^6+474^6+702^6+894^6+1077^6$，整数值 $2\,206\,550\,475\,483\,180\,841$ 已复算。该页关于 Subba Rao 的脚注紧随另一张表，无法据此确认附件对 1141 恒等式的首创归属。另核对了 $3^6+19^6+22^6=10^6+15^6+23^6=160\,426\,514$。参见 [AMS 原论文](https://www.ams.org/mcom/1967-21-099/S0025-5718-1967-0222008-0/S0025-5718-1967-0222008-0.pdf) 及 [Subba Rao 1934 原文入口](https://doi.org/10.1112/jlms/s1-9.3.172)。
- Resta–Meyrignac 2003 的 §4 报告正在进行的 $(6,1,6)$ 分布式搜索，在 $f<730000$ 范围未发现解。原文使用严格小于，并谈六项搜索。没有从原文核实该搜索包含每种补零情形，因此不把数值转写为独立认证的五项下界。来稿中的 $800000$ 未找到可复核的原始覆盖证据。参见 [Resta–Meyrignac 2003 原论文](https://www.ams.org/mcom/2003-72-242/S0025-5718-02-01445-X/S0025-5718-02-01445-X.pdf)。
- 六次幂两边各三项已有几何构造，考虑指数为偶数时变号保持单项六次幂，把一项移边会改变其系数符号。因此相关构造只提供几何技术参考。参见 [Bremner, A Geometric Approach to Equal Sums of Sixth Powers](https://doi.org/10.1112/plms/s3-43.3.544) 及 [Choudhry, On Equal Sums of Sixth Powers](https://doi.org/10.1216/rmjm/1021477246)。

## 两项六次幂的纤维

- Newton–Rouse 的 Theorem 5 给出去六次幂因子后的局部可解标准，§5 给出十个椭圆映射，Theorem 6 处理非挠性。§6–8 使用二次扭转的模形式信息、3-同源下降、完整 2-下降和 Mordell–Weil 筛，证明 $164634913$ 是最小的可写成两个有理六次幂而不能写成两个整数六次幂的正整数。精确核对 $44^6+117^6=164634913\cdot5^6$。论文的 $111625$ 个候选已在作者的有限范围中经过局部预筛。参见 [期刊论文](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/integers-that-are-sums-of-two-rational-sixth-powers/36425CBE1A7009E8FCFCE0D383B1BE3F)、[预印本](https://arxiv.org/html/2101.09390v2) 及 [作者公开的 Magma 等脚本](https://github.com/newtan18/Sums-of-Two-Sixth-Powers)。
- Euler 的四次式 $x^4-x^2y^2+y^4=z^2$ 已是经典结果。其在本轮的用途是为任意不等六次幂对提供一个受限素数支撑的非零 2-同源类。本仓库独立给出秩零和有限域点数的证明。参见 [Mukhopadhyay–Shorey 式 (8) 及其对 Mordell 的引用](https://www.impan.pl/shop/en/publication/transaction/download/product/82726)。
- Dokchitser–Dokchitser 定理应用于 $2^\infty$-Selmer 余秩。由 Cassels–Tate 交错配对可进一步处理有限 $2$-Selmer 维数的奇偶性。参见 [Dokchitser–Dokchitser](https://annals.math.princeton.edu/2010/172-1/p11) 和 [Poonen–Stoll](https://arxiv.org/abs/math/9911267)。

## 局部—整体方法与原创性范围

- 光滑射影完全交（维数至少 3）的 Brauer 结论来自 Lefschetz 等经典结果。开簇的坐标下降采用显式单位群、Hochschild–Serre、Artin 互反与有限域点数，相关定理可分别查阅 [Colliot-Thélène 的附录](https://math.berkeley.edu/~poonen/papers/random.pdf)、[Conrad 的分圆 Artin 映射](https://math.stanford.edu/~conrad/papers/mainthm.pdf) 与 [Lang–Weil](https://doi.org/10.2307/2372655)。
- 基础模约束、两项纤维的 Jacobian 分解和 Euler 四次式是复核或已知工具。相对于附件，本轮新增了不等对的指定类及处处局部可解见证、三项的位置排除、天然 72 阶群内的商枚举，以及开簇完整代数障碍与有限测试的区别。未对这些推论主张全球文献首创。

## 第二轮的理论输入

- 限定支撑后的 Selmer 矩阵使用标准 2-同源四次式。区分逐处有点、Selmer 群包含类和该类来自有理点，参见 [Schaefer–Stoll 的下降算法](https://ftp.mathe2.uni-bayreuth.de/stoll/papers/p-descent-long.pdf)。
- 两项纤维的局部判据及 $D=2017$ 的局部可解性由 Newton–Rouse 已记录。第二轮给出对特定支撑的简短矩阵排除证书和无限族的密度证明。其无限性用到 [Lenstra 的 Chebotarev 定理叙述](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)。矩阵和共同支撑的推导均在本仓库中给出。

第三轮的两种附加行将 $r^2+s^2$ 与 $\Phi_{12}(r/s)s^4$ 的本原分解用在实际提升上。两条具体纤维都落在 Newton–Rouse 的有限研究范围内。本轮的贡献是这些参数的独立附加行证书，以及无穷族和联合符号的证明。二次互反及其分圆场背景可参见 [Stevenhagen 的 Kummer 理论讲义](https://websites.math.leidenuniv.nl/algebra/Stevenhagen-Kummer.pdf)。

第四轮的四项整局部判据沿用平面六次曲线的 Hasse–Weil 方法，证明大素数处无需再做有限表检查。互补对符号则取自 $D_{ij}+D_{kl}=f^6-a^6$ 和两个 Eisenstein 二次因子的模 4 结构，证明附在研究笔记中。这里仅说明相对于仓库前几轮的推进。参见 [Newton–Rouse 的大素数处局部方法](https://arxiv.org/html/2101.09390v2#S4)。

本轮的 Eisenstein 下降使用范数欧几里得性与共轭因子的唯一分解，把立方商的因子提升成带取向的六次幂类。$D=5042,451865$ 由来稿第六轮提出，当前仓库用与该轮秩界不同的直接下降重新证实。新增的应用是三项归一化射线的覆盖排除，以及五项余数的共同坐标检验。没有在本轮验证来稿的一般 3-同源 Selmer 矩阵，也不主张这些下降形式的文献首创。参见 [Garrett 的二次整数环分解笔记](https://www-users.cse.umn.edu/~garrett/m/mfms/notes_c/factorization_zetas.pdf) 与 [本仓库证明](../descent/eisenstein_sixth_lifts.md)。

分圆因子比值的立方障碍使用 PARI/GP 2.17.4 的代数 2-下降秩界。[函数文档](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellrank) 明确区分无条件秩界和数值解析秩。含 3 的扭转只使用 [Faltings 定理](https://doi.org/10.1007/BF01388432) 的有限性。相消边的模 13 投影由初等因子分解和首位线性关系推出。[本仓库证明与证书](../descent/cyclotomic_cubes.md)。

本次计算将含 3 的扭转写成首一奇次数模型，使用 [Stoll 的 2-下降](https://www.impan.pl/shop/en/publication/transaction/download/product/83397) 的平方类、局部维数和好约化赋值结论。数域的类群与单位均经过 [PARI/GP 的无条件核验](https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#bnfcertify)。曲线唯一有理点由模 41 函数空间检验证明。[明确的局部生成元和有限证书](../descent/cubic_twist_points.md)。

三项曲线的三次同源核和 Kummer 函数来自 [Cohen–Pazuki](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)。本仓库直接比较差式点与和式点的局部 Kummer 类，并从有理素数与 Eisenstein 素因子的剩余类构造必要矩阵。这个上界证书不需要附件的三次互反对角公式，也未将矩阵宣称为完整的 Selmer 群。[秩障碍与证明](../descent/k3_cubic_rank.md)。

两项六次幂到 $M_D,M_{4D},M_{D^3}$ 的有理映射见 [Newton–Rouse §5](https://arxiv.org/html/2101.09390v2#S5)，其定理 6 用非挠性得到秩非零条件。本轮比较局部三次类得到秩至少 2 的条件，并将其中一个类写成实二次域的指定理想与单位。理想类模立方的一般方法见 [Cohen–Pazuki §4](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)。[配对的证明与证书](../descent/mordell_pair_rank.md)。
