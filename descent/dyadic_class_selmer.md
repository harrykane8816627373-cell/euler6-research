# 由 2 上方的理想类精确计算三同源 Selmer 维数

设 $d>1$ 为平方自由整数，$3\nmid d$，并且 $d$ 为偶数或 $d\equiv1\bmod8$。记 $K=\mathbb Q(\sqrt d)$，$E=M_{d^3}$，$E'=M_{-27d^3}$，$\phi:E\to E'$ 为以横坐标零的三挠点为核的标准三同源，$\hat\phi$ 为对偶。在奇数情形任选 $\mathfrak p_2\mid2$，令
$$
C_d=\begin{cases}
\mathrm{Cl}(K)/\langle[\mathfrak p_2]\rangle,&d\text{ 为奇数},\\
\mathrm{Cl}(K),&d\text{ 为偶数},
\end{cases}
\qquad t=\dim_{\mathbb F_3} C_d/3C_d.
$$
两条 2 上方素理想的类互逆，商不取决于选择。奇 $d$ 时，若 $[\mathfrak p_2]\ne0$ 于类群模 3，$t$ 比实类群的 3-秩少 1。

## 1. 两个三同源 Selmer 群的精确维数

**定理。** 有同构与维数公式
$$
\mathrm{Sel}^{\phi}(E/\mathbb Q)\simeq\operatorname{Hom}(C_d,\mathbb F_3),\qquad
\dim\mathrm{Sel}^{\hat\phi}(E'/\mathbb Q)=t+\nu,
\qquad \nu=\begin{cases}2&d\text{ 为奇数},\\1&d\text{ 为偶数}.\end{cases}
$$
特别地，实际秩与 $3^\infty$-Selmer 余秩均至多为 $2t+\nu$。

**局部像。** 令 $c_p(\phi)=|E'(\mathbb Q_p)/\phi E(\mathbb Q_p)|/|E[\phi](\mathbb Q_p)|$。应用 Bhargava–Elkies–Shnidman 的局部比率公式。$k=d^3$ 无六次幂因子，$p\ge5$ 处 $v_p(4k)$ 只有 0、3，而 $k\equiv\pm1\bmod9$。所以 $c_p(\phi)=1$ 对所有有限 $p\ne2$ 成立。在 $p=2$，若 $d$ 奇，则 $v_2(4k)=2$、$K$ 中 2 分裂，公式给 $c_2(\phi)=1/3$。若 $d$ 偶，则 $v_2(4k)=5$，给出 $c_2(\phi)=1$。核的非零点在 $p$ 处有理当且仅当 $d$ 为 $\mathbb Q_p$ 平方。因此 $p=2$ 的 Kummer 像在两种情形都平凡。$p\ne2$ 的像在 $K$ 不分裂处平凡，在分裂处恰有三个元素。[局部比率见 Bhargava–Elkies–Shnidman 命题 34](https://math.huji.ac.il/~shnidman/j%3D0fixedtypos.pdf)。

对 $p\ge5$ 且在 $K$ 分裂的情形，$p\nmid d$，故曲线有好约化，三同源的度与 $p$ 互素。Kummer 类在最大无分歧扩张上为零。这可从好约化模型的有限 étale 同源看出，剩余域代数闭时可提升同源原像。局部像恰为一维无分歧字符空间。[好约化时的 Kummer 像见同文命题 35](https://math.huji.ac.il/~shnidman/j%3D0fixedtypos.pdf)。

**3 分裂时。** 取 $\sqrt d\in\mathbb Q_3$ 作坐标缩放，将 $E'$ 化成 $Y^2=X^3-27$。局部像的阶已知为 3，所以只需给出一个非平凡无分歧类。在曲线上取 $(1,y)$，其中 $y^2=-26$。$-26=1-27$ 有 3 进平方根，也有 3 进立方根，故 $y$ 为立方。设 $\pi=\sqrt{-3}$。Kummer 代表 $y+3\pi$ 的类可用 $1-\pi^3/y$ 表示。在 $\mathbb Q_3(\pi)$，立方根若存在，其模 $\pi$ 为 1，故写作 $1+\pi T$。方程化为
$$
T^3-T-\pi T^2=-1/y.
$$
它模 $\pi$ 无根且可分，在三次剩余域中有根，并由 Hensel 引理提升。因此 Kummer 扩张恰为无分歧三次扩张。这个类下降到 $\mathbb Q_3$ 后仍是非平凡无分歧字符，因为二次基变换不能消去三次分歧或三次扩张。故 3 分裂时局部像也恰为无分歧字符空间。[三同源代表元见 Cohen–Pazuki 命题 1.4 及第 4 节](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)。

**从局部条件到类群。** $E[\phi]$ 的 Galois 特征为 $\chi_d$。限制到 $K$ 将 $H^1(\mathbb Q,E[\phi])$ 等同于 $K$ 的三次加法字符中被二次共轭取负的部分，由限制与膨胀正合列且 $2$ 与 $3$ 互素得到。在 $K$ 不分裂的有限素数处，无分歧字符在共轭下不变，所以无分歧的取负字符只能为零。在 $K$ 分裂处，上面的局部像恰要求无分歧，惟奇 $d$ 的两处 2 要求完全分裂。实处无额外条件，因为其 Galois 群阶为 2。

类域论将这些全局无分歧字符等同于 $\operatorname{Hom}(\mathrm{Cl}(K),\mathbb F_3)$。所有此类字符自动被共轭取负，因为理想与其共轭的积为主理想。奇 $d$ 时还要字符在 $[\mathfrak p_2]$ 上为零，得到 $\operatorname{Hom}(C_d,\mathbb F_3)$。这个证明给出等式而非只给出必要的类群条件。[无分歧三次扩张与类群](https://arxiv.org/pdf/1301.3563)。

**对偶维数和秩界。** $E(\mathbb R),E'(\mathbb R)$ 连通，实同源满射，核阶为 3，故 $c_\infty(\phi)=1/3$。两个有理同源核均平凡，Cassels 公式给 $|\mathrm{Sel}^{\phi}|/|\mathrm{Sel}^{\hat\phi}|=3^{-\nu}$，即所述维数。两同源维数之和控制实际秩及完整 $3^\infty$-Selmer 余秩，见[已有的正合列论证](coupled_two_three_rank.md#3-三同源上界的奇偶校正)。[Cassels 比率见 Bhargava–Elkies–Shnidman 式 (21)](https://math.huji.ac.il/~shnidman/j%3D0fixedtypos.pdf)。

## 2. 奇平方自由部分必须满足 2 上方类的可除性

**定理。** 若 $D=u^6+v^6$ 是两个非零有理六次幂之和，且 $d=\operatorname{sf}(D)$ 为奇数，则 $d\equiv1\bmod8$，并且
$$
[\mathfrak p_2]\in 3\,\mathrm{Cl}(\mathbb Q(\sqrt d)). \tag{1}
$$
所以判别式为 $d$ 的每个三次域都必须在 2 完全分裂。

**证明。** 归一化成互素正整数 $r,s$。若两数都奇，$r^6+s^6$ 的 2-赋值恰为 1，与 $d$ 奇矛盾。故可取 $r$ 奇、$s$ 偶。设 $n=r^6+s^6$，$j=v_2(s)>0$。$n\equiv1\bmod8$，因此 $K$ 在 2 分裂。取 $\xi=r^3+\sqrt n$，其范数为 $-s^6$。对于奇素数 $p\mid s$，在 $K$ 中分裂，$\xi$ 只在其中一处有正赋值，等于 $6v_p(s)$。因为另一个因子相差一个 $p$-单位，范数的赋值全进入一处。2 的两个分量中，赋值为 $1,6j-1$。确实，两分量 $r^3\pm\sqrt n$ 都偶，和等于 $2r^3$，故最小赋值恰为 1，再用范数。

选 $\mathfrak p_2$ 为赋值 1 的那一处，可以明确写出
$$
(\xi)=\mathfrak p_2\bar{\mathfrak p}_2^{-1}\mathfrak a^6,
\qquad
\mathfrak a=\bar{\mathfrak p}_2^{\,j}\prod_{\substack{p\mid s\\p>2}}\mathfrak p_p^{v_p(s)},
\quad N\mathfrak a=s.
$$
在类群的加法记号下，$2[\mathfrak p_2]+6[\mathfrak a]=0$。模 3 得到 (1)。三次域的说法由 Hasse 对应得到。其正规闭包在 $K$ 上是无分歧循环三次扩张，而 (1) 等价于 2 在一切这类扩张中分裂。[Hasse 对应见 Belabas–Bhargava–Pomerance 引理 3.1](https://www.math.u-bordeaux.fr/~kbelabas/research/BBPnew23.pdf)。

条件 (1) 对所有奇余数配对成立，包括四项的三个、五项的四个含唯一奇数的配对，且不依赖 3、7 的特殊位置。它要求指定理想类在类群模 3 中为零，并非只要求类数具有某种整除性。即使 $t>0$ 且秩上界容许表示，只要发现一个判别式为 $d$ 且 2 惰性的三次域，(1) 就能排除该配对。

## 3. 与秩三下界及共享配对联合

三项 B2 的无条件秩三下界与第 1 节合并。在奇 $d$ 情形，$2t+2\ge3$ 强制 $t\ge1$，且第 2 节还强制 $t=r_3(K)$。因此候选必须满足 **实类群有 3 部分，并且 2 的指定理想类模 3 为零**。在偶 $d$ 情形，若 $r_3(K)=1$，两个同源 Selmer 维数恰为 1、2。秩下界达到维数之和，故秩恰为 3，两个同源的 Tate–Shafarevich 核和整个 $\Sha(E)[3^\infty]$ 都为零。[B2 的秩下界](coupled_two_three_rank.md#2-差式类与三项-b2-的无条件秩三下界)。

若若干配对共享一个 $d$，并在两条二同源曲线上给出 $s$ 个独立的平方类，则 $2s\le 2t+\nu$。若还能加入独立的差式类，便有 $2s+1\le2t+\nu$。奇 $d$ 的情形可分别要求至少 $s-1$ 或 $s$ 个独立的无分歧三次字符，其对应的扩张都在 2 完全分裂。这里的字符数可以直接按指定类群商计算。[共享配对的二同源下界](coupled_two_three_rank.md#1-一个配对在两条二同源曲线上给出同一平方类)。

## 4. 最小类群情形的配对障碍

记 $S_+=\mathrm{Sel}^{\hat\phi}(E'/\mathbb Q)$。$E'[\hat\phi](\mathbb Q)=0$，故同源下降正合列与 Cassels–Tate 配对给出
$$
\dim\mathrm{Sel}^{(3)}(E/\mathbb Q)
=t+\dim\operatorname{rad}\bigl(\langle\ ,\ \rangle_{\mathrm{CT}}\text{ on }S_+\bigr).
$$
这里配对是交错的，值在 $\tfrac13\mathbb Z/\mathbb Z$。因此 $\operatorname{rank}E\le2t+\nu-\operatorname{rank}\langle\ ,\ \rangle_{\mathrm{CT}}$。特别地，**当 $t=1$ 时，三项 B2 若有解，$S_+$ 上的 Cassels–Tate 配对必须恒为零**。任何非零交错配对至少有秩 2，会把秩上界降至奇 $d$ 时的 2 或偶 $d$ 时的 1。这个判据不假设 $\Sha$ 有限。对偶 $d$，后续证明差式点已经强制配对恒零。对通过理想类检验的奇 $d$，显式 Kummer 基把待定计算缩减为一个条目。[配对与显式基](primary_reflection_b2.md#5-对偶-selmer-基与配对的作用范围) · [van Beek–Fisher 的式 (2) 与精确列](https://www.dpmms.cam.ac.uk/~taf1000/papers/ctp-3isog.pdf)。

## 5. 处处局部可解的精确见证

取
$$
D=1002154393=157^2\cdot109\cdot373,\qquad d=40657=109\cdot373.
$$
对应实二次域的类群为 $\mathbb Z/6\mathbb Z$。多项式
$$
X^3-X^2-24X-17
$$
的判别式为 $40657$，模 2 为不可约三次式，故定义一个判别式为 $d$ 的三次域且 2 惰性。由 (1)，$D$ 没有两个非零有理六次幂的表示。这个否定只用到三次多项式的判别式、模 2 不可约性和理想关系，不需假定任何未核验的类群计算。[PARI/GP 证书](../computation/verify_dyadic_class_selmer.gp)。

此 $D$ 处处局部可解。有限检验和素因子处的验证由 Python 执行，其余素数沿用[完备化判据及 Hasse–Weil 界](cubic_rank_bounds.md#可复算的秩一参数)。已有含附加行的二同源矩阵保留非平凡类 $373$，而 $M_D,M_{4D},M_{D^3}$ 均有精确秩 2，三个秩下界也未排除它。旧 Eisenstein 筛已排除同一个参数。[Python 证书](../computation/verify_dyadic_class_selmer.py)。

**三项 B2 的独立类域证书。** 对先前的处处局部射线 $(F,A)=(741817,734041)$，有 $F^6-A^6=6^6d$，$d=218833131941326278169617903913$。三次多项式
$$
X^3-X^2-37792041072004X-46497477599854655707
$$
模 2 不可约，并且判别式为奇数，其定义域的判别式恰为 $d$。因此实二次类数已经被 3 整除，但 2 的上方理想类不在 $3\mathrm{Cl}(K)$ 中，直接排除有理两项表示。这给出了独立于[该射线原有秩 2 排除证书](coupled_two_three_rank.md#6-精确证书)的类群证书。多项式的寻找使用了候选类群，验证只依赖确切的域判别式和 2 的分解。[PARI/GP 证书](../computation/verify_dyadic_class_selmer.gp)。

对真实配对 $(5,6)$，$d=62281$，类群是 $\mathbb Z/12\mathbb Z$，2 上方的理想类非平凡，但在类群模 3 为零。两个三同源 Selmer 维数为 1、3，椭圆曲线秩恰为 4。这验证了条件 (1) 使用的是模 3 的理想类，同时说明奇参数族的秩上界 $2t+2$ 可以取等号。[PARI/GP 证书](../computation/verify_dyadic_class_selmer.gp)。
