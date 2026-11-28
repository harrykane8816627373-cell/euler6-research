# 开簇上的代数 Brauer 群与坐标 Kummer 下降

记 $X=X_5$、$B=\bigcup_{i=1}^6(X_i=0)$、$U=X\setminus B$。置 $t_i=X_i/X_6$，于是 $U$ 是五维环面中 $\sum t_i^6=1$ 的闭子簇。以下使用以 $t_1,\ldots,t_5$ 均为单位的整模型定义受限直积 $U(\mathbb A_{\mathbb Q})$。即使所有逐处点均非零，也须额外验证几乎处处的单位条件。

## 1. 射影闭包、对称性和边界（已证明）

每个坐标边界分量都是光滑几何整的超曲面，横截相交：任意非空坐标交的限制方程仍为光滑对角形式，其 Jacobian 检验保证横截。各分量的类均为 $H=\mathcal O_X(1)$，故 $K_X+B=6H$ 为 ample，开簇为对数一般型。这个几何性质本身不判定 $U(\mathbb Q)$ 是否为空。

Grothendieck–Lefschetz 给 $\operatorname{Pic}(X_{\bar{\mathbb Q}})=\mathbb Z H$，超平面 Lefschetz 给 $\pi_1^{\mathrm{et}}(X_{\bar{\mathbb Q}})=1$。对射影 $X$，弱 Lefschetz 在 $H^2(-,\mu_n)$ 的同构与 Kummer 正合列给 $\operatorname{Br}(X_{\bar{\mathbb Q}})=0$。由 Hochschild–Serre 和 $H^1(\mathbb Q,\mathbb Z)=0$，再用边界有理点保证常值类注入，得 $\operatorname{Br}(X)=\operatorname{Br}(\mathbb Q)$。任意有限 étale 覆盖几何上平凡，下降也只有来自基域的扭转。这里的论证见 [Poonen–Voloch 附录 A](https://math.berkeley.edu/~poonen/papers/random.pdf)。

任何几何自同构保存 $H$，由完全线性系延拓到 $\mathbb P^5$ 的射影线性变换。对角多项式的 Hessian 行列式为 $\prod_i X_i^4$ 的非零倍数。线性坐标变换和方程的整体倍乘保持 Hessian 的零集合，所以自同构必须置换六个坐标超平面。换到全正 Fermat 模型后，几何群为 $\mu_6^5\rtimes S_6$。在原有理模型中，系数符号的多重数为 $5,1$，有理对角缩放的六次幂为正，故第六坐标固定，其余坐标可置换、变号，有理群为 $\mu_2^5\rtimes S_5$。逐坐标六次幂把 $U$ 有限 étale 地映到 $\sum z_i=1,\ z_i\ne0$ 的四维开超平面。

## 2. 全部代数 Brauer 类来自坐标（已证明）

除子定位序列在 $\bar{\mathbb Q}$ 上为
$$
0\to \bar{\mathbb Q}[U]^\times/\bar{\mathbb Q}^\times
 \to \bigoplus_{i=1}^6\mathbb Z B_i
 \xrightarrow{\ (n_i)\mapsto\sum n_i\ } \operatorname{Pic}(X_{\bar{\mathbb Q}})\to
\operatorname{Pic}(U_{\bar{\mathbb Q}})\to0 .
$$
故 $\operatorname{Pic}(U_{\bar{\mathbb Q}})=0$，且五个 $t_i$ 的除子为 $B_i-B_6$，给出 Galois 模分解 $\bar{\mathbb Q}[U]^\times=\bar{\mathbb Q}^\times\oplus\mathbb Z^5$。Hochschild–Serre 中，$\operatorname{Br}_1(U)$ 即全次数 2 的过滤部分 $(2,0)$，因为 $(1,1)$ 项为零，且没有来自 $(0,1)$ 的微分。由 $H^2(\mathbb Q,\mathbb Z)\cong H^1(\mathbb Q,\mathbb Q/\mathbb Z)$ 得
$$
\operatorname{Br}_1(U)/\operatorname{Br}(\mathbb Q)
\ \cong\ \bigoplus_{i=1}^5 H^1(\mathbb Q,\mathbb Q/\mathbb Z).
$$
每个坐标的对应类是循环代数 $(\chi,t_i)$。例如用平凡 Galois 模的短正合列 $\mathbb Z\to\mathbb Q\to\mathbb Q/\mathbb Z$ 把 $\chi$ 变为 2-余循环，再沿 $1\mapsto t_i$ 取像，得到循环代数的同一类。这里 $\operatorname{Br}_1$ 是限制到几何簇后为零的部分。以下等价不需要计算可能存在的超越类。

## 3. 两个完整障碍恰好检出有理点（已证明）

设 $P=(P_v)\in U(\mathbb A)$ 对所有代数 Brauer 类正交。对每个 $i$，$(t_i(P_v))_v$ 是 idele。循环代数的局部不变量等于对应角色评价在局部 Artin 像上的值，故对所有 $\chi$ 正交意味着该 idele 的全局 Artin 像为 1。对 $\mathbb Q$，全局 Artin 映射的核为 $\mathbb Q^\times\mathbb R_{>0}$。也可显式验证：用唯一的带符号有理数消去全部有限赋值和实符号，剩下有限处单位组成 $\widehat{\mathbb Z}^{\,\times}$，其在所有分圆域上的 Artin 像由模 $n$ 的单位值（或其逆）给出。所有角色消失迫使单位组元为 1。因此对每个 $i$，存在一个 $q_i\in\mathbb Q^\times$ 使所有有限处都有 $t_i(P_p)=q_i$，且实数符号一致。在任一有限处代入即得 $\sum q_i^6=1$ 于 $\mathbb Q$ 成立。逆向由有理点的对角像和互反律得到。参见 [Conrad，Artin reciprocity 的有理数情形](https://math.stanford.edu/~conrad/papers/mainthm.pdf)。

完整坐标 Kummer 下降有一个独立的初等证明。对每个偶数 $m\ge2$，要求 $P$ 提升到
$$
 t_i=c_i z_i^m,\qquad c_i\in\mathbb Q^\times
$$
的某个扭转的 adelic 点。令 $q_i=\operatorname{sgn}(t_i(P_\infty))\prod_p p^{v_p(t_i(P_p))}$。每个扭转的 $c_i/q_i$ 为正有理数，且各有限素数赋值均可被 $m$ 整除，所以它是有理 $m$ 次幂。因此 $t_i(P_p)/q_i$ 是 $\mathbb Q_p$ 中的 $m$ 次幂。对所有偶数 $m$ 取交得 1：对任意 $n$，可取 $m$ 为 $(\mathbb Z/p^n)^\times$ 的指数的偶倍数，而一个单位的 $m$ 次根也为单位。故 $P$ 的各有限坐标来自同一个 $q\in U(\mathbb Q)$。有理点可取自身作为扭转常数。由包含关系，
$$
U(\mathbb Q)\ne\varnothing\ \Longleftrightarrow\
U(\mathbb A)^{\operatorname{Br}_1(U)}\ne\varnothing\
\Longleftrightarrow U(\mathbb A)^{\operatorname{Br}(U)}\ne\varnothing\
\Longleftrightarrow U(\mathbb A)^{\mathrm{et,Br}}\ne\varnothing .
$$
同样等价于通过全部坐标 Kummer 覆盖。最后一个集合用通常的有限 étale 扭转加 Brauer–Manin 定义，含所有有理点；上文已经用代数部分推出必要性。

## 4. 有限测试的局限与整点（已证明）

对任意有限组坐标根次数，取公倍数 $m$，使用平凡扭转 $\sum z_i^{6m}=1,\ z_i\ne0$。它有实点。对任何有限 $p$，令 $z_i=p^n$（$i>1$）并取 $n$ 足够大，从 $z_1=1$ 用 Hensel 解出 $z_1$。对几乎所有 $p$，在模 $p$ 的光滑几何整 Fermat 超曲面上应用 Lang–Weil，剔除坐标截面后仍有点（主项为 $p^4$，边界是固定次数的低维簇）。在单位坐标处 Hensel 提升，得到一个真正的 adelic 点。故每个有限组坐标 Kummer 测试都有幸存者。若 $m$ 还是有限组代数 Brauer 类对应角色阶数的公倍数，$t_i=z_i^m$ 使这些循环代数逐处不变量均为零。所以任何有限组代数 Brauer 类都有幸存的 adelic 点。在这里不能用紧致性由有限有交推出无限有交。见 [Lang–Weil 原论文](https://doi.org/10.2307/2372655)。

清分母得到的本原整数坐标可以模某些素数落在 $B$ 上。若要求为上述开整模型的 $\mathbb Z$-点，则每个 $t_i\in\mathbb Z^\times$；五项方程在该模型根本无 $\mathbb Z$-点，因为左端为 5。对每个有理点可以找到某个有限 $S$，使它成为 $\mathbb Z[S^{-1}]$-点，但 $S$ 依赖于点。固定 $S$ 的整点障碍和完整的有理点问题因此有不同输入。上述完整障碍等价是结构性结果，没有给出一个有限检验来排除 $U(\mathbb Q)$。
