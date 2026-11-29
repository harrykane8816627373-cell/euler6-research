# 三同源的类群秩上界与 B2 的无分歧三次扩张

记 $M_c:Y^2=X^3+c$，$\operatorname{sf}(n)$ 为正整数 $n$ 的无平方因子部分。对无平方因子整数 $d>1$，置 $K_+=\mathbb Q(\sqrt d)$、$K_-=\mathbb Q(\sqrt{-3d})$，记 $r_\pm=\dim_{\mathbb F_3}\mathrm{Cl}(K_\pm)/3\mathrm{Cl}(K_\pm)$。

## 1. 适用于所有平方类的秩上界

**定理。** 对每个无平方因子整数 $d>1$，有
$$
\operatorname{rank}M_{d^3}(\mathbb Q)
\le r_++r_-+1+\mathbf1_{d\equiv1\bmod4}.
$$
右端也是互为对偶的两个三同源 Selmer 群的维数和的上界。

**证明。** 取标准三同源 $\phi:M_{d^3}\to M_{-27d^3}$，其对偶为 $\hat\phi$。两条曲线的有理三同源核均平凡，分别因为 $d^3$ 和 $-27d^3$ 非平方。设 $\mathcal S_+=\mathrm{Sel}^{\hat\phi}(M_{-27d^3}/\mathbb Q)$、$\mathcal S_-=\mathrm{Sel}^{\phi}(M_{d^3}/\mathbb Q)$。标准三同源下降把它们分别嵌入 $K_+^\times/K_+^{\times3}$ 与 $K_-^\times/K_-^{\times3}$ 的范数为立方的子群。在各局部域，属于 Selmer 群的类由对应模型 $M_c$ 上的 $Y+\sqrt c$ 表示，无穷远给单位类。若 $c$ 在局部域为平方，$X=0$ 的例外点由同态延拓处理。局部同源像为开子群，亦可在考察赋值时用邻近的 $X\ne0$ 点。由两个全局 Kummer 商和 $\hat\phi\phi=[3]$，曲线的秩恰等于两个有理点像的维数和。[Cohen–Pazuki 命题 1.4、命题 2.2 及第 4 节](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)。

对于任一曲线的二次域，若 $p$ 不分裂，范数条件即给出其上方唯一赋值被 3 整除。对分裂的奇素数，只需在 $\mathbb Q_p$ 上选用 $p\nmid c$ 的同构模型。对 $M_{d^3}$，分裂的奇素数必有 $p\nmid d$。对 $M_{-27d^3}$，若 $3\nmid d$，则 3 分歧，且任何 $p\mid d$ 分歧。若 $d=3e$，把 $-27d^3$ 除以 $3^6$ 得到 $-e^3$，任何分裂的奇素数都不整除这个常数。这个坐标缩放只给 Kummer 代表元乘一个立方。

现在设 $p$ 为分裂的奇素数且 $c$ 是单位。若 $v_p(X)<0$，则 $v_p(Y)=3v_p(X)/2\in3\mathbb Z$，所以 $Y\pm\sqrt c$ 都有该赋值。其余情况下 $Y$ 整，且 $Y+\sqrt c$、$Y-\sqrt c$ 的差为单位。两者赋值分别为 0 与 $3v_p(X)$，或都为 0。这包括 $p=3$ 的分裂情形。

因此唯一可能有非零模 3 赋值的是分裂的 2。每个分裂的 2 通过范数条件至多给一维。若 $d$ 为偶数，两个域的 2 都分歧。若 $d$ 为奇数，则可在模 8 用 $d,-3d$ 判别 2 的分解，即使 $3\mid d$，去掉平方因子 9 也不改变模 8 类。当 $d\equiv1\bmod8$ 时，只有 $K_+$ 的 2 分裂。当 $d\equiv5\bmod8$ 时，只有 $K_-$ 的 2 分裂。当 $d\equiv3,7\bmod8$ 时，两处皆分歧。

对二次域 $K$，记 $V_3(K)$ 为 $K^\times/K^{\times3}$ 中全部有限素理想赋值被 3 整除的类，即三次虚单位。若 $(\alpha)=\mathfrak b^3$，送 $[\alpha]$ 到 $[\mathfrak b]$ 给出满射 $V_3(K)\to\mathrm{Cl}(K)[3]$，核为单位模立方。故 $\dim V_3(K_+)=1+r_+$、$\dim V_3(K_-)=r_-$。后一个等式使用 $K_-\ne\mathbb Q(\sqrt{-3})$，包括单位阶为 4 的 $d=3$ 情形。将两个 Selmer 群映到分裂的 2 的模 3 赋值，合计像至多为 $\mathbf1_{d\equiv1\bmod4}$，核包含在相应的虚单位空间中，得到定理。

Scholz 反射给出 $r_+\le r_-\le r_++1$。例如，若 $r_-=0$，则秩至多为 2，且当 $d\not\equiv1\bmod4$ 时至多为 1。[Scholz 原文](https://www.digizeitschriften.de/download/pdf/243919689_0166/log20.pdf) · [Cohen–Thorne §2](https://arxiv.org/pdf/1301.3563)。

对 $3\nmid d$ 且 $d$ 为偶数或 $d\equiv1\bmod8$ 的情形，后续由[有限处的三同源像](dyadic_class_selmer.md)直接得到两个 Selmer 群的精确维数。

**配对应用。** 若 $D=u^6+v^6$ 为奇整数且 $u,v\in\mathbb Q^\times$，则 $d=\operatorname{sf}(D)\equiv1\bmod8$。事实上，归一化为一奇一偶的互素整数对后，其和在模 8 为 1，奇平方因子不影响这个类。$M_{D^3}\simeq M_{d^3}$。若 $r_-=0$，由[配对秩下界](mordell_pair_rank.md)得秩恰为 2。此时 $\dim\mathcal S_+=2$、$\dim\mathcal S_-=0$，两个 Selmer 群都由有理点实现，因此 $\Sha(M_{-27d^3})[\hat\phi]=\Sha(M_{d^3})[\phi]=0$。此结论只涉及指定的同源核。它适用于四项和五项中含唯一奇数的每一对。

## 2. 由差式直接得到 B2 的三次类

**定理。** 设 $F>A>0$ 为互素奇整数，$7\mid A$，且 $R_0=F^6-A^6$ 满足 $v_3(R_0)\ge6$。取 $d=\operatorname{sf}(R_0)$。两条 7 上方的素理想在 $K_-$ 中的类均非零于 $\mathrm{Cl}(K_-)/3\mathrm{Cl}(K_-)$。特别地，$r_-\ge1$。

**证明。** $R_0$ 非平方，否则 $(F^2/A^2,\sqrt{R_0}/A^3)$ 是 $M_{-1}$ 上横坐标大于 1 的有理点。$M_{-1}(\mathbb Q)=\{O,(1,0)\}$，见[秩零和挠群证书](../computation/verify_scholz_mordell_bound.gp)。置 $\zeta=F^3+\sqrt{R_0}\in K_+$，则 $N\zeta=A^6$。对每个 $p\mid A$，$p$ 为奇素数，$R_0\equiv F^6\bmod p$，所以 $p$ 分裂，且共轭的两个因子至多有一个在指定分量有正赋值。由范数得所有有限赋值都被 6 整除，因此 $[\zeta]\in V_3(K_+)$。

由互素性和 $3\mid R_0$ 可知 $F,A$ 都是 3-单位。在每个 3 上方的完备化中，以 $v(3)=1$ 归一，$\zeta/F^3=1+\sqrt{R_0}/F^3$ 与 1 的差赋值至少 3。对 $T^3-\zeta/F^3$ 在 $T=1$ 用 Hensel 引理，则 $\zeta$ 为局部立方。在 7 上方，取 $\sqrt{R_0}\equiv F^3\bmod7$ 的分量。此时 $\zeta\equiv2F^3\bmod7$ 为非立方单位，因 $\mathbb F_7^\times$ 中的立方为 $\pm1$。共轭分量的立方类互逆，故也非立方。

下面的构造同样适用于后文的和式类。设 $\alpha$ 是 $K_+$ 中的三次虚单位，在所有 3 上方完备化中为立方，且其全局类非零。取 $L=K_+(\omega)$，$\omega$ 为本原三次单位根，令 $N=L(t)$、$t^3=\alpha$。扩张 $L/K_+$ 为二次，范数保证模立方类的限制为单射，故 $N/L$ 为循环三次。对不在 3 上方的有限素理想，可把 $\alpha$ 的局部代表乘一个立方化为单位，再用 $T^3-$ 单位的判别式为单位得到无分歧性。3 上方则由局部立方性完全分裂。

写 $N_{K_+/\mathbb Q}(\alpha)=m^3$，$m\in\mathbb Q^\times$，范数为立方来自虚单位的赋值条件。$L$ 上固定 $K_-$ 的非平凡对合同时共轭 $K_+$ 和 $\omega$，故可按 $t\mapsto m/t$ 提升为对合 $\tau$。它与 $t\mapsto\omega t$ 交换。因此 $N/K_-$ 为循环六次扩张，$H_\alpha=N^{\langle\tau\rangle}$ 为循环三次扩张。由于 $N/L$ 无分歧，$N/K_-$ 的有限处分歧指数整除 2，故 $H_\alpha/K_-$ 处处无分歧。这个构造是标准 Kummer 反射在这里的直接形式。[三次域与虚单位的背景见 Cohen–Thorne §3](https://arxiv.org/pdf/1301.3563)。

对 $\alpha=\zeta$，7 在 $L$ 中完全分裂，因为 $R_0$ 与 $-3$ 都是 $\mathbb Q_7$ 平方。$\zeta$ 在 7 上方非立方，故 7 的两个素理想在 $H_\zeta/K_-$ 中均有非平凡 Frobenius。由类域论，它们在 $\mathrm{Cl}(K_-)/3\mathrm{Cl}(K_-)$ 中非零。等价地，$H_\zeta$ 是 $T^3-3A^2T-2F^3$ 在 $\mathbb Q$ 上的分裂域。其三个根为 $\omega^it+\omega^{-i}A^2/t$，且模 7 的三次式无根，判别式为 $-108R_0$。

在本原的三、四、五项 **B2** 假设解中，唯一 2、3 单位均为 $a$，且 $7\mid a$。取 $g=\gcd(f,a)$、$F=f/g$、$A=a/g$，则 $g$ 与 42 互素，$v_3(R_0)=v_3(f^6-a^6)\ge6$。这覆盖三项 B2 的全部九种相对赋值构型。它也适用于每个满足这些差式条件的归一化候选；单独测试 $3\mid h(K_-)$ 或 7 的非平凡三次 Frobenius 在这个候选集合上不会排除射线。

## 3. 三项 B2 中由和式增加的约束

对三项 B2 的假设解，记 $R=f^6-a^6=b^6+c^6=h^6n$，其中 $h=\gcd(b,c)$、$b=hr$、$c=hs$、$n=r^6+s^6$。则 $K_+=\mathbb Q(\sqrt n)$，且 $r,s$ 中恰有一个 7-单位。可以交换 $r,s$，令 $r$ 为奇数。置 $\xi_s=s^3+\sqrt n$。由[配对三次类与理想构造](pair_quadratic_fields.md)，$[\xi_s]$ 是非零三次虚单位，因为对任意奇素数 $p\mid r$，$p$ 分裂且 $N\xi_s=-r^6$，而其两局部因子不能同时有正赋值。

**第二个扩张。** 若 $21\mid s$，则 $\xi_s$ 在 3、7 的所有上方完备化都为立方。事实上，$r$ 在两处为单位，$\sqrt n/r^3$ 在每处接近 $\pm1$。在 3 处，$\xi_s/r^3$ 与 $\pm1$ 的差有至少 3 的赋值，可用 Hensel 引理。在 7 处，它的模 7 余数为 $\pm1$。因此上一节给出 $H_{\xi_s}/K_-$，且 7 在其中完全分裂。由于 7 在 $H_\zeta/K_-$ 中的 Frobenius 非平凡，两扩张不同。合成域的 Galois 群为 $(\mathbb Z/3\mathbb Z)^2$。特别地，若 $\mathfrak q\mid7$，则
$$
r_-\ge2,\qquad
3\mid\#\bigl(\mathrm{Cl}(K_-)/\langle[\mathfrak q]\rangle\bigr).
$$
由 Scholz 反射还有 $r_+\ge1$。这个新条件适用于任一归一化底数为奇数、具有较小 3-赋值且是 7-单位的情形。

**对 $r_+=0$ 的方向限制。** 若 $r_+=0$，则 $V_3(K_+)$ 只有一维，所有非零虚单位类在任意完备化有相同的立方性。下面三个比较可排除方向。

1. 若 $r,s$ 均为奇数，则双方的虚单位类用 7 的非立方 2 分离，维数至少为 2。
2. 若 $7\mid s$，则 $\xi_s$ 在 7 上方为立方，与 $\zeta$ 不同。
3. 若 $v_3(r)\ge v_3(s)$，则 $\xi_s$ 在 3 上方有非立方分量，与 $\zeta$ 不同。若严格大于，在 $\sqrt n\equiv s^3\bmod3$ 的分量有 $\xi_s/s^3\equiv2\bmod9$。若相等，互素性保证两数均为 3-单位，$3$ 在 $K_+$ 惰性，且 $t=\sqrt n/s^3$ 满足 $t^2\equiv2\bmod9$。该无分歧二次完备化的立方单位的八次幂必为 $1\bmod9$。然而 $(1+t)^8\equiv1+3t\bmod9$，故仍为非立方。

综上，**若 $r_+=0$，取 $b$ 为余项中 2-赋值较小的一个，则必须有**
$$
v_2(b)<v_2(c),\qquad v_3(b)<v_3(c),\qquad 7\mid b,\quad 7\nmid c.
$$
这里的严格条件是对同一个底数施加的。它使实二次类群可以排除赋值方向。最后剩下的这个方向在 3 和 7 给不出 $[\xi_s]$ 与 $[\zeta]$ 的独立性，仍需新的限制。

后续的[二、三同源联合障碍](coupled_two_three_rank.md)已排除 $r_+=0$ 时的最后方向。这里的三次类比较仍可在 $r_+>0$ 时用于计算 Frobenius 和进一步限制类群。

取归一化差 $R_0=F^6-A^6$。若 $r_+=0$，则上述方向要求
$$
v_2(R_0)\equiv0\pmod6,\qquad v_3(R_0)\equiv0\pmod6,\qquad
R_0/3^{v_3(R_0)}\equiv1\pmod9.
$$
因为 $g=\gcd(f,a)$ 在 2、3 都为单位，可以用 $R_0$ 直接检验。若两个余项的 2-赋值相等，则和的 2-赋值为 $1\bmod6$。若两个余项的 3-赋值相等，则除去共同 3 幂后，和为 $2\bmod9$。所以给定差式后，对两种相等情形都能使用实二次类群排除整条射线。

同一比较还能加强秩障碍。对一奇一偶的归一化对，$[\xi_r]=[r^3+\sqrt n]$ 在 2 分裂处有非零模 3 赋值，而 $[\xi_s],[\zeta]$ 都是虚单位。若不符合上面唯一剩下的方向，$[\xi_s],[\zeta]$ 独立，故三类独立，$\operatorname{rank}M_{d^3}\ge3$。这三个类都在同一条曲线的三同源 Kummer 像中。对和式见[配对曲线映射](mordell_pair_rank.md)。对差式，在 $M_{R_0^3}$ 上取 $(-R_0A^2/F^2,R_0^2/F^3)$，它的类由 $(\sqrt{R_0}/F)^3\zeta$ 表示。同构到 $M_{d^3}$ 后类不变。

## 4. 四项与五项的配对类域条件

**定理。** 设 $r,s$ 为互素正整数，$r$ 奇且 $3\mid s$，$d=\operatorname{sf}(r^6+s^6)$。则 $K_-$ 有一个由 $[\xi_s]$ 给出的无分歧循环三次扩张。7 在 $K_-$ 中分裂，且 7 的上方素理想在此扩张中完全分裂，当且仅当 $7\mid s$。

**证明。** $[\xi_s]$ 是上一节所用的非零三次虚单位。在 3 上方为立方，只用到 $3\mid s$。因此第 2 节的构造适用。在模 7，$n=r^6+s^6$ 是 1 或 2，均为非零平方，而 $-3$ 也是平方，故 7 在 $L$ 中完全分裂。若 $7\mid s$，$\xi_s\equiv\pm r^3\bmod7$。若 $7\mid r$，选取根 $\sqrt n\equiv s^3\bmod7$，则 $\xi_s\equiv2s^3\bmod7$。若两数均为 7-单位，则 $\xi_s/s^3\equiv1\pm3\bmod7$，即 4 或 5，均非立方。三种情况的局部立方性正好等价于所述的完全分裂。

因此，四项或五项的 B1、B2 中，每一个含唯一奇数的配对都要求镜像虚二次类数被 3 整除。B1 的每一对还要求 $\mathrm{Cl}(K_-)/\langle[\mathfrak q]\rangle$ 有非零 3 部分，其中 $\mathfrak q\mid7$。在 B2 中，含唯一奇数和唯一 7-单位的那一对要求 $[\mathfrak q]\ne0$ 于 $\mathrm{Cl}(K_-)/3\mathrm{Cl}(K_-)$。若两个符合定理的配对有相同的平方自由部分，其中一个的归一化 $s$ 被 7 整除而另一个不被 7 整除，就由不同的 Frobenius 得出两个独立的三次扩张，强制同一个镜像类群的 3-秩至少为 2。

例如 $D=834492457$ 为奇数，在模 9 和模 7 均为 1，且通过[已有局部、2-同源和 Eisenstein 配对筛](mordell_pair_rank.md)。其镜像虚二次类数恰为 160。任何两项有理表示的最小 2、3 赋值均为 0。归一化后由 $D$ 为奇数可取 $r$ 为奇数，而 $D\equiv1\bmod9$ 强制两底数中恰一项被 3 整除。若偶数底数 $s$ 被 3 整除，新定理排除该方向。若奇数底数 $r$ 被 3 整除，则此例还可用[已有秩障碍](mordell_pair_rank.md)排除。

## 5. 可复算证书

[PARI/GP 证书](../computation/verify_scholz_mordell_bound.gp)核验示例秩、类群、关键范数、三次域判别式以及 7 的分解。$d=65$ 的类数为 $h_+=2,h_-=4$，曲线秩恰为 2。$d=4706=\operatorname{sf}(1^6+7^6)$ 给出 $h_+=12,h_-=72$，秩恰为 3。[Python 证书](../computation/verify_scholz_mordell_bound.py)穷举所用的有限余数。

**整条射线的例子。** 取 $(F,A)=(5081,2695)$。$v_2(R_0)=v_3(R_0)=6$，且 $R_0/3^6\equiv2\bmod9$、$R_0\equiv1\bmod7$。任意非零有理两项表示的底数必有不同的 2-赋值及相等的 3-赋值。这里对有理数也适用，因为局部可以先除去底数的最小赋值；在 2 处两个单位六次幂之和的赋值恰为 1，在 3 处两个单位六次幂之和模 9 为 2。归一化余项对为一奇一偶，由上节的新秩下界推出 $\operatorname{rank}M_{d^3}\ge3$。然而 PARI/GP 的代数下降证书给出的秩上界是 2，故 $R_0$ 无任何两个非零有理六次幂的表示，对所有缩放 $(f,a)=g(F,A)$ 同样成立。既有的 [Eisenstein 射线证书](../computation/verify_eisenstein_lifts.py) 也排除这条射线。
