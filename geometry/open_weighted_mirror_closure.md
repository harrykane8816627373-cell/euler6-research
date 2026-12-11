# 用类数上界和镜像三次虚单位关闭最后两条拼接

2026-12-11。$(18719,37044)$ 与 $(28640,49221)$ 都已无条件全高度排除。本批新构造的 13 条勾股拼接全部结案。五项正整数反例仍未找到。[完整证书](../computation/data/inverse_weighted_final_closure.json) · [定向圆锥起点](../computation/data/inverse_weighted_open_norm_seeds.json) · [本批构造](inverse_weighted_kummer_construction.md)

## 类数证书排除指数含 3

令 $F=\mathbb Q(\sqrt{-M})$、$F^+=\mathbb Q(\sqrt{3M})$。两条权数均有 $M=2P$ 且 $P$ 为素数，$D_F=-4M$。先在 $F$ 的理想类群中构造一个循环子群。用约化理想乘方验证其生成元的阶 $H$，并对每个素因子 $q\mid H$ 验证第 $H/q$ 次幂为非主理想。后一验证给出范数 $1<N<M$ 的本原整理想。若它为主理想，生成元 $a+b\sqrt{-M}$ 要么满足 $b=0$ 并给出非本原理想，要么范数至少为 $M$。

| 参数 | 精确子群阶 $H$ | 素数筛上限 | $h_F/H$ 的严格上界 |
| --- | ---: | ---: | ---: |
| $(18719,37044)$ | 929,275,783,912 | $10^8$ | $2.754$ |
| $(28640,49221)$ | 1,650,959,888,691,896 | $10^9$ | $2.987$ |

$H$ 与 3 互素，指数只能为 1 或 2，所以 $r_3(F)=0$。Scholz 反射给出 $r_3(F^+)=0$。两域均无无分歧循环三次扩张。本证书对两个可能指数均成立。[Scholz 反射的 Kummer 证明](https://warwick.ac.uk/fac/sci/maths/people/staff/josephharrison/ellenberg__venkatesh_notes.pdf)

### 类数上界的计算

设 $D=4M$，$\chi$ 是判别式 $-D$ 的奇本原二次特征。记

$$
A(s)=\tfrac12\bigl(\log(D/\pi)+\psi((s+1)/2)\bigr),\qquad
S(s)=\sum_\rho\operatorname{Re}(s-\rho)^{-1}.
$$

完成 L 函数的对数导数给出 $L'/L(s)=S(s)-A(s)$。取 $s_0=13/8$。在 $1<s\le 33/32$，对称零点 $\beta+i\gamma,1-\beta+i\gamma$ 的贡献为

$$
\frac{2t v}{v^2+4b^2u},\qquad t=s-\tfrac12,\quad b=|\beta-\tfrac12|,\quad u=\gamma^2,\quad v=t^2-b^2+u.
$$

在 $s_0$ 相应量记作 $V=(9/8)^2-b^2+u$。有 $v\ge u$、$V\ge u+1$，所以 $vV\ge4b^2u$，从而 $v/(v^2+4b^2u)\ge V/(V^2+4b^2u)$。逐对相加得到 $S(s)\ge \frac49 S(s_0)$。只使用了零点的函数方程对称和 $0\le\beta\le1$。[对数导数公式](https://openmaths.org/courses/NT-DIR-NT-DIR-07.html)

再用 $A(s)\le\frac12\log D$、$A(s_0)>\frac12\log D-9/8$，以及

$$
\frac{L'}{L}(s_0)\ge-\sum_{n\ge2}\frac{\log n}{n^{13/8}}>-3.
$$

最后一个界由单调积分加首项得出。于是

$$
-\frac{L'}{L}(s)<\frac5{18}\log D+\frac{11}{6},\qquad
L(1)<e^{((5/18)\log D+11/6)/32}L(33/32).
$$

对 $s=33/32$，逐素数比较 Euler 因子得到

$$
L(s)\le\zeta(s)\prod_{p\le B}\frac{1-p^{-s}}{1-\chi(p)p^{-s}},\qquad \zeta(s)<33.
$$

程序用整数开方上界 $p^{1/32}$，向上舍入累积乘积。分裂素数因子恰为 1。其余因子随 $p^{-s}$ 递减，故用 $p^{-s}$ 的下界。Python 再验证指数常数的有理 Taylor 上界与 $h_F=\sqrt D L(1)/\pi$ 给出的严格指数上界。[二次类数公式](https://openmaths.org/courses/NT-DIR-NT-DIR-06.html)

## 全部定向三次提升

对每个保存的起点 $(C,S,Z)$，验证

$$
(C+S\sqrt{-M})=\mathfrak A I^2,\qquad I=(Z,C+S\sqrt{-M}),
$$

其中 $\mathfrak A$ 的素理想选择由定向位指定。两个虚二次类群的三次幂映射均为双射。$M=2P$ 时，判别式恰有两个素因子。Gauss 属理论给出二挠群阶为 2，由范数为 2 的分歧理想代表。该理想若为主理想，就存在范数为 2 的元素，与范数式矛盾。因此每个朝向恰有两个六次根类。程序在每类上精确核验 $J^3=(\lambda)I$ 及 $\mathfrak A J^6=(\gamma)$。

| 参数 | 朝向数 | 六次根代表 | 带符号范数配对 | 双侧筛后 |
| --- | ---: | ---: | ---: | ---: |
| $(18719,37044)$ | 128 | 256 | 8,192 | 8 |
| $(28640,49221)$ | 256 | 512 | 16,384 | 0 |

所以 $(28640,49221)$ 由完整双侧范数筛全高度结案。$(18719,37044)$ 剩一对互为共轭的朝向。实镜像域另外核验了 31、43、109、733 上的指定素理想类三次可除。验证器检查紧凑元素乘积的理想估值模 3，目标在指定素理想处为 2，其余均为零。这证明指定素理想的八次幂乘某个理想立方为主理想。[紧凑主理想生成元](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html#bnfisprincipal)

## 模 31 和 79 关闭最后一对朝向

对加权六次曲线的本原正整数解，令 $r^2=3M$ 及

$$
\alpha=9K z^3+3r s^3,\qquad N\alpha=(3c^2)^3.
$$

在 $F^+$ 中，惰性或分歧素数的估值由范数立方强制为 3 的倍数。对分裂素数 $p\nmid6M$，若两支同时整除 $\alpha$，相加、相减得到 $p\mid s$ 和 $p\mid Kz$。当 $p\nmid K$，六次式迫使 $p$ 同时整除 $c,s,z$。当 $p\mid K$，$p\mid c,s$ 且 $p\nmid z$ 与 $v_p(3K^2)=2$ 或 4 矛盾。因此每个分裂素数至多一支贡献估值，范数立方再次强制 3 整除。综上 $(\alpha)$ 是理想立方。

$F^+$ 的 3 秩为零，所以三次虚单位模立方的一维空间由任一个非立方虚单位生成。程序核验一个紧凑乘积 $\varepsilon$ 的所有理想估值模 3 均为零。其在模 31 的三次特征为 5，从而 $\varepsilon$ 确实不是立方。若有原解，只能有同一个全局指数 $e\in\{0,1,2\}$ 使 $[\alpha]=[\varepsilon]^e$。两处分裂素数的完整射影像如下。

| 素数 | $r$ 的模根 | 原射影点数 | $\varepsilon$ 的三次特征 | $\alpha$ 的三次特征像 | 允许的 $e$ |
| ---: | ---: | ---: | ---: | --- | --- |
| 31 | 3 | 36 | 5 | $\{1\}$ | $\{0\}$ |
| 79 | 25 | 72 | 23 | $\{23,55\}$ | $\{1,2\}$ |

若选定嵌入下 $\alpha$ 归约为零，则用另一嵌入的单位读数取逆，因为范数是立方。两个射影枚举图独立复核相同有限像，覆盖合法分母与归约极点。指数集合无交集，故 $(18719,37044)$ 全高度排除。这一步也可理解为在第一直接椭圆商上读取三同源下降类。[三同源下降映射](https://arxiv.org/abs/0903.4963)

第一直接商的二下降初始化以 3.0 GB 栈复试，第二直接商的秩计算以 3.2 GB 栈复试，两者均栈溢出。两条拼接的闭合分别由镜像三次类矛盾与完整双侧范数筛给出。

## 复算

~~~sh
g++ -O3 -std=c++20 -Wall -Wextra computation/bound_quadratic_euler_product.cpp -lgmpxx -lgmp -o quadratic-euler-upper
python computation/certify_open_weighted_joins.py --gp gp --euler-exe ./quadratic-euler-upper --verify computation/data/inverse_weighted_final_closure.json
~~~

验证器从保存的理想生成元复核阶，从保存的紧凑乘积复核理想估值和有限像，并重跑两次整数 Euler 乘积、全部 768 个六次根代表及 24,576 个带符号范数配对。用 --out 代替 --verify 可重建整份证书。
