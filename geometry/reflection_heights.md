# 反射参数能缩小多少

本页**以 OpenAI Math 第 383 组两份预印本的相应定理成立为前提**，给出一个覆盖全部本原五项解的高度限制，以及一个带例外集的更强限制。引用的是 2026 年 12 月 11 日版本的论文陈述。未在这里复查其全部证明或形式化。[仓库说明](https://github.com/openai/math/blob/main/README.md)和[形式化范围](https://github.com/openai/math/blob/main/lean/docs/383.md)也应一并参看。独立的[二下降及四次幂条件](reflection_selmer.md)不使用本页。

## 1. 归一化参数与差的分母

对本原五项解选 $42\mid e$，把其它四个带符号底数记为 $u,v,w,z$，令

$$
g=\gcd(F,e,u+v,w+z),\qquad
(F_0,e_0,a,b)=\frac1g(F,e,u+v,w+z),\qquad
H=\max(F_0,e_0,|a|,|b|).
$$

$F$ 与 42 互素，$g$ 也是。$x=(u-v)/g,\ y=(w-z)/g$ 的最小公分母为 $g$。若奇素数同时整除 $g,u-v,w-z$，则整除所有原坐标。故平面点 $[u-v:w-z:g]$ 本原。每个 $p\mid g$ 处两差都是单位，由六次式最高次项可知其比的六次幂为 $-1\bmod p$。特别地 $p\equiv1\bmod4$。

**所有这些平面六次曲线都几何光滑。** 取 $n=32(F_0^6-e_0^6)$，将 $G(a,x^2)+G(b,y^2)=n$ 齐次化。无穷远截面为 $x^6+y^6=0$，有六个不同点。仿射奇点要求 $n$ 是两侧临界值之和，单侧临界值如下。

$$
a^6,\quad (176+80\sqrt5)a^6,\quad (176-80\sqrt5)a^6
$$

另一侧将 $a$ 换为 $b$。一奇一偶使 $a^6\ne b^6$。因而两个非零无理部分不能抵消。无理部分本身为零时对应的对和为零，其临界值也是普通的零。故临界值之和若有理，只可能是 $a^6+b^6$，为奇数，与 $32\mid n$ 矛盾。光滑平面曲线由 Bézout 定理几何不可约，亏格为 10。

## 2. 全部解的分母至多按参数高度的固定次幂增长

使用 [The abc conjecture，定理 C](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L212-L241) 的带标记曲线高度不等式。取基域 $\mathbb Q$，平面次数 6，一条定义方程，标记为六个无穷远点。标记高度都是零，方程系数高度至多 $6\log H+O(1)$。标记接触素数恰为 $p\mid g$。确实，接触必有末坐标为零，反向在这些素数处 $x^6+y^6$ 的六个不同根正是六个标记的约化。

于是任取固定 $0<\eta<3$，

$$
(4-\eta)\log\max(|u-v|,|w-z|,g)
\le\log\operatorname{rad}(g)+O_\eta(1+\log H).
$$

因为 $\operatorname{rad}(g)\le g$，存在绝对常数 $C,\kappa>0$ 使

$$
g\le C H^\kappa,\qquad F\le C H^{1+\kappa}.
$$

这里的常数对所有上述解、配对及变号相同。此推论排除了靠固定低高度参数、任意增加分母来产生无穷多本原解的方案，并统一限制了参数高度随 $F$ 变化时的压缩程度。没有计算可用的数值常数。

## 3. 例外集外，公因子小于任意固定正次幂

这个结果不要求 $42\mid e$。令 $X$ 为 $\mathbb P^5$ 中的原五项六次超曲面。由伴随公式 $K_X=0$。四个线性式 $F,e,u+v,w+z$ 的共同零点在一条射影直线上，代回得到 $2u^6+2w^6=0$，故在 $X$ 上是六个不同的几何点，均无理。沿这六点同时爆破得 $\pi:Y\to X$，以 $E$ 记例外除子之和，$L=\pi^*\mathcal O_X(1)$。$X$ 维数为 4，因此

$$
K_Y=3E,\qquad L-E=\phi^*\mathcal O_{\mathbb P^3}(1),
$$

其中 $\phi$ 正是由四个线性式给出的态射。第二个等式来自这四个式子生成中心理想，爆破后除去一个公共例外因子。对本原解的唯一提升 $\widetilde P$，用自然高度有

$$
h_E(\widetilde P)=\log F-\log H+O(1)=\log g+O(1),
$$

因为 $F/g\le H\le2F/g$。

用 [Vojta’s conjecture and strong Bombieri–Lang，定理 A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L266)，取 $Y$、空边界、次数界 1、大线丛 $L$ 和误差参数 $3\delta$，$\delta>0$ 为有理数。判别式项和截断计数均为零。于是除某个可计算真闭集外，

$$
g\ll_\delta F^\delta.
$$

爆破映射为真态射，其真闭子集的像维数小于 4。选项、配对及符号只有有限种，取所有例外集的像的并仍是真闭集。因而例外集外可同时约束所有这样的公因子。这里没有给出该集合的方程，更没有排除全部有理解都落入其中的可能性。

最后，若固定一条第 1 节的曲线，单独用同一定理 A，取空边界、超平面线丛和误差参数 1。曲线上 $K_C=3\mathcal O_C(1)$，故例外集外高度有效有界，真闭例外集只含有限个可求的点。这给出原则上的逐纤维判定办法。与第 2 节的统一增长率一样，尚无实用的搜索终点。[整数对和的最后六组](reflection_joint.md)另由有限证书排除。

## 4. 所有对和、对差与底数的联合根基

继续以[第 383 组预印本的定理 A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L266)为前提。这里允许任意 $F$ 和任意五个正底数 $u_1,\ldots,u_5$，记

$$
\mathcal L=\{F,u_1,\ldots,u_5\}\ \cup\
\{u_i+u_j,u_i-u_j:1\le i<j\le5\}.
$$

对任意有理 $\epsilon>0$，除 $X$ 的某个可计算真闭集外，每个本原正整数解都满足

$$
\operatorname{rad}\left(F\prod_i u_i\prod_{i<j}|u_i^2-u_j^2|\right)
\gg_\epsilon F^{26-\epsilon}.
$$

这里 $\operatorname{rad}$ 是所有不同素因子的乘积。该界同时限制任意分对、任意变号时的重复素因子。取等底数等落在边界上的情形均包含于例外集。本节没有计算出这个集合，也未证明有解落在集合之外。

**先选任意两个不同的式子 $L_i,L_j$。** 在原六次超曲面 $X$ 上，相应两个超平面截面均光滑且横截。事实上，令其中一个或两个线性式为零，只涉及置零某个坐标，或在左侧识别两个坐标直到符号。两个相反符号的条件同时出现会将相应两个坐标均置零。这些线性式两两不成比例。限制后的方程仍是非退化对角六次式，因为同一自由变量的左侧贡献相加，右端 $F$ 从未与左侧坐标相等同。因此一个或两个方程切出的截面都光滑且维数正确。

令边界为这两个截面的并，取 $A=\mathcal O_X(1)$、次数界 1。由 $K_X=0$，左侧高度为 $2\log F+O(1)$。记 $n_i=|L_i|$。由于输入本原，截断计数至多为 $\log\operatorname{rad}(n_i n_j)+O(1)$。取所有 325 对例外集的并，仍是真闭集。于其外，任给定有理 $\delta>0$ 有

$$
\operatorname{rad}(n_i n_j)\gg_\delta F^{2-\delta},\qquad
n_i\gg_\delta F^{1-\delta},\qquad
\frac{n_i n_j}{\operatorname{rad}(n_i n_j)}\ll_\delta F^\delta,
$$

其中用到了每项至多为 $2F$。

**合成时只计一次每个素数。** 若 $p$ 出现在 $s\ge1$ 个式子中，正赋值为 $e_1,\ldots,e_s$，则 325 个重复因子比值的乘积中 $p$ 的指数为

$$
25\sum_{i=1}^s(e_i-1)+\binom{s}{2}\ \ge\ \sum_{i=1}^s e_i-1.
$$

故 $\prod n_i/\operatorname{rad}(\prod n_i)\ll_\delta F^{325\delta}$。取 $\delta=\epsilon/351$ 即得结论。直接把 26 个截面当作一个正规交叉边界并不可行，例如 $u_1,u_2,u_1-u_2$ 的共同零集只有余维 2。

尤其对任何两个不同式子，$\gcd(n_i,n_j)\ll_\delta F^\delta$。所以把任一对和、对差或底数除以 $F$ 后，既约分母至少为 $\gg_\delta F^{1-\delta}$。对固定 $F:e$ 的整族，这个论证允许整族落入例外集，无法替代固定比例上的计算。
