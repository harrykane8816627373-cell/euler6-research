# 奇倍的差平方赋值与第三倍的分块下降

本轮在可动主项的两条轨道上得到一个任意奇倍适用的赋值公式，并把第三倍化成低次整数多项式筛。搜索的对象仍是固定比例的尺度曲线，所获排除证书针对这些尺度的任意有理坐标高度。

## 1. 差平方因子直接约束指标

仍用 $p,q$ 为既约勾股腿，$T=p^2/q^2$，并取
$$
U=q^2+2p^2,\quad V=2q^2+p^2,\quad K=p^4+p^2q^2+q^4,\quad D=p^2-q^2.
$$
在整系数模型 $E:Y^2=X(X+c)(X+d)$ 中，$c=UV,\ d=-D^2,\ g=VD$，种子为 $P=(gp^2/q^2,gpK/q^3)$。取二挠点 $J=(-d,0)$。用 $X/g=a^2$ 从奇倍 $[n]P$ 或平移点 $[n]P+J$ 恢复 $a=r/s$，置 $W=s^6-r^6$。

设 $\ell>3$ 整除 $D$、$e=v_\ell(D)$，令 $n\ge3$ 为奇数且 $\varepsilon=1$ 当 $n\equiv1\bmod4$、$\varepsilon=-1$ 当 $n\equiv3\bmod4$。则
$$
v_\ell(W_{\rm 原})=e+v_\ell(n+\varepsilon),\qquad
v_\ell(W_{\rm 平移})=e+v_\ell(n-\varepsilon).
$$

证明令 $T_0=(0,0)$、$T_1=(-c,0)$，所以 $J=T_0+T_1$。把 $X_2=X([2]P)$ 写成
$$
X_2=\frac{D^2(p^2+q^2)^2}{4p^2q^2},\qquad X_2+d=\frac{D^4}{4p^2q^2}.
$$
因而 $v_\ell(X_2)=2e,\ v_\ell(Y([2]P))=3e$。点 $L=[2]P+T_0$ 的横坐标 $cd/X_2$ 约化为 $-c$，纵坐标 $-cdY([2]P)/X_2^2$ 恰有赋值 $e$。$-c$ 是模 $\ell$ 的单根，故倍点切线分子为单位，$[4]P=[2]L$ 的形式参数恰有深度 $e$。$F_0=[2]P+J=L+T_1$ 约化为无穷远，且 $[2]F_0=[4]P$，所以深度也为 $e$。

边界点 $B=P+J$ 满足 $X(B)=g,\ Y(B)=-3g\tau$。原轨道和边界的差为
$$
[n]P+\varepsilon B=[(n+\varepsilon)/2]F_0.
$$
平移轨道和另一边界的差为 $[n]P+J-\varepsilon B=[n-\varepsilon]P$，其中 $4\mid n-\varepsilon$。形式对数在这里保持赋值，所以两差的深度分别为 $h=e+v_\ell(n+\varepsilon)$、$e+v_\ell(n-\varepsilon)$。将形式点 $z$ 加到任意一个边界 $\pm B$，横坐标展开为
$$
X(\pm B+z)
=X(\pm B)+2Y(\pm B)z+(3X(\pm B)^2+2(c+d)X(\pm B)+cd)z^2+O(z^3).
$$
系数是 $\ell$ 进整数，一次项的系数与二次项的系数分别有赋值 $e$ 和至少 $e$。因此横坐标差的首项赋值恰为 $e+h$。除去 $g$ 后 $a^2-1$ 的赋值是 $h$，$a$ 是单位。$1+a^2+a^4\equiv3\bmod\ell$ 给出所述结论。形式群的基本运算也可用于整约化模型的形式邻域和椭圆整除序列。[Stange，除法多项式的显式赋值](https://doi.org/10.4153/CJM-2015-005-0)

在 $\ell\mid D$ 处，两个固定尺度系数是单位且负比值约化为 $-1$。如果 $\ell\equiv3\bmod4$，其第六次幂条件只能靠 $6\mid v_\ell(W)$ 通过。因此可在求倍点之前要求
$$
v_\ell(n\pm\varepsilon)\equiv-e\pmod6 .
$$
两种轨道各选一个符号。还可先取 $M=\prod_{\ell\mid D,\ \ell\equiv3\bmod4,\ \ell>3}\ell^{(-e\bmod6)}$。必要条件是 $M\mid n\pm\varepsilon$，若 $M>n_{\max}+1$ 可略去整个指标窗口。一个指数为 1 的素因子 $\ell\ge7$ 就使 $n\pm\varepsilon$ 至少为 $7^5$。精确核查了 9036 个赋值，其中 300 个含非零的指标贡献。在上一轮高度 300、奇倍至 151 的 879487 个通过原 2、3 进初筛的组合中，此条件即可排除 830189 个。

## 2. 所有原轨道都可约去固定因子 K

对 $\ell\mid K$ 令 $e=v_\ell(K)$。勾股原始性保证 $\ell>3$，且 $\ell$ 不整除 $p,q,U,V,D$。在平移横坐标 $X'=X+c$ 中，节点在 $X'=0$，曲线写作
$$
Y^2=X'(X'-c)(X'-(c-d)).
$$
此时 $X'(P)=VK/q^2$，且加 $T_1$ 把 $X'$ 变为 $c(c-d)/X'$，所以 $P+T_1$ 的横坐标是单位并有光滑约化。任意倍的这个点仍光滑，其横坐标是单位或极点。再按奇偶还原 $[n]P=[n](P+T_1)+T_1$，得到 $v_\ell(X'([n]P))\ge e$。由于 $g$ 是单位，$a^2\equiv T\bmod\ell^e$，且 $T^3\equiv1\bmod\ell^e$。从而 $K\mid W_{\rm 原}$。这一整除通过 5940 个独立精确赋值对照。

平移第三倍不同。把二次比值的两个三次式写成 $R=T^3+9T^2+3T-1$、$S=-T^3+3T^2+9T+1$，则
$$
S^6-R^6\equiv262440(2T+1)\pmod{T^2+T+1}.
$$
固定 $K$ 的素因子均分裂且不整除该剩余，所以平移第三倍有 $\gcd(K,W)=1$。在 $\ell\mid K$ 处，$-U/V\equiv T^2$，是阶 3 的单位。若 $6\nmid v_\ell(K)$，就必须 $\ell\equiv1\bmod9$。乘积给出 $K\equiv1\bmod9$。

## 3. 第三倍的方向、整数分解和细分符号

两条第三倍公式的三次分子、分母结果式分别为 $6912$ 和 $-6912$。加上 $p,q$ 的因子时，按 $p=0$ 或 $q=0$ 的剩余检查。原始勾股腿在 2、3 处也不会使两者同时为零，故代入任一原始勾股比例后的整数分子、分母互素。

在两条第三倍轨道中，$\ell>3$ 且 $\ell\mid D$ 时有 $v_\ell(W)=v_\ell(D)$。因此两个正奇数 $|q-p|$、$q+p$ 中，任何 $3\bmod4$ 的素因子指数都必须为 6 的倍数。两数都须为 $1\bmod4$，故较大腿为奇数且模 4 为 1。原轨道还要求分子腿被 12 整除。平移第三倍的 $S^2-R^2$ 与 $q^2-p^2$ 同号，所以正尺度图要求 $p<q$。两轨道均只需考虑
$$
p=2ij,\quad q=i^2-j^2>p,\qquad i \mbox{ 奇},\quad j \mbox{ 偶},\quad \gcd(i,j)=1.
$$
在平移第三倍将 $W$ 分块后，2、3 处的赋值分别为 $2v_2(p)+3$、$2v_3(pq)+2$。3 处的单位在 $3\mid p$ 时为 $-(p/3^{v_3(p)})^2q^4\bmod9$，在 $3\mid q$ 时为 $(q/3^{v_3(q)})^2p^4\bmod9$。可解要求分别为 2 和 1。2 处通过赋值条件时单位为 1 模 8，给出精确局部检验。

令 $F_\pm,G_\pm,H_\pm$ 是以下二元齐次六次式的值，以 $x=p/q$ 写出非齐次形式
$$
\begin{aligned}
 F_\pm(x)&=x^6+3x^4\pm4x^3+3x^2+1,\\
 G_\pm(x)&=x^6\pm4x^5+11x^4\pm4x^3+11x^2\pm4x+1,\\
 H_\pm(x)&=x^6\pm2x^5-x^4\pm8x^3-x^2\pm2x+1.
\end{aligned}
$$
原轨道右侧可写成 $W/K=(q-p)(q+p) F_- F_+ G_- G_+ H_- H_+$。平移轨道为
$$
W=72p^2q^2(p^2+q^2)(q-p)(q+p)(p^4+4p^2q^2+q^4) F_- F_+ G_- G_+.
$$
这些因子除 2、3 外两两互素。六次式和相关低次式的结果式以及 $p=0,q=0$ 图给出这一结论。因此每个因子剔除固定尺度系数的全部素因子后，可分别要求 $(-UV/\cdot)=1$。$F_\pm,G_\pm$ 另外各是单个 Eisenstein 三次式的范数。例如 $F_+$ 是 $(p^3-q^3)+pq(p+q)\sqrt{-3}$ 的范数。四个三次式的实部、虚部在 $\ell>3$ 不会同时被整除，各范数在分裂素数上只有一个素理想贡献。于是也可对每个因子分别要求三次符号平凡，避免乘在一起时的抵消。具体如 $82063128/658405465$ 通过全部整块二次和三次符号，四个细分三次符号指数却为 $(1,2,2,1)$。模 6361 的直接赋值也排除了这个尺度。

## 4. 第三倍实跑与复算

在勾股生成元 $i\le32767$ 的范围内，统一限制保留了 45063383 对 $i,j$ 作为两轨道共用的初始参数。原轨道的正图又要求 $6p^2<q^2$。这是因为当 $1/6\le T<1$ 时，$H_-H_+/q^{12}=1-6T-33T^2-68T^3-33T^4-6T^5+T^6<0$。

| 阶段 | 原轨道 | 平移轨道 |
| --- | ---: | ---: |
| 初始条件、正图必要条件及 2、3 进 | 10675664 | 664334 |
| $q-p,q+p$ 的素因子条件 | 1536619 | 96613 |
| 401 以下有限域与模素数平方预筛 | 522 | 83 |

对最后 605 个组合直接用整数多项式恢复右端。113 个位于正图之外，141 个在较小素数的高精度检查失败，335 个在固定系数坏素数失败，16 个被互反条件排除。对这 16 个候选另逐项找到了具体的坏素数，最大见证是 234539。它们的右端在见证处均恰有赋值 1，两左系数是单位且负比值不是六次幂。因而这 16 条也可单独核验其全高度排除。这个范围没有产生处处局部可解的新尺度，联合平方提升未启动。[表格、逐项参数和见证](../computation/data/kq_joint_followup/third_parameters.json)

~~~sh
g++ -std=c++17 -O3 computation/search_kq_third_parameters.cpp -o third_parameters
./third_parameters 32767 > third.csv
python computation/verify_kq_third_parameters.py third.csv --json third.json
python computation/search_kq_reciprocal_indices.py computation/data/kq_joint_followup/equal_leg.json --height 80 --multiple 51 --include-reversed --include-translated --difference-sieve --json general.json
~~~

有限域预筛遇到模素数平方为零的系数时保守留候选，后续检查用整数的完整赋值。只有局部证书确认了右端全部坏素数之后，才进入全局椭圆商。验证器可用 `--gp` 把具备完整局部证书的候选交给已有的九商筛。

## 5. 固定系数坏素数上的 Lucas 约化

设 $\lambda=-3+2\sqrt2$，$C_n=\lambda^n+\lambda^{-n}$。这是整数序列，$C_0=2,\ C_1=-6,\ C_{n+1}=-6C_n-C_{n-1}$。对 $\ell>3$ 整除 $U$ 或 $V$，把原始对 $(r^2,s^2)$ 的射影约化写为
$$
\begin{array}{c|cc}
 & \ell\mid U & \ell\mid V\\
[n]P & [4:C_n-2] & [C_n-2:4]\\
[n]P+J & [-4:C_n+2] & [-(C_n+2):4].
\end{array}
$$
因此可以用二分递推在 $O(\log n)$ 次剩余运算中得到右端是否为单位及其剩余，无需求曲线群上的倍点。当该右端为零时仍使用高精度赋值检查。

证明在 $\ell\mid U$ 或 $V$ 时，$c=0$，节点曲线为 $Y^2=X^2(X-D^2)$。非奇点取斜率 $u=Y/X$，令 $w=u/(D\sqrt{-1})$，乘法参数为 $z=(w+1)/(w-1)$，无穷远对应 $z=1$。若 $\ell\mid U$，种子 $P$ 约化光滑，$w^2=1/2$；若 $\ell\mid V$，$P+T_0$ 约化光滑并有同一个 $w^2=1/2$。$z$ 因而是 $-3\pm2\sqrt2$，取逆不改变迹。在第一种情形中，$a^2=w_n^2-1=4/(C_n-2)$。在第二种情形中，奇倍需再加 $T_0$，横坐标取成 $cd/X$，得到倒数。再套用 $J$ 对 $a^2$ 的分式变换。在 $\ell\mid U$ 时该变换为 $A\mapsto-A/(A+1)$，在 $\ell\mid V$ 时为 $A\mapsto-A-1$。表格保留 $C_n=2$ 时的分母图。$C_{2n}=C_n^2-2$、$C_{2n+1}=C_n C_{n+1}+6$ 给出二分算法。

通用工具的 `--difference-sieve`、`--lucas-sieve` 可以同时启用。差平方筛放在构造椭圆模型前，Lucas 筛先处理固定系数素数中右端可认证为单位的部分。若系数赋值不足以决定局部性，继续使用之前的精度区间。精确交叉核对了 10676 个 Lucas 约化，其中极点图 31 个。

对于 $\ell\mid K$ 的平移轨道，也可在节点的乘法参数上直接计算。用第 2 节的 $X'=X+c$，取 $\delta=1+2T$，在模 $\ell$ 有 $\delta^2=-3$。节点斜率的单位化为 $w=Y/(X'pq\delta)$，点 $R=P+T_1$ 对应 $w=T^2$ 和乘法参数 $z=(w+1)/(w-1)=\delta/3$。奇倍平移点 $[n]P+J=[n]R+T_0$ 因此对应 $-z^n$，从而
$$
[r^2:s^2]=[T(z^n-1)^2:(z^n+1)^2].
$$
其右端为零恰当 $z^{2n}=z^{\pm2}$，等价于 $(-1/3)^{n-1}=1$ 或 $(-1/3)^{n+1}=1\bmod\ell$。例如当 $\ell\not\equiv1\bmod9$ 且 $6\nmid v_\ell(K)$ 时，这是必要条件。对 7902 个平移约化交叉核验，含 48 个极点图。[通用位移筛数据](../computation/data/kq_joint_followup/difference_indices.json)

同时启用两筛时，勾股生成元至 120、奇倍至 101 的 597400 个组合已实跑。通过原 2、3 进和差平方及有限域检查后，Lucas 约化排除 2758 个，平移的 $K$ 约化排除 29 个。最后 39 个被互反排除。另用差平方的通用版本扩大到勾股生成元至 500、奇倍至 301，共 30459000 个组合，其中 4623504 个由新的差平方赋值筛直接排除。通过互反的最后 11 个在 7、19、23、31 或 79 处失败。两次都未进入有理坐标展开。[两个窗口的累计数据](../computation/data/kq_joint_followup/difference_indices.json)

~~~sh
python computation/search_kq_reciprocal_indices.py computation/data/kq_joint_followup/equal_leg.json --height 120 --multiple 101 --include-reversed --include-translated --difference-sieve --lucas-sieve --extra-prime 100000 --json nodal120.json
python computation/search_kq_reciprocal_indices.py computation/data/kq_joint_followup/equal_leg.json --height 500 --multiple 301 --include-reversed --include-translated --difference-sieve --extra-prime 100000 --json difference500.json
~~~
