# 用对偶立方类作全群联合平方下降

目标仍为寻找 $F^6=a_1^6+\cdots+a_5^6$ 的全正反例。本轮从上轮已有有理立方点的共享底数和独立交叉配对纤维出发，给未知的 Mordell–Weil 方向也施加必要条件。最后新增 253 条全高度排除，未得到五项反例。

## 1. 用全局 Eisenstein 类替代已知生成元

令 $P x^6+Q y^6=Kz^6$，$D=PQK$，$C$ 为放开平方的平面三次曲线 $Pu^3+Qv^3=Kw^3$。沿用已知签名锚点 $O\in C(\mathbb Q)$。令 $E_+:y^2=x^3+16D^2$，$E_-:y^2=x^3-432D^2$，用 $A\in E_+(\mathbb Q)$ 记 $O$ 的像。对偶三同源 $\widehat\phi:E_-\to E_+$ 的像是 $\beta=[y-4D]$ 的核。任意有理六次点的像 $M$ 和 $A$ 有同一 $\beta$ 类 $[PQ^2]$，故

$$
 M=A+\widehat\phi(S),\qquad S\in E_-(\mathbb Q).
$$

每个 $S$ 的对偶下降类 $\alpha(S)=[y(S)-12D\sqrt{-3}]$ 落在[必要三同源矩阵](cubic_rank_bounds.md)的 Eisenstein 核中。用 $D=D_0s^3$ 缩放只乘三次幂，不改变下降类。在相应的有限域枚举 $S$，只保留 $A+\widehat\phi(S)$ 位于六次曲线射影像中的读数。对同一个全局向量在每个素数取交。好素数处若射影分母为零，当且仅当 $-Q/P$ 是六次剩余才保留无穷点。可先从 $P,Q,K$ 去掉公共因子及各自的整六次幂，采用同一椭圆缩放，在原模型有公共因子的一些素数也能使用好约化。程序包含真实分母 7 和特殊挠点的同态对照。

若某条曲线的对偶维数上界为 1，且已知差点 $R$ 在 $E_+(\mathbb Q)/3E_+(\mathbb Q)$ 非零，上式也可写成 $M\in A+\langle R\rangle+3E_+(\mathbb Q)$。这个条件与整个曲线的秩上界是否达到无关。代码直接读全矩阵核，因此同样覆盖对偶上界为 2 或 3 的情况。

在 $p\le997$ 的好约化筛中，726 条共享底数曲线有 175 条类空间归零，含此前已证的 7 条。20 条独立交叉配对中有 5 条归零。例 $(493,252)$ 的两臂 $(21,17),(29,12)$，在好素数 11 处，Eisenstein 核的三个候选类都读成 0，但联合平方的有限域像要求读数 1 或 2。原六次曲线仍有 $\mathbb Q_{11}$ 点。矛盾来自这些点的读数与任何同一全局下降类都不相容。

## 2. 从三次曲线的切线直接读坏约化类

将锚点缩放为 $O=(1:1:1)$，以 $A_0=P u_0^3$、$B_0=Qv_0^3$、$K=A_0+B_0$ 写 $A_0 U^3+B_0 V^3=K W^3$。取 $\omega^2+\omega+1=0$。三次曲线上 $\sigma(U:V:W)=(\omega U:\omega^2 V:W)$ 是无固定点的三阶平移。原三次覆盖对该作用不变且次数为 3。以锚点为原点后，该映射与 $\widehat\phi$ 至多相差一次取负。这里各纤维的 $D_0$ 非立方，$E_+$ 的三分点多项式 $3x(x^3+64D^2)$ 只有一个有理横坐标根，因此其有理三同源核唯一。

设 $T=\sigma(O)$，$l_O,l_T$ 是两点处切线，$L_0=U+V+W$ 是 $(T,-T)$ 的连线，$L_1=\omega^2U+\omega V+W$ 是 $(O,-T)$ 的连线。令切线 $l_O$ 的第三交点为 $H$，则切线 $l_T$ 的第三交点为 $H+T$。逐线比较交点除子得 $l_T L_0/(l_O L_1)$ 的除子是 $3(T)-3(O)$。在 $O$ 用 $U-1$ 展开，其三阶极点的首项系数为 $-(1-\omega)^3 B_0^2/(A_0K)$。乘 $A_0K/B_0^2$ 即得到在原点扩张为单位立方类的 Kummer 函数。再利用曲线上的恒等式

$$
 l_O l_T\overline{l_T}=-A_0 B_0K\,L_0 L_1\overline{L_1},
$$

可直接用下式取同一立方类

$$
 \boxed{\gamma(U,V,W)=[\overline{J}/J],\qquad
 J=\frac{A_0\omega^2U+B_0\omega V-KW}{\omega^2U+\omega V+W}.}
$$

这里 $U=x^2/u_0,V=y^2/v_0,W=z^2$。用第二锚点的精确对偶像在好素数处确定 $\gamma$ 与 $\alpha$ 的符号。本次接受坏约化读数的纤维均找到该校准。再以第二锚点作原点，平移量在全局类中的坐标用好素数读数唯一确定，因此两种读数可以在各自稳定的射影图分别约束同一个全局向量。

本原三元组至少有一个单位。程序按第一个单位坐标分三张射影图，枚举模 $p^n$ 的必要零点。惰性素数去掉统一化元后在 $\mathbb F_{p^2}$ 读三次符号。分裂素数分别读取赋值模 3 和单位符号，包括候选类中 $\pi_p/\bar\pi_p$ 的一个赋值及其单位部分。$p=3$ 在 $\mathbb Z[\omega]/27$ 中查单位立方，先按 $\lambda=1-\omega$ 归一。实际素数精度须足够分辨被除去的赋值。精度不足的图仍保留。若某个锚点有这种图，可以换另一锚点重查，再用精确平移类转换。无需假定模点均能提升。

在好约化后剩余的 551 条共享底数和 15 条独立配对上，检查模 $2^8,3^5,7^3$，另查不超过 17 的系数支撑素数的平方模。共享底数有 69 条归零，其中 68 条是新的全高度排除。独立配对再关闭 3 条，其中三条都用到了第二锚点在 3 处的读数。

## 3. 除以 3 后再次做有理立方下降

设第二锚点相对第一锚点的对偶类为 $\delta=\alpha(S_1)$。若剩下的对偶类是 $j\delta$，则 $S-jS_1$ 在 $\phi(E_+(\mathbb Q))$ 中，得到

$$
 M=A+j\widehat\phi(S_1)+[3]Q_*,\qquad Q_*\in E_+(\mathbb Q).
$$

现在读的是 $Q_*$ 的有理三同源类 $\beta(Q_*)$。仍以必要下降矩阵给出全部候选，用 $p\equiv1\pmod3$ 的好素数检查同一个有理类在三倍之后能否落在六次射影像上。若某支路的 $\alpha$ 不在 $\langle\delta\rangle$ 中，该支路继续开放。该步骤在剩余共享底数纤维中又关闭 11 条，其中 9 条以前未有全高度证书。

三次计算合并，726 条共享底数曲线累计 271 条全高度排除，含本轮新增 245 条。20 条独立交叉配对已有 8 条全高度排除。两类的累计覆盖范围各自只针对所列纤维。

## 4. 秩上界三的剩余纤维

另一条 $(F,E)=(493,252)$，两臂 $(17,14),(29,18)$ 仍开放。联合筛留下的 $\alpha$ 恰等于第二锚点的类 $\delta$。好约化试到 5000，除以 3 后的 27 个有理立方类在素数 19 和 163 处只留下 6 个。其中 3 个在已知锚点和三挠点的有理立方类张成空间中，3 个在外面。另在 2、3、7 和不超过 541 的系数支撑素数作切线读数，包括不足以分辨的图。此处没有整曲线排除。

该椭圆曲线额外的有理立方方向仍只有一条射影线。按与已知锚点、三挠点相加及取负产生 18 个代表，再按有符号齐次变量的置换归并，得到 3 个不同的对角覆盖。三种各以 2187 个支撑格查完本原坐标高度 $68,117,095,998$，均无有符号点。三个有限窗的合计精确方程检查为 83,011 次，统计不包含长格线整根筛中已整段排掉的位置。下一步若要构造第三方向，可尝试在这三种覆盖上做更高层下降或改用其他秩上界三的纤维。现有好坏约化筛也可在扩展参数时剔除没有联合平方可能的纤维。

## 5. 复算

```sh
python computation/audit_dual_class_sieve.py
python computation/audit_sextic_kummer_lines.py --shared
python computation/audit_second_cubic_sieve.py
python computation/audit_sextic_kummer_lines.py --focus-493 --support-bound 541 --output computation/data/kummer_lines_f493.json
python computation/audit_second_cubic_sieve.py --focus-493 --input computation/data/kummer_lines_f493.json --prime-bound 5000 --output computation/data/second_cubic_f493.json
python computation/search_extra_cubic_classes.py --focus-493 --budget 4000000 --lattice-limit 2187 --output computation/data/extra_class_f493_partitions.json
```

[好约化证书](../computation/data/dual_class_sieve.json) · [切线证书](../computation/data/sextic_kummer_lines.json) · [后续有理类筛](../computation/data/second_cubic_sieve.json) · [493 坏约化](../computation/data/kummer_lines_f493.json) · [493 有理类](../computation/data/second_cubic_f493.json) · [三个覆盖](../computation/data/extra_class_f493_partitions.json)
