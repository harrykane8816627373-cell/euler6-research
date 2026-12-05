# 负号直接商、三同源覆盖与正立方尺度

本轮研究固定等比形状的六次方程
\[
PT^6+QS^6=F^6,\qquad Q=x^6+y^6,\quad P=x^{12}+x^6y^6+y^{12}.
\]
原五个底数是 $(x^2T,xyT,y^2T,xS,yS)$。输入采用此前九组未决权数。[此前的共同二下降](product_kummer_and_translated_covers.md)

## 换到以两项尺度作分母的负号商

直接取
\[
E_N:Y^2=X^3-P^3Q,\qquad X=P(F/S)^2,\qquad Y=P^2(T/S)^3.
\]
正点必给出仿射点，且 $Y\ne0$。这与以 $F$ 作分母的互补商 $E_C:Y^2=X^3+P^3Q^2$ 是两个不同的模型。$E_N$ 的二挠域只需 $\mathbb Q(\sqrt[3]Q)$，先试这个模型就可以避开前轮较大的 $\mathbb Q(\sqrt[3]{4PQ})$ 整体类群计算。

| 参数 | 严格秩区间 | 可排除有理挠点的群阶 |
| --- | --- | --- |
| $(399,314)$ | $[0,0]$ | $6,4,39$，分别在 $5,7,43$ 处 |
| $(633,266)$ | $[0,0]$ | $4,18,49$，分别在 $7,17,37$ 处 |

两组的良约化群阶最大公因子均为 1。与 PARI 的无条件二下降、Cassels 配对给出的秩零结论合用，原固定六次方程任意高度的正有理点都被排除。这一步将累计排除从 20 组增至 22 组。该结论限于固定三项和两项形状。暂余七组的负号商给出六个 $[0,2]$，$(798,761)$ 给出 $[1,3]$。[秩、挠点和缩放证书](../computation/data/negative_direct_geometric_quotient.json) · [PARI 秩证书语义](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

从完整平面六次曲线看，三个系数的六种排列给出六个直接商，其微分特征为 $(1,2,3)$ 的六种排列。三个倒数商对应 $(1,1,4)$ 的三种排列，乘积商对应 $(2,2,2)$。在六次单位根域上，对角作用下的十个字符彼此不同，所拉回的正规微分张成亏格 10 的微分空间。由于十个商映射在有理数上定义，Jacobian 在有理数上同源于这十个椭圆因子的乘积。即使某些因子同源，各自的拉回微分仍可独立使用。[对角六次曲线的椭圆映射](https://arxiv.org/html/2101.09390v2#S5)

## 两个直接商也有共同二下降值

写带权六次式为 $aT^6+bS^6+cF^6=0$，设 $\xi^3=c/b$、$r=S/F$。在以 $F$ 和 $S$ 为分母的两个直接商上，二下降元素分别为
\[
-ab(r^2+\xi),\qquad -ac(r^{-2}+\xi^{-1}).
\]
两者之比为 $\xi^2/r^2$，是有理函数域中的平方。因此在 $\mathbb Q(\xi)$ 内，两商从同一个六次点读取同一平方类。对 $a=P,b=Q,c=-1$，这比较的正是 $E_C$ 与 $E_N$。以 $\chi^3=Q$ 统一根排序，两边取 $\beta_C=-P\chi^2$ 和 $\beta_N=P\chi$，缩放后的根同时除以相应比例的平方。

在良素数逐点核对两个读数相等，保留 $S=0,F=0$ 的边界，再同时筛两边全部二 Selmer 基的组合。配对阶段仅在调试输出中找到和 PARI 二覆盖完全相同的有序基四次式时才采用 Cassels–Tate 矩阵。任何有理点的二下降类必须落在矩阵核中。若无法比对顺序，则保留该边的全部类。

在 PARI/GP 2.20.0 的 e632aab9fc 快照中，核对了源代码中二覆盖与配对矩阵共用的 Selmer 基。额外点搜索可以插入同类的其他四次式，机器证书保存各基四次式首次匹配的下标。$(741,140)$、$(912,35)$、$(931,48)$、$(969,854)$ 的候选对全部被两边配对核的交筛排除。$(532,243)$ 的四对缩成 $(14,9)$，这个唯一余类随后由三同源筛关闭。$(798,761)$ 的五个剩余类在此次二下降配对中均保留，已由独立的三同源证书关闭。[两边矩阵、基和有限域证书](../computation/data/paired_direct_classes.json) · [最后三组全高度证书](attachment_joint_descent_and_triangle_seeds.md)

## 将同一立方类与二下降联成具体覆盖

仍写 $d=4PQ$、$u=T^2/F^2,v=S^2/F^2$。乘积商 $E_\times:Y^2=X^3+d^2$ 上，原六次点满足
\[
[Y+d]_{\bmod\mathbb Q^{\times3}}=[2dP]=[P^2Q].
\]
有符号起点 $G,H$ 都在同一立方类。令 $E^\ast:Y^2=X^3-27d^2$。立方类映射的核是对偶同源 $\widehat\phi:E^\ast\to E_\times$ 的像，故原曲线的乘积像属于 $G+\widehat\phi(E^\ast(\mathbb Q))$。采用
\[
\widehat\phi(X,Y)=\left(\frac{X^3-108d^2}{9X^2},
                    \frac{Y(X^3+216d^2)}{27X^3}\right).
\]

对 $(798,761)$，若共同平方类处在旧二维空间，前轮只剩倒数商的 $H$ 和 $G+H$ 两类，且互补商必须在第 4 类。倒数商的 $H$ 对应乘积商的旧点 $G$。倒数商的 $G+H$ 对应乘积商的 $-G-H$，它的立方类也是 $[P^2Q]$。因为 $\widehat\phi(E^\ast(\mathbb Q))$ 的商群指数被 3 杀掉，$2E_\times(\mathbb Q)\cap\widehat\phi(E^\ast(\mathbb Q))=2\widehat\phi(E^\ast(\mathbb Q))$。所以得到两张度数为 12 的图 $G+2\widehat\phi$ 与 $-G-H+2\widehat\phi$。倍点度数为 4，同源度数为 3。

在每个良素数处，对同一个射影六次点同时读互补商的类与乘积商的像，将合法像拉回这些图。使用 $X^\ast=L^2u/v$，$L$ 取接近 $d^{1/3}$ 的 2 的幂。完整枚举 $\max(|u|,v)$ 的既约参数窗，另验证无穷远映到的确定点。

| 图 | 是否需要旧共同类条件 | 参数高度 | 本原向量 |
| --- | --- | ---: | ---: |
| $G+\widehat\phi$ | 无需 | 409,539 | 170,049 |
| $G+2\widehat\phi$ | 倒数商类为 $H$ | 17,056,293 | 181,417 |
| $-G-H+2\widehat\phi$ | 倒数商类为 $G+H$ | 2,479,371 | 215,490 |

三窗共枚举 566,956 个本原向量，有限域筛后无候选。这里的高度约束缩放后的对偶商横坐标。[全射影筛与格证书](../computation/data/product_isogeny_pullbacks.json) · [显式同源下降](https://mathe2.uni-bayreuth.de/stoll/papers/isogeny-descent.pdf)

## 实际构造 207 条正立方尺度

对有符号起点的对角三次曲线，在点 $(u:v:w)$ 写 $A=Pu^3,B=Qv^3,C=-w^3$。切线的第三交点可取
\[
\bigl(u(B-C):v(C-A):w(A-B)\bigr).
\]
公式由 $A+B+C=0$ 和 $\sum_{\rm cyc}A(B-C)^3=0$ 验证。以 $(u,v,w)=(1/x^4,-y^2/x^4,1)$ 出发，设 $t=(y/x)^6$，归一化后得到
\[
u'=\frac{1-t-t^2}{x^4(1+2t+2t^2)},\qquad
v'=\frac{y^2(2+t+t^2)}{x^4(1+2t+2t^2)}.
\]
当 $t+t^2<1$ 时两者均正。在九个输入中有八组满足这条不等式。若 $3\mid xy$ 且 $x,y$ 互素，$v'$ 中乘在 $(y/x^2)^2$ 上的因子，在 $v_3(t)>0$ 时模 3 等于 2，在 $v_3(t)<0$ 时把分子分母同除以 $t^2$ 后也等于 2。因此该切线图的第二尺度无法开有理平方。$(798,761)$ 的这一步切线未进入正区间，仍可用加法构造正立方尺度。

用 $(i,j)\in[-7,7]^2$ 且 $i+j\equiv1\bmod3$ 枚举 $iG+jH$。九组共做 675 次精确逆变换，得到 **207 条正立方尺度**，其中 $(798,761)$ 有 27 条。逐条保存本原整数关系 $P A^3+Q B^3=W^3$，并验 $(A/W,B/W)$ 的平方条件。两个尺度各自均存在 $p\le2000$ 的平方障碍。这批种子包含本轮刚排除两组的失败对照，并保留实际可复算坐标。[正立方种子和逐项平方障碍](../computation/data/positive_geometric_product_seeds.json)

## 复算

~~~sh
python computation/audit_negative_direct_quotient.py --gp /path/to/gp --out negative.json
python computation/sieve_paired_direct_classes.py --gp /path/to/gp --all-open --out paired.json
python computation/search_product_isogeny_pullbacks.py --gp /path/to/gp --out pullbacks.json
python computation/construct_positive_product_seeds.py --out seeds.json
~~~

另试了三个重点参数的 $Y^2=X^3+P^2Q$、$Y^2=X^3+P^2Q^3$ 和 $Y^2=X^3-PQ^3$，单阶段限时 12 秒，所试组合均超时或先遇栈不足再超时。这些试算未用于全高度排除。五项反例仍未找到。
