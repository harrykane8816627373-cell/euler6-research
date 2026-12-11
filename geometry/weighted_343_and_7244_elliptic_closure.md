# 倒数椭圆商关闭两条大权数

后续用二覆盖和 Cassels 配对关闭了本文留下的四条权数，原名单已全部结案。[完整批次结案](large_join_two_cover_closures.md)

2026-12-11。**$(343,5948)$ 与 $(7244,7587)$ 的带权六次曲线已无条件全高度排除。** 其中 $(343,5948)$ 的 128 个理想朝向也逐个完成了精确三次提升的核验。原名单中的大权数尚余 $(9261,12196)$、$(1593,19772)$、$(4192,13453)$、$(5375,14636)$ 四条。五项正整数反例仍未找到。[椭圆商证书](../computation/data/large_join_elliptic_quotients.json)

## 一个秩零椭圆商覆盖全部坐标

写 $R=3K^2$。若 $c^6+Ms^6=Rz^6$ 有非零有理解，则 $z\ne0$。在本轮的两条曲线上，$v_2(M)=1$ 而 $R$ 为奇数，因此 $c=0$ 时左右估值分别同余于 1 与 0 模 6，矛盾。可以在 $c\ne0$ 的图上取

$$
u=z/c,\qquad v=M(s/c)^3,\qquad v^2=MR\,u^6-M.
$$

于是

$$
X=MR\,u^2,\qquad Y=MR\,v,\qquad Y^2=X^3-M^3R^2 .
$$

所得是一个有限的仿射点。该映射来自旧有理点搜索的第二张亏格二图的倒数图。本轮的两条权数在这张图上的六次比例约化因子均为 1。

| 勾股参数 | PARI 秩区间 | 二 Selmer 维数 | Cassels 配对秩 | 模 7 与模 11 的群阶 |
| --- | --- | ---: | ---: | --- |
| $(343,5948)$ | $[0,0]$ | 0 | 0 | 7、12 |
| $(7244,7587)$ | $[0,0]$ | 2 | 2 | 7、12 |

两个椭圆商在 7、11 处均为良好约化。由素于约化特征的挠点注入，模 7 的群阶迫使任何有理挠点为 7 幂阶，模 11 的群阶随后排空。两条 $E[2](\mathbb Q)$ 都平凡。对第二条，二 Selmer 的两维全部被 Cassels 配对扣除，给出同样的秩零上界。PARI 的二下降和 Cassels 上界为无条件计算。两条曲线的 Mordell–Weil 群都只含无穷远点，故原带权曲线无解。[PARI/GP 无条件秩上界说明](https://sources.debian.org/src/pari/2.19.0-1/src/functions/elliptic_curves/ellrank)

## 对 $(343,5948)$ 逐个核验 128 个朝向

该权数的 $M=481078134039987153420946254677047634921291319654418533026$，$K=68932851038074115$。取 $j^2=-M$，$Q=3K^2$。每个圆锥起点给出 $(\gamma)=\mathfrak A I^2$、$N(I)=h$。以 $x^2+M$ 的精确光滑分解构造 $(x+j)/(x-j)$ 的有符号理想关系。在 $3,5,19,59,233,1487,35496353$ 的每个指定素理想上，验证了它的单坐标向量落在关系矩阵的模 3 行空间。

对任一朝向，将七个单坐标证书线性组合，得到紧凑乘积 $\omega$，其理想估值模 3 与 $\mathfrak A/\bar{\mathfrak A}$ 一致，且 $N(\omega)=1$。写 $\alpha=(Q\omega)^{-1}$。在一对分裂嵌入上，若 $\mathfrak A$ 估值为 $(e,0)$，则 $\alpha$ 的估值模 3 是 $(-2e,0)\equiv(e,0)$，共轭朝向同理。因此 $(\alpha)=\mathfrak A J^3$。消去两个主理想中的 $\mathfrak A$，得到

$$
\Gamma=\frac{\gamma^3}{\alpha^2}=Q^2\gamma^3\omega^2,\qquad
(\Gamma)=\mathfrak A(I/J)^6,\qquad N(I/J)=Qh .
$$

这为 **128 个朝向逐一构造了三次理想原像**。逐项将两个二阶情形及实二次类送入局部筛。模 19 排除 64 个朝向的已构造根，模 81 再排除 40 个。其余 24 个朝向共有 96 个带符号配对通过这个局部窗，椭圆商的秩零证明同时排除了它们。[七个单坐标证书与 128 条结果](../computation/data/weighted_343_cubic_relations.json)

## 镜像域证书使前 104 个局部排除覆盖额外三挠

在 $F^+=\mathbb Q(r)$、$r^2=3M$ 中复用有符号范数关系。得到一个范数 1 的三次虚单位，在 $\mathbb Z[r]/27$ 中的坐标为 $(5,25)$。设 $\zeta_3=(r/j-1)/2$，$\pi=1-\zeta_3$。$\pi$ 是 3 上方的局部一致化元，$1+\pi^3$ 生成无分歧三次 Kummer 线。将其立方根写为 $1+\pi t$，归约方程为 $t^3-t=1$。模 27 的乘积核验表明该实虚单位落在立方与这条线生成的子群之外。由于 $1+27\mathcal O$ 内的单位都是局部立方，此判据给出真实的 3 处分歧。

实镜像的三次虚单位空间维数为 $r_3(F^+)+1$，其无分歧部分对应 $r_3(F)$。任一虚单位的范数为立方，所以其立方类可由范数 1 的元 $(\alpha/\bar\alpha)^2$ 表示。在本例，范数 1 单位模立方及无分歧线的局部商有三元，已构造的分歧虚单位使条件恰好扣掉一维。因此 $r_3(F)=r_3(F^+)$。反射的另一侧给出虚二次域的**全部**三挠类在 3 的两支上均为局部立方。与此同时，镜像关系矩阵还给出 19 上的素理想类在 $3\mathrm{Cl}(F^+)$ 中的确切组合。两支的 Frobenius 都在相应无分歧扩张中为零，因此来自未知三挠类的生成元在 19 处也为局部立方。更换这些三挠代表只会给六次生成元乘一个可吸入根参数的局部六次幂。模 19、81 的 104 个朝向排除由此对所有三挠代表成立。[镜像域范数证书](../computation/data/weighted_343_mirror_classes.json) · [Scholz 反射的 Kummer 证明](https://warwick.ac.uk/fac/sci/maths/people/staff/josephharrison/ellenberg__venkatesh_notes.pdf)

## 复算与范围

椭圆商批次对六条大权数尝试上面的倒数图，若尚未给出排除，则继续检查其余五张椭圆图。四条开放曲线的部分二下降超时或超出 PARI 栈，其中 $(5375,14636)$ 的上述倒数商算得秩 1。过大的坐标与这些计算边界无关。[六条权数的完整程序输出](../computation/data/large_join_elliptic_quotients.json)

```sh
python computation/audit_large_join_elliptic_quotients.py --gp gp --timeout 35 --workers 4 --stack-mb 1200 --out /tmp/large-elliptic.json
python computation/audit_343_cubic_relations.py --verify computation/data/weighted_343_cubic_relations.json
python computation/certify_343_mirror_classes.py --verify computation/data/weighted_343_mirror_classes.json
```

生成用的两个因子基及具体筛窗如下。精确验证器以保存的关系逐项重算，生成过程可另行运行。

```sh
g++ -O3 -std=c++17 -fopenmp computation/sieve_mirror_norm_relations.cpp -lgmpxx -lgmp -o /tmp/qnorm
python computation/audit_343_cubic_relations.py --base /tmp/minus-base
python computation/audit_343_cubic_relations.py --base /tmp/plus-base --mirror
/tmp/qnorm 0 2000000 80 14000 22000 6 12 < /tmp/minus-base > /tmp/minus-main
/tmp/qnorm 0 50000 80 26000 38000 4 5 35496353 < /tmp/minus-base > /tmp/minus-force
/tmp/qnorm 2000000 650000 480 9500 12600 6 14 < /tmp/minus-base > /tmp/minus-wide
/tmp/qnorm 0 1700000 96 18000 27000 6 12 < /tmp/plus-base > /tmp/plus-main
/tmp/qnorm 1700000 625000 480 10500 14500 6 14 < /tmp/plus-base > /tmp/plus-wide
python computation/audit_343_cubic_relations.py --relations /tmp/minus-main /tmp/minus-force /tmp/minus-wide --out /tmp/343-cubic.json
python computation/certify_343_mirror_classes.py --relations /tmp/plus-main /tmp/plus-wide --out /tmp/343-mirror.json
```
