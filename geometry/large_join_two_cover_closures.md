# 二下降类联筛关闭三条大权数

2026-12-11。**本轮将余下四条大权数全部无条件全高度排除，原 11 条勾股拼接现已全部结案。** $(9261,12196)$、$(1593,19772)$、$(5375,14636)$ 由二下降类联筛排除。$(4192,13453)$ 经过联合覆盖筛及有界寻点，最后由倒数商秩零排除。五项正整数反例仍未找到。[9261 证书](../computation/data/weighted_9261_two_cover.json) · [1593 证书](../computation/data/weighted_1593_two_cover.json) · [5375 证书](../computation/data/weighted_5375_two_cover.json) · [4192 秩证书](../computation/data/weighted_4192_elliptic_closure.json)

## 复用倒数椭圆商并保留完整坐标条件

令 $R=3K^2$，平方自由偶权数为 $M$。对 $c^6+Ms^6=Rz^6$ 的正有理解，可取 $t=z/c$、$v=M(s/c)^3$，于是 $v^2=MRt^6-M$。如果 $d$ 为商的六次约化尺度，则

$$
X=\frac{MR}{d^2}t^2,\qquad
Y=\frac{MR}{d^3}v,\qquad
E:\quad Y^2=X^3-\frac{M^3R^2}{d^6}.
$$

在良好奇素数 $p$，有限域二下降刻画 $E(\mathbb F_p)/2E(\mathbb F_p)$。用 $X-r_i$ 的二次特征编码，$r_i$ 是右侧三次多项式在 $\mathbb F_p$ 中的根。当 $X=r_i$ 时，以导数 $3r_i^2$ 代替零。无穷远点标为零类。由于良好奇素数处的约化核为 2 可除群，此编码同样给出 $\mathbb Q_p$ 的二下降类。

计算带权方程像时，在 $c$ 为单位的图中枚举 $t$，要求 $v^2=MRt^6-M$ 且 $v/M$ 为立方。$c$ 非单位的归约图对应 $t=\infty$，当且仅当在该图上有兼容于 $s,z$ 的六次剩余时保留零类。三条结案的关键素数另以原三元组的完整有限域枚举独立复核。

## 从二 Selmer 基到全局矛盾

PARI 的 `ell2cover` 返回二 Selmer 群的基。程序保存每个基覆盖的有理四次式 $w^2=F(t)$ 及映射 $X=H(t)/w^2,\ Y=G(t)/w^3$，核验 $G^2=H^3+BF^3$，其中 $B$ 为椭圆商常数项。取一个模 $p$ 的 $w\ne0$ 归约样本，Hensel 提升给出该覆盖的 $\mathbb Q_p$ 点，故可读出对应基类的局部标签。全局类在线性组合下的局部标签为各基标签的异或。[PARI 二覆盖文档](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

| 勾股参数 | 倒数商二 Selmer 维数 | 逐处矛盾 |
| --- | ---: | --- |
| $(9261,12196)$ | 1 | 模 37，基类和零类均专化为零，但完整六次点只出现标签 $3,5,6$ |
| $(1593,19772)$ | 1 | 模 43，完整六次点只取零类，而基类的标签为 5。模 211，完整六次点只取 $3,5,6$，排除全局零类 |
| $(5375,14636)$ | 1 | 模 37，基类和零类均专化为零，但完整六次点只出现标签 $3,5,6$ |

两个模 37 的原三元组窗口各有 42 个本原射影点。$(5375,14636)$ 还在模 19 给出独立的非零全局类排除。三条闭合依靠完整二 Selmer 基以及对所有全局类的排除，覆盖任意分母及坐标高度。更大栈的秩复算同时得到 $(9261,12196)$ 倒数商秩恰为 1，直接商秩上界为 2。[秩复算与资源边界](../computation/data/large_join_elliptic_quotients_high_stack.json)

## 最后一个权数 $(4192,13453)$

倒数商的二 Selmer 维数为 2，模 271 和 349 只保留第一个基类。直接商的二 Selmer 维数为 3，单独的有限域筛保留掩码 $1,2,7$。将两商的标签放在**同一个**六次剩余点上，模 23 只能出现 $(0,0)$ 与 $(1,1)$，故直接商掩码 $2,7$ 也排除。至 2500 的 237 个可用良好素数只留下掩码对 $(1,1)$。[直接商](../computation/data/weighted_4192_direct_two_cover.json) · [倒数商](../computation/data/weighted_4192_two_cover.json) · [逐点联筛](../computation/data/weighted_4192_joint_labels.json)

在剩余的倒数商四次覆盖里，完整坐标条件化为 $F$ 和 $H/(MR)$ 同时为平方，$G/(M^2R)$ 为立方。由这三项同余条件构造了 28,224 个二维格，完整检查了四次覆盖参数的本原高度窗 $112556188$。访问 2,104,708 个本原向量，保留下来进入整数平方检查的向量为零，未找到四次覆盖点和五项反例。另核验两覆盖在 $p=2,3,5,7,11,17,53$ 的比值剩余窗仍有共同值。倒数商的平方立方比例在选定的 20 个素数上均有局部见证，包含全部坏素数。[有界搜索与局部窗口](../computation/data/weighted_4192_cover_search.json)

将 PARI 栈提高到 3.8 GB 后，倒数商的二 Selmer 维数和 Cassels 配对秩均为 2，Mordell–Weil 秩区间为 $[0,0]$。良好约化群阶 $\#E(\mathbb F_7)=7$、$\#E(\mathbb F_{23})=24$ 排空有理挠点。倒数商没有仿射有理点，所以四次覆盖筛中的最后一类也已全高度排除。直接商的秩恰为 1。[倒数商全局证书](../computation/data/weighted_4192_elliptic_closure.json) · [直接商秩](../computation/data/large_join_elliptic_quotients_high_stack.json)

## 11 条拼接的结案范围

| 范围 | 条数 | 精确结论 |
| --- | ---: | --- |
| 紧凑权数 | 4 | [实、虚二次下降及支撑素数联筛](weighted_join_support_and_oriented_norms.md) |
| $(5076,5419)$ | 1 | [无分歧三次扩张与镜像素理想](minimum_large_join_artin_closure.md) |
| $(343,5948)$、$(7244,7587)$ | 2 | [倒数商秩零](weighted_343_and_7244_elliptic_closure.md) |
| 本轮四条 | 4 | 三条全局二下降类排除，一条倒数商秩零 |

这 11 条覆盖已有勾股拼接名单。原无权五项方程的全局存在性仍未判定。

## 复算

在仓库根目录可用以下命令重复精确有限域及有界搜索。各二覆盖基可用相同脚本加 `--gp gp --tag m n --stack-mb 3800 --timeout 155 --out /tmp/cover.json` 生成。直接商加 `--direction direct`。

```sh
python computation/sieve_large_join_two_cover_labels.py --verify computation/data/weighted_9261_two_cover.json
python computation/sieve_large_join_two_cover_labels.py --verify computation/data/weighted_1593_two_cover.json
python computation/sieve_large_join_two_cover_labels.py --verify computation/data/weighted_5375_two_cover.json
python computation/sieve_large_join_two_cover_labels.py --verify computation/data/weighted_4192_two_cover.json
python computation/sieve_large_join_two_cover_labels.py --verify computation/data/weighted_4192_direct_two_cover.json
python computation/sieve_surviving_join_pair.py --out /tmp/joint-4192.json
python computation/audit_surviving_large_two_cover.py --height 300000000 --budget 2000000 --max-work 1100000 --out /tmp/4192-window.json
python computation/audit_large_join_elliptic_quotients.py --gp gp --tag 4192 13453 --stack-mb 3800 --timeout 220 --out /tmp/4192-rank.json
```
