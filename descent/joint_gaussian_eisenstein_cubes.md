# 从正立方对生成余数，再联合高斯和 Eisenstein 下降

固定四个真实六次底数后，需要余数 $D=F^6-A^6-B^6-C^6>0$ 可写成两个正立方底数，并且二者最终是平方。本轮从正立方对反向生成 $D$，先把局部检验和全局支撑放在与左侧匹配之前。[上一轮的真实平方入口](../geometry/reverse_square_fibres.md)

## 1. 同一原始整数对必须通过两个数环

先取 $D$ 的六次幂自由部分 $D_0$。假定 $D_0$ 有两个有理六次幂表示，清分母后得到

$$
X^6+Y^6=D_0q^6,\qquad \gcd(X,Y,q)=1 .
$$

若某素数同时整除 $X,Y$，它在右边的指数小于 6，因为它不能整除 $q$，于是矛盾。因此 $\gcd(X,Y)=1$。设

$$
L_X=X^2+Y^2,\quad Q_X=X^4-X^2Y^2+Y^4,\quad
L_XQ_X=D_0q^6 .
$$

这两个正整数互素。公因子只能来自 3，而模 3 的本原对使两项都是单位。Eisenstein 下降枚举 $Q_X$ 的支撑与方向，得到必要的

$$
X^2+\omega Y^2=\eta\,\delta^6,\qquad
L_X=L\,t^6 .
$$

固定该分配后，在高斯整数中也有

$$
X+iY=g\,\gamma^6,\qquad \operatorname{Norm}(g)=L .
$$

因为原始对互素，每个整除 $L_X$ 的奇素数仅有一个高斯方向可出现在 $X+iY$。若 2 出现在 $L_X$，$X,Y$ 均奇，赋值恰为 1，对应 $1+i$。因此对 $L$ 的剩余素因子枚举两个高斯方向和四种单位，覆盖所有可能的 $g$。

模 $p^k$ 先由 $g\gamma^6$ 产生本原 $(X,Y)$，再检测平方后的 $(X^2,Y^2)$ 是否同属 $\eta\delta^6$。两个局部读数使用同一对整数。枚举数环剩余类时保留非单位，从而包含合法的有理分母。已知正对照 $(44/5,117/5)$ 逐个通过所有读数。[旧下降](eisenstein_sixth_lifts.md) · [正对照原始来源](https://arxiv.org/abs/2101.09390)

## 2. 三个旧筛幸存余数

搜索 $1\le V<U\le17000$ 的正立方底数，要求互素，且至少一个底数本身还未成平方。先用小素数筛 $D=U^3+V^3$，再分别分解 $U+V$ 和 $U^2-UV+V^2$，共 141122 行进入分解。60416 行通过完整局部检验。原 Eisenstein 支撑和逐素数筛之后只剩下三例。

| 正立方底数 $U,V$ | $D$ | 高斯–Eisenstein 联合检查 |
| --- | ---: | --- |
| $7708,3441$ | 498700534033 | 模 16 将 16 对缩成 8 对，直接恢复 $57^6+88^6$ |
| $13024,95^2$ | 2944282368449 | 模 11 将 16 对缩成 8 对，模 13 清空 |
| $14620,69^2$ | 3232861291081 | 模 16 将 16 对缩成 8 对，模 13 清空 |

后两个余数已各有一个真实平方，联合下降严格排除任意有理高度和分母的两个六次幂表示。独立商 $y^2=x^3-D^2$ 的 PARI/GP 秩区间在两例都是 $[0,2]$。模 5、7 的点数分别为 6、13，确认挠群平凡。最终排除来自联合剩余类。[完整证书](../computation/data/joint_norm_cubic_seeds.json)

## 3. 将已经全局确定的右侧送回原式

第一个余数给出精确的双重表示

$$
7708^3+3441^3=57^6+88^6=498700534033.
$$

在原问题的本原正整数解中若两项为 $(57q,88q)$，则 $7\mid q$，否则至少有两个 7 进单位项。对 $\gcd(q,6)=1$ 的图，剩余三项在 2、3 处都是非单位。令 $A$ 是这三项中唯一的 7 进单位，另外两项 $B,C$ 被 42 整除。原式要求

$$
F\equiv\pm57q\bmod32,\qquad
F\equiv\pm88q\bmod243,\qquad
A/F\in\mu_6\bmod7^6.
$$

前两式来自模 $2^6,3^6$ 的六次差。在 2 处，奇单位六次差的赋值是二次差的赋值。在 3 处，两个单位的二次差还获得一阶 3 进因子。第三式枚举六个 Hensel 根。代入后，剩余的整数匹配是

$$
(B/42)^6+(C/42)^6=\frac{F^6-A^6-q^6D}{42^6}.
$$

对 $F\le2000000$ 枚举所有满足图条件的正 $q$，并穷举由上述同余确定的 $F,A$。1069 个尺度给出 5153532 个正余数，整数两项和剩余类筛后余 7005 个，最后用有序双指针精确匹配，无解。后续工作已补完尺度被 2 或 3 整除的三个分支，同样覆盖 $F\le2000000$。更高 $F$ 仍待判定。[定点搜索证书](../computation/data/joint_norm_cubic_seeds.json) · [全尺度接续](fixed_right_scale_branches.md)

## 4. 复算

```sh
g++ -std=c++17 -O3 computation/search_joint_residuals.cpp -o joint_residuals
g++ -std=c++17 -O3 computation/search_fixed_cubic_collision.cpp -o fixed_collision
./joint_residuals --positive-cubes 17000 > cubes.csv 2> cubes.json
./fixed_collision 2000000 > fixed.csv 2> fixed.json
python computation/verify_joint_norm_cubic_seeds.py cubes.csv cubes.json --gp gp --fixed-search fixed.json fixed.csv --json norm-cubes.json
```
