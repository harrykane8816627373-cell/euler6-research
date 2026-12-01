# 右侧二次与四次因子的平方类下降

本轮对迭代高斯的两个优先种子扩大了分裂素数扫描和右侧比例高度。另证明对于这两条固定余数，任何有理补全都需要两个不同的大素数，分别以奇数赋值出现在右侧的二次因子和四次因子中。这个必要条件适用于任意比例高度。

## 1. 把六次和分为互素的两部分

若右侧有有理补全，可写成 $D=c^6 N$，其中 $N=u^6+v^6$、$u,v$ 为互素正整数。令

$$
U=u^2+v^2,\qquad V=u^4-u^2v^2+v^4,\qquad N=UV.
$$

因为 $V\equiv3v^4\pmod U$，且 $\gcd(U,v)=1$、$3\nmid U$，故 $\gcd(U,V)=1$。奇素数整除 $U$ 时必为 $1\bmod4$。素数 $p>3$ 整除 $V$ 时，$u/v$ 模 $p$ 的阶恰为 12。因此 $V$ 的全部素因子均为 $1\bmod12$，而 $p\equiv5\bmod12$ 只能分给 $U$。在任意素数处 $v_p(N)\equiv v_p(D)\pmod6$，故其奇偶性也由 $D$ 决定。

将 $U=d_U z_U^2,V=d_V z_V^2$ 写为平方自由部分乘平方。若某个 $d_F$ 只有已扫描范围的素因子，其可能值来自相应的已知奇赋值素数。对 $p>3$，在所有与 $D$ 的六次幂类相容的局部射影比例中检验 $F\in\{U,V\}$ 的平方类。尤其在 $F\equiv0\pmod p$ 的分支，另一因子 $G$ 为单位。写 $e=v_p(D)\bmod6$，$D_0$ 为剥去全部 $p$ 幂后的单位，则必须有

$$
v_p(d_F)\equiv e\pmod2,\qquad
\left(\frac{d_F/p^{v_p(d_F)}}{p}\right)
 =
\left(\frac{D_0G}{p}\right).
$$

右式由 $D=c^6FG$ 得到。$G$ 只用模 $p$ 即可读取，并且换射影代表只会乘一个平方。这里保留了 $v_p(N)>e$ 的深相消分支，因为增加的赋值是 6 的倍数，剥除后的单位仍满足同一式。实现也覆盖 2 处的模 16 代表及 3 处的单位。这使程序能在 $p\mid F$ 的分支检验去掉 $p$ 幂的平方类。[程序与正对照](../computation/verify_gaussian_factor_descent.py)

## 2. 两个优先点必须各有两个区间外的素数

对 $(9702,3,31)$、$(10206,27,7)$，各扫描到 $B=2\cdot10^8$，核验 5538820 个分裂素数，无精度未决。非零模 6 赋值与 $5\cdot10^7$ 的记录相同。第一点的支撑为 $5^3,337,4801$，第二点为 $5^3,17^2,4023337$。[分裂素数证书](../computation/data/gaussian_iterated_top_200m.json)

**二次因子。** 两个余数在 3 处的单位六次幂类均要求恰有一个坐标被 3 整除，故 $U\equiv1\bmod3$，其平方自由部分也为 $1\bmod3$。已知须分给 $U$ 的奇赋值素数中，$5$ 是唯一的 $5\bmod12$ 素数。其他已知奇赋值素数均为 $1\bmod3$。因此 $U$ 必须另有素数 $p>B$、$p\equiv5\bmod12$，且 $v_p(U)$ 是奇数。

**四次因子。** 第一条的平方自由类若没有区间外素数，只能是 $1,337,4801,337\cdot4801$。四类的排除分别发生在 $5,19,19,4801$。最后一类需要读取坏素数处剥去赋值的单位。令 $p=4801$，当 $p$ 分给 $V$ 时，$r=u/v$ 的四个根为 $539,864,3937,4262$。对每根均有
$\left(337(1+r^2)/p\right)=-1$，但 $D$ 在此处的剥除单位为 1708，二次特征为 $+1$。故四类全部排除。

同一最后类还可用秩零独立排除。令 $d=337\cdot4801=1617937$。若 $V=d z^2$，则取 $t=u/v$、$Y=dz/v^2$，得到 $Y^2=d(t^4-t^2+1)$，进而
$(X,Z)=(dt^2,dtY)$ 落在 $Z^2=X^3-dX^2+d^2X$。PARI/GP 的 2-下降及 Cassels 配对给无条件秩界 $[0,0]$。在 5 与 7 处点数分别为 4、8，有理挠群阶整除 4。唯一非零二挠点 $(0,0)$ 若能二分，其原像横坐标必为 $\pm d$。负号的纵坐标平方为负，正号给 $d^3$ 非平方，故全部有理点只有无穷远与 $(0,0)$，均无法来自 $t>0$。[PARI/GP 的秩界定义](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

第二条在 17 处强制相消，17 只能进 $U$，故 $V\equiv3v^4\bmod17$，二次特征为 $-1$。已知留给 $V$ 的两种平方自由类 $1,4023337$ 在 17 处均为平方。因此 $V$ 必有素数 $q>B$，满足 $q\equiv1\bmod12$、$\left(q/17\right)=-1$，且 $v_q(V)$ 是奇数。第一条也必须有素数 $q>B$、$q\equiv1\bmod12$ 以奇数次整除 $V$。二者的 $U,V$ 均互素，所以各自要求两个不同的大素数。[逐类排除与秩证书](../computation/data/gaussian_factor_descent_200m.json)

把同一检验应用于此前的 11 个整 13 进种子。用各自至 $5\cdot10^6$ 的分裂素数记录，两边所有仅由已查素数构成的平方自由类均被排除。故对每一点，若有有理补全，$U,V$ 各须有一个超过该界的奇赋值素数。这个结论仍允许扫描界外的支撑。[十一点的平方类记录](../computation/data/gaussian_factor_descent_5m.json)

## 3. 射影剩余类提前进入比例格

旧比例格以强制相消素数的模根确定。新增程序把 2、3、7、19、31 的必要单位条件直接写成射影直线。对给定的素数 $p$，本原比例模 $p$ 落在 $\mathbb P^1(\mathbb F_p)$，包括无限斜率。若模 $p$ 的六次和为零且 $p$ 分裂，后续保留这个可能相消的分支。

对原格基 $a,b$，每条射影线给 $m,n$ 一个齐次线性关系。因为 $p$ 与原格行列式互素，至少一个系数为单位，用它消去一个格坐标便得指数 $p$ 的子格。逐次相交并约简。每个本原比例模每个 $p$ 最多落在一条线，因而不会在多个叶格重复作为本原幸存者。所有允许的模图仍被覆盖。程序以 128 位精确区间遍历正三角盒，先过有限剩余表，再检查本原性和精确赋值。小格逐项对照以及已知有分母的 $(117/5)^6+(44/5)^6$ 均通过。

| 种子 | 起始相消格 | 射影交后格数 | 覆盖比例高度 $H$ | 格内访问次数 | 有限表幸存 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $(9702,3,31)$ | 216 | 124416 | 3000000000 | 22381139237 | 0 |
| $(10206,27,7)$ | 648 | 124416 | 300000000000 | 18319393419 | 0 |

格内访问次数含可能重复出现的非本原向量。零幸存完整排除相应比例盒，盒外仍待判定。报表中的高度属于右侧既约比例。[搜索证书](../computation/data/gaussian_projective_ratio.json)

## 4. 复算

```sh
python computation/scan_gaussian_iterated_valuations.py computation/data/gaussian_iterated_charts.json --only 9702 3 31 --only 10206 27 7 --limit 200000000 --workers 2 --json top.json
python computation/verify_gaussian_factor_descent.py top.json --gp gp --json descent.json
python computation/verify_gaussian_factor_descent.py computation/data/gaussian_iterated_split_5m.json --json descent_11.json
g++ -std=c++17 -O3 -Wall -Wextra -pthread computation/gaussian_projective_ratio.cpp -o gaussian_projective_ratio
python computation/search_gaussian_projective_ratio.py top.json ./gaussian_projective_ratio --target 9702 3 31 3000000000 --target 10206 27 7 300000000000 --workers 12 --json ratios.json
```

主平方类证书只需 Python 与 SymPy。参数 `--gp` 额外复核扭曲曲线的秩和挠点。
