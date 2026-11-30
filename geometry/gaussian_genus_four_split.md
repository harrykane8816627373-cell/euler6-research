# 亏格 4 曲线的四个椭圆因子与外部下降计算

[上一轮](gaussian_mordell_anchor.md)把三个联动比例归约到 $V^3+\sigma g^3Z^6=D$，其中 $N=CG=\sigma Dg^3$。本轮发现第四个椭圆因子。它严格排除 $9:1$，所以曾检验的 31 个低高度联动比例中，现有 29 个已全高度排除，$7:2$ 和 $10:9$ 仍未决。

续篇已经用 Eisenstein 下降排除 $7:2$ 和 $10:9$，并确定两条光滑模型的完整有理点集。[六线性因子证书](gaussian_six_linear_descent.md)

## 1. 四个显式椭圆因子

取 $W=gZ$、$X=-\sigma gV$，得到 $\mathcal C_N:X^3=W^6-N$。它的光滑模型亏格为 4。以下各行表示椭圆模型 $y^2=x^3+b$ 上的像。记 $U=X/W$、$H=W^3+N/W^3$。

| $b$ | 像 $(x,y)$ | $dx/y$ 的拉回 |
| --- | --- | --- |
| $N$ | $(X,W^3)$ | $2W^2\,dW/X^2$ |
| $4N$ | $(U^2,H)$ | $2\,dW/X$ |
| $16N^2$ | $(4N/U^2,4NH/U^3)$ | $-2W\,dW/X^2$ |
| $N^3$ | $(-NX/W^2,N^2/W^3)$ | $-2\,dW/X^2$ |

第四行来自 $N^3 X^3/W^6=N^3-N^4/W^6$。这些有理映射在光滑射影模型上延拓。曲线上 $dX=2W^5\,dW/X^2$。六个仿射分支点的 $X$ 是局部参数，$dW$ 有二阶零。无穷远取 $1/W$ 为参数，$X$ 有二阶极点。因此表中四个微分均正则。它们线性独立，否则 $X$ 会满足以 $W$ 为变量的一次式，或 $1,W,W^2$ 线性相关。四维微分空间的直和给出 $\mathbb Q$ 上的同源分解

$$\operatorname{Jac}(\mathcal C_N)\sim_{\mathbb Q}E_N\times E_{4N}\times E_{16N^2}\times E_{N^3}.$$

程序用符号多项式除法复核全部方程和微分。在 7 处，独立的 Jacobian MCP 有限域工具给出这三例各因子点数 $4,13,9,4$，直接枚举给出 $\#\mathcal C_N(\mathbb F_7)=6$，恰等于四因子点数之和减 $3(7+1)$。这项有限域计算补充验证参数和符号。[恒等式及有限域证书](../computation/verify_gaussian_genus_four.py)

## 2. 二次扭转排除 $9:1$

写 $N=h^2n$，$n$ 为带符号的平方自由整数且 $h>0$。第四个因子缩放后再平移唯一非零二挠点，得

$$E(n):\quad y^2=x(x^2-3nx+3n^2),\qquad x=n(1-X/W^2),\quad y=hn^2/W^3.$$

反解只需检验 $hn^2/y$ 是非零有理立方。取立方根 $W$，再令 $X=W^2(1-x/n)$，即可验证 $X^3=W^6-N$。要构造原方程的点仍需完成上一轮的十二次幂提升。正对照在 $N=63$ 时精确恢复了 $(X,W)=(1,2)$。

| 比例 | $n$ | PARI/GP 2.17.4 秩区间 | 挠群阶 | Magma 严格秩上界 |
| --- | ---: | --- | ---: | ---: |
| $7:2$ | $90901420383515381331355$ | $[1,1]$ | 2 | 1 |
| $9:1$ | $2368057310680343879032705$ | $[0,0]$ | 2 | 0 |
| $10:9$ | $-11850187529552588699636141$ | $[0,2]$ | 2 | 2 |

两端均已实跑。PARI 的 $9:1$ 计算用二下降和秩为 2 的 Cassels 配对，Magma 用高次二同源下降独立确认上界。$9:1$ 的 $E(n)$ 只有 $O$ 和 $(0,0)$，而完整提升的像必须有 $y\ne0$，故该比例全高度排除。$7:2$ 的严格秩 1 证明存在非挠点，两次基础秩计算均未返回生成点。[Magma 高次二同源下降接口](https://docs.magma-maths.org/v2.30-1/ArithmeticGeometry/EllipticCurvesOverQAndNumberFields/mordell-weil.html#higher-2-power-isogeny-descents)

## 3. 结合 Eisenstein 分解筛二下降类

在两条未决纤维上写 $W=a/b$ 为既约分数，$X=c/b^2$，其中 $c\in\mathbb Z$ 由 $X^3=W^6-N$ 得出。$a,c$ 互素，因为若有公共素因子，它在 $N$ 中的指数至少为 3，而这两例各指数至多 2。分解

$$ (a^2-c)(a^4+a^2c+c^2)=Nb^6.$$

两因子至多在 3 处有公因子。$E(n)$ 上的正平方类 $[x]$ 等于 $[a^4+a^2c+c^2]$。在 $p\ne3$ 处，后一个因子的奇赋值只能来自 $v_p(N)$ 为奇数且 $p\equiv1\bmod3$ 的素数。若 $v_3(W)<0$，则后一个因子在 3 处恰有赋值 1，因为 $a,c$ 为单位且 $a^2\equiv c\bmod3$。在 $10:9$，$N\equiv7\bmod9$，而 $v_3(W)=0$ 已由 $T=18t^3$ 后 $Y_+=\pm(W^3+N/W^3)$ 的负赋值排除。若 $v_3(W)>0$，则 $X^3\equiv-7\bmod9$，也不可能。因此 $10:9$ 的平方类必含 3。

对每个候选正平方自由整数 $\delta$，代入 $x=\delta m^2/e^2$，得到必要四次式

$$q^2=\delta m^4-3n m^2e^2+(3n^2/\delta)e^4,\qquad (m,e)=1.$$

若 $p\mid n$ 且 $p\nmid\delta$，则 $\delta$ 或 $3\delta$ 必须为模 $p$ 平方，对应 $m$ 为单位或 $m$ 非单位。若 $p\mid\delta$，则 $m,e$ 都须为单位，且 $(m/e)^2$ 必须为 $(\delta/p) u^2-3(n/p)u+3(n/p)^2/(\delta/p)$ 的一个非零模 $p$ 根。用判别式 $-3(n/p)^2$ 可逐一证实，连同大素数也无需穷举完整有限域。

- $7:2$ 只允许 $1,3,17299,51897$ 四类，全部通过上述必要行。
- $10:9$ 的 16 个候选中有 8 个被排除，并且剩余类恰为 $3\cdot 19^e\cdot23227^f\cdot4158337^g$，其中 $e,f,g\in\{0,1\}$。因子 68743 被 $p=4158337$ 的一行完全消去。

## 4. 外部构造搜索与可复现命令

在悉尼大学公开的 Magma 计算器 V2.29-10 上，$7:2$ 的 `TwoDescent` 去掉挠平移后的 7 个二覆盖均实际做了 `Points` 搜索，四次模型横坐标高度界 $10^5$，各得零点。改用 `ReturnFourCoverings` 生成 8 个四覆盖，在两个二次曲面的交上以射影坐标高度 $10^4$ 搜索，仅有两个点，二者回到同一个挠点 $(0,0)$。另在本地 PARI 里生成原模型与对偶二同源模型的二覆盖基，极小化、约简并在约简模型上检查横坐标高度至 $10^5$。两侧各有一个基模型返回两个需要另一图的边界点，常规逆变换没有得到可用的椭圆点。代码用已知正对照验证了非零有理点的逆映射，并在发现候选时会再验原六次等式。[外部 Magma 计算器](https://magma.maths.usyd.edu.au/calc/) · [PARI 约简搜索](../computation/search_gaussian_twist_covers.gp)

外部 `ThreeIsogenySelmerGroups` 的类群阶段在未降低证明标准的请求中未返回结果。切换到明示 GRH 的独立诊断后，$7:2$ 的 $E_N,E_{4N},E_{16N^2}$ 两侧 Selmer 群阶分别为 $(1,3),(1,3),(1,27)$。最后一项有仓库中的无条件秩上界 2。结合第四因子，$7:2$ 的 Jacobian 在 GRH 下秩至多 5。其有理 Néron–Severi 秩至少 4，因而有条件地满足二次 Chabauty 的维数不等式。尚未计算高度配对或完整有理点集。$10:9$ 的前两个因子在 GRH 下分别得到 $(3,3),(1,3)$，倒数因子遇到外部内存限制。这些诊断未用于严格排除。[三同源 Selmer 接口](https://docs.magma-maths.org/v2.30-1/ArithmeticGeometry/EllipticCurvesOverQAndNumberFields/mordell-weil.html#three-descent-and-five-descent) · [二次 Chabauty 的维数条件](https://arxiv.org/abs/1705.00401)

```sh
python computation/verify_gaussian_genus_four.py --gp gp
gp -q -f -s 128000000 computation/search_gaussian_twist_covers.gp
```

下列 Magma 片段复现无条件上界与二覆盖搜索。运行公开服务时可分别提交，避免每次 60 秒的限制。

```magma
for n in [90901420383515381331355,2368057310680343879032705,
          -11850187529552588699636141] do
    E := EllipticCurve([Rationals() | 0,-3*n,0,3*n^2,0]);
    r, _, _ := TwoPowerIsogenyDescentRankBound(E : Cutoff := 1);
    print n, r, Order(TorsionSubgroup(E));
end for;

n := 90901420383515381331355;
E := EllipticCurve([Rationals() | 0,-3*n,0,3*n^2,0]);
C := TwoDescent(E : RemoveTorsion := true);
for c in C do
    print #Points(c : Bound := 10^5);
end for;

r, _, _, F := TwoPowerIsogenyDescentRankBound(E : ReturnFourCoverings := true);
print r, #F;
for f in F do
    c := Curve(f);
    P := PointsQI(c, 10^4 : ExactBound := true);
    if #P gt 0 then
        _, m := AssociatedEllipticCurve(c : E := E);
        for p in P do print m(p); end for;
    end if;
end for;
```

五项整数反例尚未找到。
