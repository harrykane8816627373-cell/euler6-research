# 非对称圆锥曲线的 $7$-adic 刚性、对径族全域排除与实数域一维存在性

> 后续进展见[三进反射](conic_reflection.md)和[全部光滑有理系数圆锥曲线的排除](reflection_closure.md)。本文的实数域构造不受影响。

本报告推进[未证明问题 4](../conjectures/open_conjectures.md)与[定理 R3.1](../theory/round3_conics_and_surface.md)，在不作任何对称假设的前提下建立四维 Calabi–Yau 超曲面 $X_5 : \sum_{i=1}^5 X_i^6 = X_6^6$ 上低次 $\mathbb{Q}$-有理曲线的普遍 $7$-adic 刚性，由此一次性排除全部对径配对及等首项圆锥曲线族；同时以 100 位精度的 Newton–Kantorovich 证书严格证明，同一对径配对族在正实开簇 $U_5(\mathbb{R})$ 上确有一维光滑实圆锥曲线族。全部数值与代数核验由 [verify_asymmetric_conics.py](../computation/verify_asymmetric_conics.py) 生成并保存在 [asymmetric_conics_certificate.json](../computation/data/asymmetric_conics_certificate.json)。

---

## 1. 低次 $\mathbb{Q}$-有理曲线的普遍 $\mathbb{P}^1(\mathbb{F}_7)$ 计数刚性

**定理 1（普遍 $\mathbb{P}^1(\mathbb{F}_7)$ 刚性与 $\mathbb{Z}_7[s,t]$ 提升律）**。设 $X_1(s,t),\dots,X_6(s,t)\in\mathbb{Z}[s,t]$ 为次数 $1\le d\le 7$ 的本原齐次多项式（整体整数内容不被 7 整除，且 $\gcd_{\mathbb{Q}[s,t]}(X_1,\dots,X_6)=1$），满足恒等式
$$\sum_{i=1}^5 X_i(s,t)^6 = X_6(s,t)^6.$$
记 $\bar{X}_i\in\mathbb{F}_7[s,t]$ 为模 7 约化，$m=\#\{1\le i\le 5 : \bar{X}_i\not\equiv 0\}$，$z_6$ 为 $\bar{X}_6$ 在 $\mathbb{P}^1(\mathbb{F}_7)$ 中的互异零点个数。则：

1. $7\nmid X_6$（即 $\bar{X}_6\not\equiv 0$），且
   $$1 \le m \le \left\lfloor \frac{8 - z_6}{8 - d} \right\rfloor.$$
2. 特别地，对任意次数 $d\in\{1,2,3\}$ 的 $\mathbb{Q}$-有理曲线（无需任何对称假设），恒有 **$m=1$**；对任意四次有理曲线（$d=4$），恒有 $m\le 2$，且只要 $\bar{X}_6$ 在 $\mathbb{P}^1(\mathbb{F}_7)$ 有零点（$z_6\ge 1$），便有 $m=1$。
3. 当 $m=1$ 时，重排左侧坐标使 $7\nmid X_1$ 且 $k:=\min_{2\le j\le 5} c_7(X_j)\ge 1$（其中 $c_7$ 为 $\mathbb{Z}_7[s,t]$ 的 $7$-adic 内容）。则存在唯一的六次单位根 $\zeta\in\mu_6(\mathbb{Z}_7)$ 满足
   $$X_1(s,t) \equiv \zeta X_6(s,t) \pmod{7^{6k}} \qquad \text{于 }\mathbb{Z}_7[s,t].$$

**证明**。在 $\mathbb{F}_7$ 中 $x^6\in\{0,1\}$，因左侧仅 5 项（$<7$），在任一点 $P\in\mathbb{P}^1(\mathbb{F}_7)$：若 $\bar{X}_6(P)=0$，则 $\bar{X}_1(P)=\dots=\bar{X}_5(P)=0$；若 $\bar{X}_6(P)\ne 0$，则 $\sum_{i=1}^5 \bar{X}_i(P)^6=1$ 强迫恰有一个 $i$ 使 $\bar{X}_i(P)\ne 0$。

若 $\bar{X}_6\equiv 0$，则每个 $\bar{X}_i$ 在 $\mathbb{P}^1(\mathbb{F}_7)$ 的全部 8 个点取零；因 $d\le 7$，故 $\bar{X}_1=\dots=\bar{X}_6=0$，与整体内容不被 7 整除矛盾。于是 $\bar{X}_6\not\equiv 0$ 且 $m\ge 1$。双计数非零点对 $\{(i,P):\bar{X}_i\not\equiv 0,\ \bar{X}_i(P)\ne 0\}$：按 $P$ 计数，恰好来自 $\bar{X}_6(P)\ne 0$ 的 $8-z_6$ 个点，每点贡献 1；按 $i$ 计数，每个非零 $\bar{X}_i$ 至多有 $d$ 个零点，故至少在 $8-d$ 个点非零。由此即得 $m(8-d)\le 8-z_6\le 8$。

当 $m=1$ 时，由 $X_6^6-X_1^6=\sum_{j=2}^5 X_j^6\equiv 0\pmod{7^{6k}}$，在唯一分解整环 $\mathbb{Z}_7[s,t]$ 中分解 $X_6^6-X_1^6=\prod_{\zeta\in\mu_6(\mathbb{Z}_7)}(X_1-\zeta X_6)$。对任意互异 $\zeta_1,\zeta_2\in\mu_6(\mathbb{Z}_7)$，有 $\zeta_1-\zeta_2\in\mathbb{Z}_7^\times$，故 $X_1-\zeta_1 X_6$ 与 $X_1-\zeta_2 X_6$ 不可能同时被 7 整除（否则 $7\mid X_6$，矛盾）。由 $\mathbb{Z}_7[s,t]$ 中的 Gauss 引理，$c_7(X_6^6-X_1^6)=\sum_{\zeta\in\mu_6(\mathbb{Z}_7)}c_7(X_1-\zeta X_6)\ge 6k$，而和式中至多一项非零，故必对唯一 $\zeta\in\mu_6(\mathbb{Z}_7)$ 有 $c_7(X_1-\zeta X_6)\ge 6k$。$\square$

> **注记**：在实数域 $\mathbb{R}$ 上，奇数次齐次多项式 $X_6(s,t)$ 必有实零点 $P$，在该点 $\sum_{i=1}^5 X_i(P)^6=0$ 强迫六个坐标全为零，与本原性矛盾。因此 $X_5(\mathbb{R})$ 上不存在任何奇数次实有理曲线，$d=2$ 是首个允许实有理曲线的次数。

---

## 2. 任意 $\mathbb{Q}$-有理圆锥曲线的 $7$-adic 赋值落差与对径配对族的全域排除

设 $C\subset X_5$ 为任意定义在 $\mathbb{Q}$ 上的非退化有理圆锥曲线（$d=2$）。因 $X_6(s,t)$ 无实零点，在 $\mathbb{Q}$ 上配方并经线性变换 $(s,t)\mapsto(7^{\lfloor v_7(D)/2\rfloor}u,v)$ 可唯一规范化为
$$X_6(s,t) = s^2 + D t^2, \qquad D = 7^r D_0 \in \mathbb{Q}_{>0},\quad r\in\{0,1\},\quad v_7(D_0)=0,$$
同时用单位 $F\in\mathbb{Z}_7^\times$ 约化使 $X_1,\dots,X_6\in\mathbb{Z}_7[s,t]$ 且 $c_7(X_6)=0$。在平面圆锥 $x^2+Dy^2=z^2$ 的标准有理参数 $(x,y,z)=(s^2-Dt^2,\ 2st,\ s^2+Dt^2)$ 下，每个二次式唯一表为
$$X_i(s,t) = A_i(s^2+Dt^2) + B_i(s^2-Dt^2) + 2C_i st = (A_i+B_i)s^2 + 2C_i st + D(A_i-B_i)t^2.$$

**定理 2（任意 $\mathbb{Q}$-有理圆锥曲线的 $7$-adic 赋值落差）**。按定理 1 取 $7\nmid X_1$、$k=\min_{2\le j\le 5} c_7(X_j)\ge 1$ 与唯一 $\zeta\in\mu_6(\mathbb{Z}_7)$。则对 $r=0$ 与 $r=1$ 两种情形**无条件成立**：
$$A_1 \equiv \zeta \pmod{7^{6k-r}}, \qquad B_1 \equiv 0 \pmod{7^{6k-r}}, \qquad C_1 \equiv 0 \pmod{7^{6k}},$$
$$A_j \equiv B_j \equiv C_j \equiv 0 \pmod{7^k} \qquad (j=2,3,4,5).$$
特别地，$v_7(A_1)=0 < k \le \min_{2\le j\le 5} v_7(A_j)$。

**证明**。比较 $X_1(s,t)\equiv \zeta(s^2+7^r D_0 t^2)\pmod{7^{6k}}$ 的 $s^2,st,t^2$ 系数，得 $A_1+B_1\equiv\zeta\pmod{7^{6k}}$、$2C_1\equiv 0\pmod{7^{6k}}$、$7^r D_0(A_1-B_1)\equiv 7^r D_0\zeta\pmod{7^{6k}}$，由 $2,D_0\in\mathbb{Z}_7^\times$ 即得 $A_1,B_1,C_1$ 的同余式。

对 $j\in\{2,3,4,5\}$，记 $X_j=p_j s^2+q_j st+r_j t^2\in 7^k\mathbb{Z}_7[s,t]$。当 $r=0$ 时，$D=D_0\in\mathbb{Z}_7^\times$，直接由 $7^k\mid p_j,q_j,r_j$ 得 $7^k\mid A_j,B_j,C_j$。当 $r=1$ 时，$r_1=7D_0\zeta+7^{6k}u_1$（$u_1\in\mathbb{Z}_7$），展开得 $r_1^6\equiv 7^6 D_0^6\pmod{7^{6k+5}}$；比较 $\sum_{i=1}^5 X_i^6=X_6^6$ 的 $t^{12}$ 系数得
$$\sum_{j=2}^5 r_j^6 = (7D_0)^6 - r_1^6 \equiv 0 \pmod{7^{6k+5}}.$$
写 $r_j=7^k\tilde{r}_j$（$\tilde{r}_j\in\mathbb{Z}_7$），同除 $7^{6k}$ 得 $\sum_{j=2}^5 \tilde{r}_j^6\equiv 0\pmod{7^5}$。因仅 4 项（$<7$），模 7 强迫 $7\mid\tilde{r}_j$，即 $7^{k+1}\mid r_j=7D_0(A_j-B_j)$，从而 $7^k\mid(A_j-B_j)$。结合 $7^k\mid(A_j+B_j)=p_j$ 与 $7^k\mid 2C_j=q_j$，仍得 $7^k\mid A_j,B_j,C_j$。$\square$

**推论（全部对称与对径配对 $\mathbb{Q}$-有理圆锥曲线的全域排除，结论级别：`excluded_all_coordinate_heights`）**。对**任意正有理数 $D\in\mathbb{Q}_{>0}$**，$X_5$ 上不存在任何满足「$\min_{1\le i\le 5} v_7(A_i)$ 由至少两个坐标共同达到」的 $\mathbb{Q}$-有理圆锥曲线。特别地，以下全部子族在 $\mathbb{Q}$ 上对一切 $D>0$ 均**为空集**：
1. 全部扭转对称圆锥曲线（$A_1=\dots=A_5=0$，恢复[定理 R3.1](../theory/round3_conics_and_surface.md)）；
2. 全部单对径配对圆锥曲线 $(A z+L_1)^6+(A z-L_1)^6+L_2^6+L_3^6+L_4^6=z^6$（以及同号配对 $(A,A,0,0,0)$），无论 $L_1,\dots,L_4$ 为何线性式；
3. 全部双对径配对圆锥曲线 $(A_1 z\pm L_1)^6+(A_2 z\pm L_2)^6+L_3^6=z^6$。

---

## 3. 对比：实数域 $U_5(\mathbb{R})$ 上的一维非对称对径圆锥曲线族

与推论在 $\mathbb{Q}$ 上的全域空集形成鲜明对照，对径配对圆锥曲线在实数域 $U_5(\mathbb{R})$ 上确有光滑一维解族。在单位圆 $x=\cos\theta,y=\sin\theta,z=1$ 上固定 $\mathrm{SO}(2)$ 旋转规范 $C_4=0$，考虑 8 参数的对径配对形式：
$$(A+B_1\cos\theta+C_1\sin\theta)^6+(A-B_1\cos\theta-C_1\sin\theta)^6+(B_2\cos\theta+C_2\sin\theta)^6+(B_3\cos\theta+C_3\sin\theta)^6+(B_4\cos\theta)^6 = 1.$$
因对径反演 $\theta\mapsto\theta+\pi$ 交换前两项且保持后三项的六次幂不变，全部奇谐波恒等消去。在有理参数 $t=\tan(\theta/2)$ 下，12 次多项式 $P(t)=\sum_{k=0}^{12}c_k t^k = \sum_{i=1}^5((A_i+B_i)+2C_i t+(A_i-B_i)t^2)^6-(1+t^2)^6$ 恒满足回文恒等式 $c_{12-k}=(-1)^k c_k$，从而归约为关于 $y=(B_1,C_1,B_2,C_2,B_3,C_3,B_4)\in\mathbb{R}^7$ 的 **7 个精确六次多项式方程** $F_A(y)=(c_0,\dots,c_6)=0$（自由参数为 $A$）。

**定理 3（实一维非对称圆锥曲线族的 Kantorovich 严格存在性）**。在 $A=4/5$ 与 $A=41/50$ 处，利用 100 位小数精度精确牛顿迭代与解析 Jacobi 矩阵 $J=D_y F_A(y_0)$、精确四次多项式上界估计 Lipschitz 常数 $L\ge\sup_{u,v\in\overline{B}_\infty(y_0,10^{-20})}\|D_y F_A(u)-D_y F_A(v)\|_\infty/\|u-v\|_\infty$，得到下表中的 Newton–Kantorovich 严格认证：

| 固定有理参数 $A$ | 13 项多项式最大残差 | $\det(J)$ | $\beta\ge\|J^{-1}\|_\infty$ | $\eta\ge\|J^{-1}F_A(y_0)\|_\infty$ | $L$ 上界 | $h=\beta L\eta$ | 认证唯一根球半径 $2\eta$ | $U_5(\mathbb{R})$ 最小坐标见证 | 五线性式最小叉积模 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $4/5$ | $4.00\times 10^{-100}$ | $-8.851\times 10^9$ | $0.4018$ | $9.19\times 10^{-102}$ | $8903.91$ | $3.29\times 10^{-98}\ll\tfrac12$ | $1.84\times 10^{-101}$ | $0.6250$（$\theta\approx 2.513$） | $0.3001$ |
| $41/50$ | $2.29\times 10^{-100}$ | $-3.349\times 10^9$ | $0.4734$ | $3.84\times 10^{-102}$ | $8042.58$ | $1.46\times 10^{-98}\ll\tfrac12$ | $7.68\times 10^{-102}$ | $0.6059$（$\theta\approx 2.513$） | $0.2679$ |

由 Newton–Kantorovich 定理与隐函数定理，在 $A=4/5$ 与 $A=41/50$ 附近均存在唯一解析分支 $A\mapsto y^*(A)$ 精确满足 $F_A(y^*(A))=0$；五个线性式在 $\theta\approx 2.513$ 的开弧上同时大于 $0.60\gg 2\eta$（取合适符号后全为正），且两两线性无关（叉积模 $>0.26$）。由此严格证明 $U_5(\mathbb{R})$ 上存在真正非对称、非退化的光滑一维实圆锥曲线族，而该族的全部正定二次扭转在 $\mathbb{Q}$ 上均因定理 2 的 $7$-adic 赋值落差而被彻底排除。

---

## 4. 复算与剩余开放范围

从仓库根目录运行（启用 Python 断言，仅需 Python + SymPy + NumPy + SciPy + mpmath）：

```sh
python computation/verify_asymmetric_conics.py
```

脚本验证：
1. 穷举 $\mathbb{F}_7^5$ 核验 $\sum_{i=1}^5 x_i^6\in\{0,1\}\pmod 7$ 唯一性及 $k=7$ 正对照（$7\cdot 1^6\equiv 0\pmod 7$）；
2. 校验 $\mu_6(\mathbb{Z}/7^6\mathbb{Z})$ 的 6 个元素两两模 7 差为单位，以及 $r\in\{0,1\}$ 与 $D_0\in\{1,\dots,6\}$ 的全部系数同余式；
3. 在 100 位小数精度下完成 $A=4/5,41/50$ 的 Newton–Kantorovich 存在性、$U_5(\mathbb{R})$ 正弧段与线性无关性认证，写出 [asymmetric_conics_certificate.json](../computation/data/asymmetric_conics_certificate.json)。

**仍开放的边界**：对于 $\mathbb{Q}$-有理圆锥曲线（$d=2$），定理 2 尚未排除「唯一一个 $A_1$ 满足 $v_7(A_1)=0$ 而其余四个 $A_j$ 满足 $v_7(A_j)\ge 1$ 且不成对」的完全无对称假设情形（注：80 位精度全局数值优化在 30 次随机初值中仅找到对径配对支，未发现非对径实圆锥曲线）。对于 $d=4$ 的四次有理曲线，当 $\bar{X}_6$ 在 $\mathbb{P}^1(\mathbb{F}_7)$ 无根时定理 1 仍允许 $m=2$。
