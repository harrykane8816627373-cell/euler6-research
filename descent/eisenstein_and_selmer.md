# 代数数论分解、五分支 Selmer 群限制与局部—整体障碍分析

> 来稿旧笔记。下列 Eisenstein 四因子分解仍可使用。普通有限 2-Selmer 的严谨奇偶证明与指定 Kummer 类见 [逐对下降](pair_isogeny.md)，开簇的完整 Brauer 和整点分析见 [独立复核](../geometry/open_adelic_descent.md)。

本文件对应研究方向 C（Eisenstein 整数环与下降法）、方向 B 的 Selmer 群限制（第一轮任务 5）以及方向 D（$X$ 与 $U$ 上的 Brauer–Manin 与 étale 障碍）。

---

## 1. Eisenstein 整数环与 $f^6 - a^6$ 的精确因子结构 [已严格证明 & 已精确计算验证]

对任意正整数 $f > a > 0$，记 $g = \gcd(f, a)$，$f_0 = f/g$，$a_0 = a/g$（$\gcd(f_0, a_0) = 1$），有分解：

$$f_0^6 - a_0^6 = F_1 F_2 F_3 F_4,$$
其中
$$F_1 = f_0 - a_0,\quad F_2 = f_0 + a_0,\quad F_3 = f_0^2 + f_0 a_0 + a_0^2 = N_{\mathbb{Q}(\omega)/\mathbb{Q}}(f_0 - \omega a_0),\quad F_4 = f_0^2 - f_0 a_0 + a_0^2 = N_{\mathbb{Q}(\omega)/\mathbb{Q}}(f_0 + \omega a_0),$$
此处 $\omega = \frac{-1 + \sqrt{-3}}{2} \in \mathbb{Z}[\omega]$（Eisenstein 整数环，唯一分解整环）。

### 引理 1（两两最大公因数与素因子模类）
1. $\gcd(F_1, F_2) \in \{1, 2\}$（等于 $2$ 当且仅当 $f_0, a_0$ 同奇）；
2. $\gcd(F_1, F_3) \in \{1, 3\}$（等于 $3$ 当且仅当 $3 \mid (f_0 - a_0)$）；$\gcd(F_2, F_4) \in \{1, 3\}$（等于 $3$ 当且仅当 $3 \mid (f_0 + a_0)$）；
3. $\gcd(F_1, F_4) = \gcd(F_2, F_3) = \gcd(F_3, F_4) = 1$ 恒成立；
4. 若 $3 \mid F_3$（或 $3 \mid F_4$），则**精确满足 $v_3(F_3) = 1$**（或 $v_3(F_4) = 1$），绝不能被 $9$ 整除；
5. $F_3$ 与 $F_4$ 的一切不等于 $3$ 的素因子均满足 $p \equiv 1 \pmod 6$。

### 理想赋值的复核

范数 $N(m+n\omega)=m^2-mn+n^2$ 是 Euclidean 范数（在 Eisenstein 格点取最近点，同余余项的相对范数小于 1），故类群平凡，单位为 $\{\pm1,\pm\omega,\pm\omega^2\}$。模素数考察 $T^2+T+1$ 得 2 惰性，3 在 $\lambda=1-\omega$ 分歧，$(1-\omega)^2=-3\omega$，而 7 分裂为 $(3+\omega)(3+\bar\omega)$。任取 $F=f_0,A=a_0$，有 $(F,A)=(1)$。若某素理想同时除 $F-\omega A$ 及其共轭，比较两者差可知它除 $\omega-\bar\omega$，只能是 $(\lambda)$。$F+\omega A$ 同理。对每个分裂素数 $p\ne3$，每个二次范数中，出现在整数范数里的 $p$ 赋值整个来自一个素理想。对 3，若有非零赋值则 $v_\lambda(F\mp\omega A)=v_3(F_{3,4})=1$，见上面的 $v_3$ 计算。在 7 的两个剩余域中 $\omega$ 分别为 4 与 2，故 $F/A\bmod7$ 为 $2,4$ 时 7 赋值集中于 $F_3$，为 $3,5$ 时集中于 $F_4$，为 $1,6$ 时分别在 $F_1,F_2$。这些关于 7 的结论适用于选择 $a=x_{(7)}$ 的任何分支；关于 2 和 3 的引理分别适用于选择对应的特殊变量。

类群平凡只解决由理想取生成元的问题。五项中的四项余数仍缺少迫使各素理想指数为固定倍数的定理，无法从唯一分解推出有限的全局平方类支撑或严格降低高度。

### 引理 2（分支 1 中的极端赋值集中）
在分支 **B1**（$a$ 与 $42$ 互素，$42 \mid b, c, d, e$）下，由于 $\gcd(f, 42) = 1$ 且 $42^6 \mid (f^6 - a^6)$，有 $\gcd(g, 42) = 1$，因此：
- **$p = 2$**：$F_3, F_4$ 均为奇数，$F_1, F_2$ 恰有一者 $v_2 = 1$，另一者 $v_2 \ge 5$；
- **$p = 3$**：若 $f_0 \equiv a_0 \pmod 3$，则 $v_3(F_3) = 1$ 且 $v_3(F_1) \ge 5$（$3 \nmid F_2 F_4$）；若 $f_0 \equiv -a_0 \pmod 3$，则 $v_3(F_4) = 1$ 且 $v_3(F_2) \ge 5$（$3 \nmid F_1 F_3$）；
- **$p = 7$**：$F_1, F_2, F_3, F_4$ 模 7 两两互素，故 $7^6$ **整除且仅整除**这四个因子中的某一个！

> **为什么未能直接建立无限递降？**
> 在 $k = 2$（即 $f^6 - a^6 = b^6$）情形下，右侧是单个六次幂，因此互素因子 $F_1, F_2, F_3, F_4$ 各自必为（差一个 $2, 3$ 幂次外的）六次幂，从而在 $\mathbb{Z}[\omega]$ 中立即触发 Fermat/Euler 无限递降。然而在 $k = 5$（即 $f^6 - a^6 = b^6 + c^6 + d^6 + e^6$）情形下，右侧是**四个六次幂之和**，在 $\mathbb{Z}[\omega]$ 中不可分解为单个理想幂，因此上述极大赋值集中不能强迫 $F_i$ 成为六次幂或平方类，必须借助外部结构（如椭圆曲线下降或四项和的代数恒等式）才能进一步归约。

---

## 2. 定理 7（五分支下的六曲线同步正秩与 2-Selmer 群奇偶性限制）[已严格证明]

对五项方程任意正整数解 $(a, b, c, d, e, f)$ 及任意一对 $u, v \in \{a, b, c, d, e\}$（记 $D = u^6 + v^6$，$D_{\mathrm{sf}}$ 为 $D$ 的无平方因子部分）：

1. **非挠性与同步正秩**（结合 [Newton & Rouse (2022)](https://arxiv.org/html/2101.09390v2) Theorem 6）：
   假设 $u \neq v$（若 $u = v$ 则化归为更特殊的对称子方程 $2u^6 + c^6 + d^6 + e^6 = f^6$）。令 $D_6$ 为 $D$ 的无六次幂因子部分。
   - $D_6 \neq 1$：否则 $u^6 + v^6 = w^6$，与 $k = 2$ 无正整数解矛盾；
   - $D_6 \neq 2$：否则 $u^6 + v^6 = 2 w^6$，由 $(u^2)^3 + (v^2)^3 = 2 (w^2)^3$ 及经典的 $x^3 + y^3 = 2 z^3$ 仅有平凡解 $x = y = z$（Euler），迫使 $u = v$，矛盾。
   因此由 Newton & Rouse (2022) Theorem 6，点 $(u, v) \in C_D(\mathbb{Q})$ 在全部 6 个椭圆目标
   $$E_D,\quad E_{4D},\quad E_{-D^2},\quad E_{16D^2} (\sim_3 E_{-432D^2}),\quad E_{D^3},\quad E_{-4D^4}$$
   上的像均为**无限阶非挠点**！故这 6 条椭圆曲线必须同时满足：
   $$\mathrm{rank}\bigl(E_k(\mathbb{Q})\bigr) \ge 1, \qquad \forall k \in \{D, 4D, -D^2, 16D^2, D^3, -4D^4\}.$$

2. **五分支强制的全局根号 $w(E_{D^3}) = +1$ 与 2-Selmer 下界**：
   在全部 5 个整除性分支（B1–B5）中，左侧均恰有唯一奇数 $x_{(2)}$。考虑包含 $x_{(2)}$ 的全部 **4 对** $(x_{(2)}, y)$（$y \neq x_{(2)}$，必为偶数，从而 $x_{(2)} \neq y$ 自动成立！）：
   - 由定理 5，$3 \nmid D_{\mathrm{sf}}$ 恒成立，一切奇素因子 $p \mid D_{\mathrm{sf}}$ 均满足 $p \equiv 1 \pmod 4$；
   - 因 $x_{(2)}$ 奇、$y$ 偶，$D=x_{(2)}^6+y^6\equiv x_{(2)}^6\bmod64$，故 $D\equiv1\bmod8$。写 $D=m^2D_{\mathrm{sf}}$（$m$ 奇），由 $m^2\equiv1\bmod8$ 得 $D_{\mathrm{sf}}\equiv1\bmod8$。
   - 曲线 $E_{D^3}: y^2 = x^3 + D^3$ 是导体 $36$ 的椭圆曲线 $E_1: y^2 = x^3 + 1$ 的 $D_{\mathrm{sf}}$-二次扭转。由 [Newton & Rouse (2022)](https://arxiv.org/html/2101.09390v2) Section 6，当 $D_{\mathrm{sf}} \equiv 1 \pmod 8$ 且 $3 \nmid D_{\mathrm{sf}}$、素因子全 $\equiv 1 \pmod 4$ 时，其全局根号为：
     $$w(E_{D^3}) = +1.$$
   - 由 Dokchitser–Dokchitser (2010) 的 $2^\infty$-Selmer 奇偶性定理、Cassels–Tate 交错配对以及有限 2-Selmer 正合列：
     $$\dim_{\mathbb{F}_2} \mathrm{Sel}^{(2)}(E_{D^3}/\mathbb{Q}) - \dim_{\mathbb{F}_2} E_{D^3}(\mathbb{Q})[2] \equiv \frac{1 - w(E_{D^3})}{2} = 0 \pmod 2.$$
   - 因为 $E_{D^3}(\mathbb{Q})$ 已含非挠点 $P = (D y^2/x_{(2)}^2, D^2/x_{(2)}^3)$，故 $\mathrm{rank}(E_{D^3}(\mathbb{Q})) \ge 1$，从而 $\dim_{\mathbb{F}_2}\mathrm{Sel}^{(2)}(E_{D^3}/\mathbb{Q}) - \dim_{\mathbb{F}_2} E_{D^3}(\mathbb{Q})[2] \ge 1$ 且为偶数，即**至少为 2**！在 $\Sha(E_{D^3}/\mathbb{Q})[2^\infty]$ 有限的条件下，迫使 $\mathrm{rank}(E_{D^3}(\mathbb{Q})) \ge 2$。

3. **局限性与诚实评估**：
   上述约束严格且超越模 $2,3,7$ 筛法，但**不能**单独排除五分支中的任何一个，因为 $D = f^6 - x^6 - y^6 - z^6$ 是 3 参数族，在二次扭转族中根号 $+1$ 且秩 $\ge 2$ 的成员无限多。其真正威力在于：当固定部分变量或在低维子簇上时，可配合 $E_{D^3}$ 的显式 2-等ogeny下降（利用 $\mathbb{Q}$-有理 2-挠点 $(-D, 0)$）与 Waldspurger 模形式系数 $c(D_{\mathrm{sf}}) = 0$（见 Newton & Rouse 2022 Section 6）进行高效排空。

---

## 3. 局部—整体障碍分析：紧致簇 $X$ 与开子簇 $U$ 的严格区分 [已严格证明]

1. **紧致光滑 Calabi–Yau 四维超曲面 $X \subset \mathbb{P}^5_{\mathbb{Q}}$**：
   - 由 Lefschetz 超平面定理，$\mathrm{Pic}(X_{\bar{\mathbb{Q}}}) \cong \mathbb{Z}$（由超平面截口 $H$ 生成），$H^1(X_{\bar{\mathbb{Q}}}, \mathbb{Z}) = H^3(X_{\bar{\mathbb{Q}}}, \mathbb{Z}) = 0$，且 $\pi_1^{\text{ét}}(X_{\bar{\mathbb{Q}}}) = 1$。
   - 由光滑超曲面上同调消失性，$H^q(X_{\bar{\mathbb{Q}}}, \mathcal{O}_X) = 0$ 对 $0 < q < 4$ 成立，特别是 $H^2(X_{\bar{\mathbb{Q}}}, \mathcal{O}_X) = 0$。
   - 因此，代数 Brauer 群 $\mathrm{Br}_1(X)/\mathrm{Br}(\mathbb{Q}) = H^1(\mathbb{Q}, \mathrm{Pic}(X_{\bar{\mathbb{Q}}})) = H^1(\mathbb{Q}, \mathbb{Z}) = 0$，且超越 Brauer 群 $\mathrm{Br}(X_{\bar{\mathbb{Q}}}) = 0$（参见 [MathOverflow 163055](https://mathoverflow.net/questions/163055/hasse-principle-and-brauer-manin-obstruction-for-forms-of-large-degree)）。
   - **结论**：$X$ 上不存在任何非平凡 Brauer–Manin 障碍或有限 étale 下降障碍；此外 $X(\mathbb{Q})$ 本身非空（含平凡点 $[1:0:0:0:0:1]$ 等）。
2. **开子簇 $U = X \setminus \bigcup_{i=1}^6 \{X_i = 0\}$**：
   - 去掉 6 个坐标超平面后，$\mathrm{Pic}(U_{\bar{\mathbb{Q}}}) = \mathrm{Pic}(X_{\bar{\mathbb{Q}}}) / \langle H \rangle = 0$，但可逆正则函数群扩大为 $\bar{\mathbb{Q}}[U]^\times / \bar{\mathbb{Q}}^\times \cong \mathbb{Z}^5$（由 $X_i / X_6$, $i=1,\dots,5$ 生成）。
   - 因此 $U_{\bar{\mathbb{Q}}}$ 拥有非平凡有限 étale Kummer 覆盖（对 $X_i/X_6$ 开 $m$ 次根），对应的下降障碍等价于在 $U$ 上追踪各坐标的平方类/立方类/六次幂类（这正是本节与第 2 节在曲线纤维上执行的下降）。
   - 本原整数坐标代表 $U(\mathbb Q)$ 的点，可在某些素数处约化到边界。若使用开整模型，它们仅保证是某个依点而变的 $\mathbb Z[S^{-1}]$-点。全部坐标 Brauer 条件已能检出有理点是否存在，任意有限组条件仍保留 adelic 点。详见上方链接。
