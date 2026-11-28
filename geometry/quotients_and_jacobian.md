# 曲线 $C_D: u^6 + v^6 = D$ 的低亏格商曲线、Jacobian 完整分解与椭圆曲线平方类对应

> 此稿是来稿中的首轮推导。低亏格商格的完整范围、未列的商、单乘积覆盖的亏格以及三同源的方向均以 [本轮商曲线目录](quotient_catalogue.md) 为准。下文列出的十个微分拉回及其秩已经重新验证。

固定五项方程中的三个变量，令 $D = f^6 - x^6 - y^6 - z^6 > 0$，原方程化为平面光滑六次曲线的仿射整点问题：

$$C_D : u^6 + v^6 = D w^6 \subset \mathbb{P}^2_{\mathbb{Q}}, \qquad g(C_D) = \frac{(6-1)(6-2)}{2} = 10.$$

本文件给出部分低亏格商、$\mathrm{Jac}(C_D)$ 的 10 维 $\mathbb{Q}$-同源分解，以及原变量与 $E_{-432D^2}: Y^2 = X^3 - 432D^2$ 之间的平方类对应。有关全体商的范围和精确证书见上方链接。

---

## 1. 自同构群与低亏格商曲线格

在 $\bar{\mathbb{Q}}$ 上，$\mathrm{Aut}_{\bar{\mathbb{Q}}}(C_D)$ 包含阶为 $72$ 的子群（由 $\mu_1(u:v:w)=(\zeta_6 u:v:w)$、$\mu_2(u:v:w)=(u:\zeta_6 v:w)$ 和 $\tau(u:v:w)=(v:u:w)$ 生成）。尽管 $\mu_1, \mu_2$ 定义在 $\mathbb{Q}(\zeta_3)$ 上，但任何 $\mathrm{Gal}(\bar{\mathbb{Q}}/\mathbb{Q})$-不变子群 $H$ 均给出定义在 $\mathbb{Q}$ 上的商曲线 $C_D / H$：

### (a) 亏格 0 商曲线（圆锥曲线）
- $H = \mu_3 \times \mu_3$（阶 9）：映射 $(u, v) \mapsto (u^3, v^3)$ 给出 $X^2 + Y^2 = D$（亏格 0）。由此直接得出 $D$ 必为两平方和（任何 $q \equiv 3 \pmod 4$ 整除 $D$ 至偶次幂，实际上由定理 5 至 $6$ 的倍数次幂）。

### (b) 亏格 4 商曲线（Riemann–Hurwitz 验证）
- $H = \langle (u, v) \mapsto (u, -v) \rangle$（阶 2，6 个分支点 $v=0$）：$2(10)-2 = 2(2g'-2) + 6 \Rightarrow g' = 4$，方程 $u^6 + t^3 = D$（$t = v^2$）。
- $H = \langle (u, v) \mapsto (-u, -v) \rangle$（阶 2，6 个分支点 $w=0$）：$g' = 4$，方程 $1 + x^6 = D z^3$（$x = v/u, z = w^2/u^2$）。
- $H = \langle \tau \rangle$（阶 2，6 个分支点 $u=v$）：$g' = 4$。
- $H_6 = \langle (u, v) \mapsto (\zeta_3 u, \zeta_3^2 v) \rangle$（阶 3，**无分支点**！）：$18 = 3(2g' - 2) \Rightarrow g' = 4$。其不变量为 $p = uv, a = u^3, b = v^3$，满足 $(a+b)^2 = D + 2p^3$ 与 $(a-b)^2 = D - 2p^3$，是两条椭圆曲线的 $(2, 2)$-纤维积！

### (c) 三族亏格 2 双椭圆商曲线及其 Jacobian 分解 [已严格证明]

1. **第一族（提示词中的 $C_D^{(2,a)}$）**：商群 $\langle (u, v) \mapsto (u, \zeta_3 v) \rangle$（阶 3，6 个分支点 $v=0$，故 $18 = 3(2g'-2) + 6 \cdot 2 \Rightarrow g' = 2$）：
   $$C_D^{(2,a)} : y^2 = D - x^6, \qquad (u, v) \mapsto (x, y) = (u, v^3).$$
   它是双椭圆曲线，带两个对合：
   - $\iota_1(x, y) = (-x, y)$：商曲线为 $y^2 = D - t^3$（$t = x^2$）。令 $X_1 = -t = -u^2, Y_1 = y = v^3$，得
     $$E_D^{(1)} : Y_1^2 = X_1^3 + D.$$
   - $\iota_2(x, y) = (-x, -y)$：不变量 $s = 1/x^2, w = y/x^3$ 满足 $w^2 = D s^3 - 1$。乘以 $D^2$ 并令 $X_2 = D/u^2, Y_2 = D v^3/u^3$，得
     $$E_{-D^2} : Y_2^2 = X_2^3 - D^2.$$
   因此 $\mathrm{Jac}(C_D^{(2,a)})$ 在 $\mathbb{Q}$ 上 $(2, 2)$-等ogeny分解为：
   $$\mathrm{Jac}(C_D^{(2,a)}) \sim_{\mathbb{Q}} E_D^{(1)} \times E_{-D^2}.$$
   （交换 $u \leftrightarrow v$ 得到对称的第二套映射，贡献第二个拷贝。）

2. **第二族 $C_D^{(2,b)}$**：商群 $\langle (u, v) \mapsto (\zeta_3 u, \zeta_3 v) \rangle$（阶 3，6 个分支点 $w = 0$，$g' = 2$）：
   $$C_D^{(2,b)} : Y^2 = D(1 + x^6), \qquad (u, v) \mapsto (x, Y) = \left(\frac{v}{u}, \frac{D}{u^3}\right).$$
   其两个双椭圆对合 $(x, Y) \mapsto (-x, \pm Y)$ 均映射到同一条椭圆曲线（$y^2 = x^3 + 1$ 的 $D$-二次扭转）：
   $$E_{D^3} : Y_3^2 = X_3^3 + D^3, \qquad (u, v) \mapsto \left(\frac{D v^2}{u^2}, \frac{D^2}{u^3}\right) \text{ 与 } \left(\frac{D u^2}{v^2}, \frac{D^2}{v^3}\right).$$
   从而 $\mathrm{Jac}(C_D^{(2,b)}) \sim_{\mathbb{Q}} E_{D^3}^2$。

3. **第三族 $C_D^{(2,c)}$**：由 $Z = u^6 - v^6$，$p = uv$ 满足 $Z^2 = D^2 - 4p^6$（亏格 2）：
   - 对合 $(p, Z) \mapsto (-p, Z)$ 给出 $(4Z)^2 = (-4p^2)^3 + 16 D^2$，即
     $$E_{16D^2} : Y_5^2 = X_5^3 + 16 D^2, \qquad (u, v) \mapsto \bigl(-4 u^2 v^2,\; 4(u^6 - v^6)\bigr).$$
   - 对合 $(p, Z) \mapsto (-p, -Z)$ 给出 $(D^2 Z/p^3)^2 = (D^2/p^2)^3 - 4 D^4$，即
     $$E_{-4D^4} : Y_6^2 = X_6^3 - 4 D^4, \qquad (u, v) \mapsto \left(\frac{D^2}{u^2 v^2},\; \frac{D^2(u^6 - v^6)}{u^3 v^3}\right).$$
   从而 $\mathrm{Jac}(C_D^{(2,c)}) \sim_{\mathbb{Q}} E_{16D^2} \times E_{-4D^4}$。

4. **由 $H_6$ 纤维积得到的第四条曲线 $E_{4D}$**：
   从 $(u^3 \pm v^3)^2 = D \pm 2(uv)^3$ 乘以 4 得：
   $$E_{4D} : Y_4^2 = X_4^3 + 4D, \qquad P_{\pm} = \bigl(\pm 2uv,\; 2(u^3 \pm v^3)\bigr).$$

---

## 2. 定理 6（$\mathrm{Jac}(C_D)$ 的完整 10 维 $\mathbb{Q}$-等ogeny分解）[已严格证明 & 已精确计算验证]

记 $E_k: y^2 = x^3 + k$。在 $C_D: u^6 + v^6 = D$ 上，全纯 1-形式空间 $H^0(C_D, \Omega^1)$ 以 $\omega_{i,j} = u^i v^j \frac{du}{v^5}$（$i, j \ge 0, i+j \le 3$）为基（维数 $10$）。上述 10 个态射拉回不变微分 $\frac{dX}{2Y}$ 的精确系数如下（由 `computation/verify_all.py` 符号计算验证）：

| 编号 | 目标椭圆曲线 | 态射 $(u, v) \mapsto (X, Y)$ | 拉回 $\phi^*(\frac{dX}{2Y}) / (\frac{du}{v^5})$ |
| :---: | :--- | :--- | :--- |
| 1 | $E_D : y^2 = x^3 + D$ | $(-u^2,\; v^3)$ | $-u v^2$ |
| 2 | $E_D : y^2 = x^3 + D$ | $(-v^2,\; u^3)$ | $u^2 v$ |
| 3 | $E_{-D^2} : y^2 = x^3 - D^2$ | $(D/u^2,\; D v^3/u^3)$ | $-v^2$ |
| 4 | $E_{-D^2} : y^2 = x^3 - D^2$ | $(D/v^2,\; D u^3/v^3)$ | $u^2$ |
| 5 | $E_{D^3} : y^2 = x^3 + D^3$ | $(D v^2/u^2,\; D^2/u^3)$ | $-v$ |
| 6 | $E_{D^3} : y^2 = x^3 + D^3$ | $(D u^2/v^2,\; D^2/v^3)$ | $u$ |
| 7 | $E_{4D} : y^2 = x^3 + 4D$ | $(2uv,\; 2(u^3 + v^3))$ | $\frac{1}{2}(-u^3 + v^3)$ |
| 8 | $E_{4D} : y^2 = x^3 + 4D$ | $(-2uv,\; 2(u^3 - v^3))$ | $\frac{1}{2}(u^3 + v^3)$ |
| 9 | $E_{16D^2} : y^2 = x^3 + 16D^2$ | $(-4u^2 v^2,\; 4(u^6 - v^6))$ | $u v$ |
| 10 | $E_{-4D^4} : y^2 = x^3 - 4D^4$ | $(D^2/(u^2 v^2),\; D^2(u^6-v^6)/(u^3 v^3))$ | $1$ |

这 10 个多项式在 10 维空间 $\mathrm{Span}\{u^i v^j : i+j \le 3\}$ 中**线性无关（秩 $= 10$）**。因此，在 $\mathbb{Q}$ 上成立完整等ogeny分解（与 [Newton & Rouse (2022)](https://arxiv.org/html/2101.09390v2) Section 5 完全吻合）：

$$\mathrm{Jac}(C_D) \sim_{\mathbb{Q}} E_D^2 \times E_{-D^2}^2 \times E_{D^3}^2 \times E_{4D}^2 \times E_{16D^2} \times E_{-4D^4}.$$

由于两条 $j = 0$ 椭圆曲线 $E_{k_1}, E_{k_2}$ 在 $\mathbb{Q}$ 上等ogeny当且仅当 $k_1/k_2 \in (\mathbb{Q}^\times)^6 \cup (-27)(\mathbb{Q}^\times)^6$，对一般 $D$（非特殊幂类），这 6 条椭圆曲线在 $\mathbb{Q}$ 上**两两非等ogeny**。

---

## 3. 原始变量、$E_{-432D^2}$ 有理点与平方类约束的严格对应 [已严格证明]

令 $A = u^2, B = v^2$，则 $A^3 + B^3 = D$ 与椭圆曲线 $E_{-432D^2} : Y^2 = X^3 - 432 D^2$ 通过以下互逆双有理映射同构：

$$X = \frac{12 D}{A + B}, \qquad Y = \frac{36 D (A - B)}{A + B} \quad \Longleftrightarrow \quad A = \frac{36 D + Y}{6 X}, \qquad B = \frac{36 D - Y}{6 X}.$$

1. **与分解表第 9 项的精确关系**：标准 3-等ogeny $y^2 = x^3 + k \to Y^2 = X^3 - 27k$ 作用于 $E_{16D^2}$ 得到 $-27 \cdot (16 D^2) = -432 D^2$，故 **$E_{-432D^2}$ 与 $E_{16D^2}$ 在 $\mathbb{Q}$ 上 3-等ogeny**（其微分拉回为 $\frac{1}{3} u v$，恰为第 9 项的 $1/3$）。同时，$E_{-432D^2}$ 与 $E_{-D^2}$ 在 $\mathbb{Q}$ 上**不等ogeny**（因 $-432/(-1) = 432 = 2^4 \cdot 3^3$ 及 $432/(-27) = -16$ 均非有理六次幂）。
2. **双平方类约束的精确表述**：一个非无穷远有理点 $(X, Y) \in E_{-432D^2}(\mathbb{Q})$（$X \neq 0$）提升回 $C_D(\mathbb{Q})$ 的有理点 $(u, v)$，当且仅当以下两个有理数同时属于平方类 $(\mathbb{Q}^\times)^2$：
   $$6 X (36 D + Y) = (6 X u)^2 \in (\mathbb{Q}^\times)^2, \qquad 6 X (36 D - Y) = (6 X v)^2 \in (\mathbb{Q}^\times)^2.$$
3. **乘积约束的几何化（自动回到 $E_{-D^2}$ 的 3-等ogeny曲线）**：将上述两式相乘并代入 $Y^2 = X^3 - 432 D^2$，得
   $$A B = \frac{1296 D^2 - Y^2}{36 X^2} = \frac{1728 D^2 - X^3}{36 X^2} = (u v)^2 \iff 1728 D^2 - X^3 = (6 X u v)^2.$$
   令 $Z = X / 12 = \frac{D}{u^2 + v^2} = u^4 - u^2 v^2 + v^4$，除以 $1728 = 12^3$ 得：
   $$D^2 - Z^3 = 3 (Z u v)^2.$$
   再令 $X_3 = -3 Z$，$Y_3 = 9 Z u v$，即得 $Y_3^2 = X_3^3 + 27 D^2$，它恰是 $E_{-D^2}: y^2 = x^3 - D^2$ 的 3-等ogeny对偶曲线！换言之，两个平方类约束的乘积并非独立于 $\mathrm{Jac}(C_D)$ 的神秘条件，而是恰好刻画了曲线 $C_D$ 经由 $E_{-432D^2}$ 与 $E_{-D^2}$ 的耦合。
