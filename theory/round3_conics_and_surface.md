# 第三轮定理：扭转对称有理圆锥曲线的全域不存在性与分支 1 对角曲面 $2a^6+2b^6+c^6=f^6$ 的符号锁定律

本文件记录第三轮攻关的两项严格定理（均已由 `computation/verify_round3.py` 独立验证）。

---

## 定理 R3.1（$X_5$ 上一切扭转对称 $\mathbb{Q}$-有理圆锥曲线的完全不存在性）[已严格证明]

对**任意正整数 $D \in \mathbb{Z}_{>0}$**，不存在任何有理数 $B_1, \dots, B_5, C_1, \dots, C_5 \in \mathbb{Q}$ 满足恒等式

$$\sum_{k=1}^{5} (B_k x + C_k y)^6 = (x^2 + D y^2)^3.$$

特别地，第二轮发现的 $X_5$ 上 2 维非旋转对称实圆锥曲线簇（反极五次式空间 $\ker(M_{\mathrm{ap}, 5})$）以及其全部正定二次扭转均**不含任何 $\mathbb{Q}$-有理点**。

### 证明
1. **排除奇次 7-adic 赋值**：记 $r = v_7(D)$。比较 $y^6$ 系数得 $\sum_{k=1}^5 C_k^6 = D^3$。由于 $z^6 \in \{0, 1\} \pmod 7$ 且项数 $5 < 7$，对任意非零向量 $(C_1, \dots, C_5) \in \mathbb{Q}^5$，令 $v = \min_k v_7(C_k)$，则提取 $7^{6v}$ 后剩余和模 7 落在 $\{1, 2, 3, 4, 5\} \not\ni 0$，从而 $v_7(\sum_{k=1}^5 C_k^6) = 6v \equiv 0 \pmod 6$。因此 $3r \equiv 0 \pmod 6 \implies r = 2m$ 必为偶数。
2. **去分母与 $7 \nmid F$**：作变量代换 $y \mapsto y / 7^m$，将 $D$ 化为 $D_0 = D / 7^{2m}$（满足 $7 \nmid D_0$）。令 $B_k = b_k/F, C_k = c_k/F$（$b_k, c_k, F \in \mathbb{Z}$，$\gcd(b_1, \dots, c_5, F) = 1$），得整数多项式恒等式
   $$\sum_{k=1}^{5} (b_k x + c_k y)^6 = F^6 (x^2 + D_0 y^2)^3 \qquad (\forall x, y \in \mathbb{Z}).$$
   若 $7 \mid F$，分别代入 $(x, y) = (1, 0)$ 与 $(0, 1)$，由模 7 下 5 个 $\{0, 1\}$ 之和为 0 必全为 0，推得 $7 \mid b_k$ 且 $7 \mid c_k$（$\forall k$），与本原性矛盾。故 $7 \nmid F$，从而 $F^6 \equiv 1 \pmod 7$。
3. **模 7 二次非剩余障碍**：因 $7 \nmid D_0$，非退化二元二次型 $x^2 + D_0 y^2$ 在 $\mathbb{F}_7$ 上必取到某个二次非剩余 $u \in \{3, 5, 6\} \pmod 7$（具体见证对：对 $D_0 \equiv 1, 2, 3, 4, 5, 6 \pmod 7$，分别取 $(x, y) = (1,2), (1,1), (0,1), (1,1), (0,1), (0,1)$ 均得 $u \in \{3, 5, 6\}$）。对该整数对 $(x, y)$，右侧满足
   $$F^6 (x^2 + D_0 y^2)^3 \equiv 1 \cdot u^3 \equiv -1 \equiv 6 \pmod 7,$$
   但左侧为 5 个六次幂之和，模 7 只能落在 $\{0, 1, 2, 3, 4, 5\}$ 中，矛盾！ $\square$

> **锐利性注记**：对 $k = 6$，6 个 $\{0, 1\}$ 之和模 7 可以取到 $6$，因此上述障碍在 $k = 5$ 处恰为锐利边界。

---

## 定理 R3.2（分支 1 对角曲面 $S : 2a^6 + 2b^6 + c^6 = f^6$ 的赋值刚性与模 4 符号锁定律）[已严格证明]

设 $(a, b, c, f) \in \mathbb{Z}_{>0}^4$ 为 $2a^6 + 2b^6 + c^6 = f^6$ 的本原正整数解，记 $g = \gcd(f, c)$，$f_0 = f/g$，$c_0 = c/g$，并记 $f_0^6 - c_0^6 = F_1 F_2 F_3 F_4$（$F_1 = f_0 - c_0, F_2 = f_0 + c_0, F_3 = f_0^2 + f_0 c_0 + c_0^2, F_4 = f_0^2 - f_0 c_0 + c_0^2$）。则：
1. **$a \neq b$ 与强化 2-adic/3-adic 刚性**：由定理 R2.1 知 $a \neq b$；由于 $42 \mid a, b$ 且 $f^6 - c^6 = 2(a^6 + b^6)$，有 $2^7 \mid (f^6 - c^6)$，强化为 **$c \equiv \pm f \pmod{64}$**；同时由定理 5 知 $v_3(a^6 + b^6) \equiv 0 \pmod 6$，结合 $v_3(f^6 - c^6) = v_3(f^2 - c^2) + 1$ 推得 **$v_3(f^2 - c^2) \equiv 5 \pmod 6$**。
2. **$q \equiv 3 \pmod 4$ 素因子的全域六次幂刚性**：$g = \gcd(f, c)$ 不含任何 $q \equiv 3 \pmod 4$ 的素因子（从而 $g \equiv 1 \pmod 4$，$f \equiv f_0 \pmod 4$）；且对一切素数 $q \equiv 3 \pmod 4$（$q \neq 3$）及全部四个因子 $F_1, F_2, F_3, F_4$，均有 **$v_q(F_i) \equiv 0 \pmod 6$**。
3. **模 4 符号锁定律**：记 $\varepsilon_2 \in \{+1, -1\}$ 为满足 $64 \mid (f_0 - \varepsilon_2 c_0)$ 的唯一符号，$\varepsilon_3 \in \{+1, -1\}$ 为满足 $243 \mid (f_0 - \varepsilon_3 c_0)$ 的唯一符号。则：
   $$f \equiv 1 \pmod 4 \iff \varepsilon_2 = \varepsilon_3, \qquad f \equiv 3 \pmod 4 \iff \varepsilon_2 = -\varepsilon_3.$$

### 证明
1. $42 \mid a, b \Rightarrow 2^6 \mid (a^6+b^6) \Rightarrow 2^7 \mid (f^6 - c^6)$。因 $f, c$ 均为奇数，$f^4+f^2c^2+c^4$ 为奇数且 $f-c, f+c$ 恰有一者 $v_2 = 1$，故另一者 $v_2 \ge 6$，即 $c \equiv \pm f \pmod{64}$。3-adic 刚性直接由定理 5（$v_3(a^6+b^6) \equiv 0 \pmod 6$）与引理 1（$v_3(f^4+f^2c^2+c^4)=1$）推出。
2. 若 $q \equiv 3 \pmod 4$ 整除 $g = \gcd(f, c)$，则 $q \mid (a^6+b^6) = (a^3)^2 + (b^3)^2 \Rightarrow q \mid a, b$，与本原性矛盾。故 $g$ 的素因子全 $\equiv 1 \pmod 4$（$2 \nmid f$），从而 $g \equiv 1 \pmod 4$。因 $F_1, F_2, F_3, F_4$ 除 $\{2, 3\}$ 外两两互素，且对 $q \equiv 3 \pmod 4$ 恒有 $v_q(2(a^6+b^6)) \equiv 0 \pmod 6$，故每个 $F_i$ 满足 $v_q(F_i) \equiv 0 \pmod 6$。
3. 令 $F_{\text{small}} = f_0 + \varepsilon_2 c_0$（满足 $v_2(F_{\text{small}}) = 1$），$F_{\text{big}} = f_0 - \varepsilon_2 c_0$（满足 $64 \mid F_{\text{big}}$）。由于 $F_{\text{big}} + F_{\text{small}} = 2 f_0$，有 $F_{\text{small}}/2 \equiv f_0 \pmod{32}$，特别地 $F_{\text{small}}/2 \equiv f_0 \equiv f \pmod 4$。另一方面，写 $F_{\text{small}} = 2 \cdot 3^{s} \cdot M$（$\gcd(M, 6) = 1$，$M > 0$）。由第 2 条，$M$ 的每个 $q \equiv 3 \pmod 4$ 素因子均以 6 的倍数次幂（偶次幂）出现，故 $M \equiv 1 \pmod 4$。
   - 若 $\varepsilon_2 = \varepsilon_3$，则 $3 \mid F_{\text{big}}$，从而 $3 \nmid F_{\text{small}}$（$s = 0$），故 $f \equiv F_{\text{small}}/2 = M \equiv 1 \pmod 4$。
   - 若 $\varepsilon_2 = -\varepsilon_3$，则 $3 \mid F_{\text{small}}$，且由第 1 条知 $s = v_3(F_{\text{small}}) \equiv 5 \pmod 6$ 为奇数，故 $3^s \equiv 3 \pmod 4$，从而 $f \equiv F_{\text{small}}/2 = 3^s M \equiv 3 \pmod 4$。 $\square$
