# 两项六次幂的实二次类群条件

设 $r,s$ 是互素正整数，其中 $r$ 为奇数，$d=r^6+s^6$。由[椭圆商的三次类](mordell_pair_rank.md)，$d$ 非平方，且
$$
\xi=s^3+\sqrt d
$$
在 $K=\mathbb Q(\sqrt d)$ 中不是立方。记 $\epsilon$ 为 $K$ 的一个基本单位。

## 由奇数底数给出一个理想类

$N_{K/\mathbb Q}(\xi)=-r^6$。每个 $p\mid r$ 都是奇素数，满足 $p\nmid s$、$d\equiv s^6\bmod p$，所以在 $K$ 中分裂。两上方素理想中，恰有一个 $\mathfrak p_p$ 整除 $\xi$，因 $2s^3$ 在 $p$ 处是单位。由范数得 $v_{\mathfrak p_p}(\xi)=6v_p(r)$。没有其它素理想整除 $\xi$，故
$$
(\xi)=\mathfrak a^6,\qquad
\mathfrak a=\prod_{p\mid r}\mathfrak p_p^{v_p(r)},\qquad N\mathfrak a=r .
$$
特别地，$[\mathfrak a^2]$ 是类群的一个 3-挠元。如果这个类平凡，则可以写 $\xi=\epsilon^j\gamma^3$，其中 $j=1$ 或 2。这里单位符号可吸收为立方，$j\ne0$ 来自 $\xi$ 本身非立方。在这一情形，$\xi$ 在任何完备化的立方性与 $\epsilon$ 相同。

因此，以下两种情形的任何一种都会强制 **$[\mathfrak a^2]$ 的阶恰为 3**。

1. 对某个 $p\mid s$，$\epsilon$ 在 $p$ 上方非立方。事实上，$\xi$ 在这些完备化总是立方。对奇素数 $p$，$\sqrt d\equiv\pm r^3$，可用 Hensel 引理。对 $p=3$，同余至少到模 9。对 $p=2$，$d\equiv1\bmod8$ 且 $\xi$ 是单位。
2. 对某个 $p\mid r$，满足 $p=3$ 或 $p\equiv1\bmod3$ 且 2 为模 $p$ 非立方，而 $\epsilon$ 在该素数上方为立方。在 $\sqrt d\equiv s^3$ 的分量，$\xi$ 的单位剩余类是 $2s^3$，在 3 处取模 9，因此 $\xi$ 非立方。

在这些分裂素数处，判断 $\epsilon$ 是否立方可使用任一上方素理想，因为两个局部类相乘是其有理范数 $\pm1$，为立方。$\xi$ 的两个局部类也互逆。一般的模立方理想类框架见 [Cohen–Pazuki §4](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)。

## 2-单位与其它特殊单位的位置

若 $d$ 为奇数且 $d\equiv1\bmod9$，则恰一个底数为 3-单位。若 $d$ 为奇数且 $d\equiv1\bmod7$，则恰一个底数为 7-单位。因为 2 在模 7 也不是立方，对任一适用的 $p\in\{3,7\}$，若 $3\nmid h_K$，下表条件必成立。

| $p$ 整除的底数 | 基本单位 $\epsilon$ 在 $p$ 处 |
|---|---|
| 偶数底数 $s$ | 立方 |
| 奇数底数 $r$ | 非立方 |

因此，只从归一化配对和 $d$ 的实二次域，就能在 $3\nmid h_K$ 时判定相应特殊位置是否重合。例如五项 B2 中，唯一奇数项也是唯一 3-单位。它和唯一 7-单位组成的配对要求基本单位在 3 处为立方，在 7 处非立方。B3 对调这两个要求。B4 中，唯一奇数项与 3、7 共同单位组成的那一对要求基本单位在这两处均非立方。若这些条件失败，上述指定的理想平方便给出显式 3-挠类。

例如 $r=3,s=10,d=1000729$。基本单位在两个 3-进完备化都为立方，$\xi=1000+\sqrt{1000729}$ 则都非立方。于是整除 $(\xi)$ 的上方素理想的平方给出一个 3 阶类。PARI/GP 通过类群与单位的无条件核验，得到 $h_K=60$，并核对了该类的阶。[可复算证书](../computation/verify_mordell_pair_rank.gp)。
