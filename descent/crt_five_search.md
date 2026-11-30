# 五项原方程的 CRT 直接搜索

本轮按 $1\le f\le250000$ 搜索本原正整数解，包含重复加数和[全部五种整除分支](../theory/elementary_and_global_constraints.md#推论-2五分支划分及-k--3-4-5-的严格区分)。$f$ 的六次幂等于正数之和时，每个加数底数均严格小于 $f$。任意非本原解清除公因子后会进入较小的本原区间，因此该范围内也没有非本原正整数解。

对每个与 42 互素的 $f$，把左侧唯一的 7 进单位记为 $a$。令 $\zeta$ 走模 $7^6$ 的六个六次单位根。所有可行的 $a$ 都出现在 $a\equiv\zeta f\pmod{7^6}$ 的等差数列上。对 2、3，若由 $a$ 占据唯一单位的位置，则检验 $a\equiv\pm f\pmod{32}$ 或 $a\equiv\pm f\pmod{243}$。其余单位位置由 CRT 合并这些同余和对应的整除性生成。设 $b,c$ 是除 $a$ 外被选中的单位位置，按分支可有零个、一个或两个，则其余加数均为 42 的倍数，搜索归约为

$$\frac{f^6-a^6-\sum_{x\in\{b,c\}\text{ 已选}}x^6}{42^6}=u_1^6+\cdots+u_m^6,\qquad m\in\{2,3,4\},\quad u_i>0.$$

二项查有序表，允许两底数相等。三项枚举首项并查二项。四项做有序二项表的双指针和。小模数掩码从实际二项表生成。散列位图只有在对应位为零时跳过，命中的位都继续比对精确整数，散列碰撞只增加查询。三、四项还可剥去各 $p^6$ 因子后检查模 $8,9,7$ 的单位项数。单次幂和差值均用 128 位整数。

| 分支 | 通过首轮筛的 $(f,a)$ | 进入普通项求和的余数个数 |
| --- | ---: | ---: |
| B1 | 186 | 186 |
| B2 | 77904 | 907188 |
| B3 | 8693 | 848850 |
| B4 | 1581 | 749646 |
| B5 | 77904 | 946674745 |

共处理 71428 个与 42 互素的 $f$，生成 421199 对满足模 $7^6$ 条件的 $(f,a)$。B5 在二项模筛前检查了 3725810865 个达到大小条件的余数。全部分支零命中。

独立的 Python 程序直接枚举底数，对 $59951\le f\le60000$ 及 $249981\le f\le250000$ 核对了各分支和模筛计数。C++ 自检另有二、三、四项的精确求和正对照、超 64 位二项值，以及对 CRT 和模 $7^6$ 根的直接枚举对照。若以后找到六元组，Python 入口复用 `certify_candidate` 以任意精度约本原并核验。

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Wconversion computation/search_crt_five.cpp -o search_crt_five
./search_crt_five --selftest
./search_crt_five 1 250000 > crt_five_250000.json
./search_crt_five 59951 60000 > crt_five_audit_window.json
python computation/verify_crt_five.py crt_five_audit_window.json --audit-window
./search_crt_five 249981 250000 > crt_five_audit_high.json
python computation/verify_crt_five.py crt_five_audit_high.json --audit-window
```

这是原五项方程的本轮有限搜索范围。[Resta 与 Meyrignac 的 2003 年论文](https://www.ams.org/mcom/2003-72-242/S0025-5718-02-01445-X/S0025-5718-02-01445-X.pdf)另报告了当时六项搜索在 $f<730000$ 的记录。仓库的[文献复核](../literature/literature_review.md)尚未从原文确认该搜索对五项补零情形的覆盖。
