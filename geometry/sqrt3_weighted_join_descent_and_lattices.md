# $\mathbb{Z}[\sqrt{3}]$ 唯一分解下降、11 条全局无阻勾股拼接的百亿至万亿格搜索与 $(3,42)$ 十亿指标窗

后续实、虚二次联筛及支撑素数判据已全高度排除下文名单中的四条紧凑权数，余七条大权数。[最新证书与定向圆锥起点库](weighted_join_support_and_oriented_norms.md)

本报告接续[左右六次类联筛与两个处处局部勾股拼接](weighted_local_joins_and_triangle_square_norms.md)以及[单平方与单立方的同余数构造](unified_square_cube_seeds.md)。主要推进包括：

1. 建立并机器认证针对加权勾股六次曲线 $c^6+M s^6=3K^2 z^6$ 的 **$\mathbb{Z}[\sqrt{3}]$ 唯一分解全局下降定理**及每个素因子 $q\mid K$ 处的 $O(\log q)$ 闭式特征判据，**在任意坐标高度全数关闭** [triangle_norm_seed_matches.json](../computation/data/triangle_norm_seed_matches.json) 中的全部 5 条种子匹配记录（包含此前未决的两条处处局部可解曲线），明确归结为全局 Hasse 原理失效与认证支撑素数局部障碍。
2. 将下降与 32 核 C++17 OpenMP Gauss 约化子格搜索相结合，在 **61,806,968** 组去重种子–勾股配对（两批次原始累计 61,942,016 组，共享 12 个 $r\le 26$ 素数种子）中筛出 551 条去重处处局部可解曲线，全高度关闭其中 540 条，并构造出 **11 条全局通过 $\mathbb{Z}[\sqrt{3}]$ 下降的勾股拼接**（7 条大素数 $P$ 高斯范数种子 + 4 条仅 15–17 位紧凑多素数 $M$ 种子），累计遍历 **6,492,773,590** 个约化格向量，分别搜至 $\max(|u|,|v|)\le 2\times 10^{11}$ 与 $10^{12}$。
3. 用 C++17 周期同余筛将 $965:504$ 仅余轨道 $(3,42)$ 的双臂奇指标窗推进至 **$10^9$**（覆盖 $2.5\times 10^{17}$ 对奇指标），全部 7,104 个幸存对由独立除法多项式与赋值读数关闭（`undecided = 0`）。

所有计算均为纯 Python + SymPy + C++17 独立复算（不依赖 PARI/GP），均包含带分母正对照；**五项正整数反例仍未找到**。

---

## 1. $\mathbb{Z}[\sqrt{3}]$ 唯一分解下降定理与闭式 $O(\log q)$ 特征判据

设 $M=2\prod_{j=1}^r P_j^{e_j}$（其中 $P_j\equiv 1\pmod{12}$ 为互异素数，$1\le e_j\le 5$），$K\ge 1$ 为无立方因子奇数且 $\gcd(6,K)=1$。考虑加权勾股六次方程的本原正整数解 $(c,s,z)\in\mathbb{Z}_{>0}^3$（$\gcd(c,s,z)=1$）：
$$c^6 + M s^6 = 3 K^2 z^6.$$
（若 $q\mid\gcd(M,K)$ 且 $v_q(M)=2e$、$v_q(K)=e\in\{1,2\}$，则 $q^{2e}\mid c^6\implies q\mid c$，写 $c=q c_1$ 并同除 $q^{2e}$ 化为 $q^{6-2e}c_1^6 + M' s^6 = 3 (K')^2 z^6$，满足 $\gcd(6M',K')=1$ 且 $q\nmid s z$，在 $\mathbb{Z}[\sqrt{3}]$ 中对应实部 $X=q^{3-e}c_1^3$，附带模 $q$ 实部为零与虚部为立方条件。）下设 $\gcd(6M,K)=1$。

**定理 1（$\mathbb{Z}[\sqrt{3}]$ 唯一分解下降）**。设 $(c,s,z)$ 为上述方程的本原正整数解。则：

1. **互素与赋值刚性**：$2,3,P_j\nmid c$，$2,3\nmid s$，$2,P_j\nmid z$，且 $\gcd(c,s)=\gcd(c,K)=\gcd(c,z)=1$；若 $M\equiv 2\pmod 9$ 则 $3\nmid z$，若 $M\equiv 8\pmod 9$ 则 $3\mid z$。
2. **欧几里得整环唯一分解**：记 $\alpha_\pm = c^3 \pm \sqrt{3}\,K z^3 \in \mathbb{Z}[\sqrt{3}]$（范数欧几里得 PID，基本单位 $\varepsilon=2+\sqrt{3}$ 范数为 $+1$，分歧素元 $\mathfrak{p}_2=1+\sqrt{3}$ 范数为 $-2$，每个 $P_j\equiv 1\pmod{12}$ 分裂为 $P_j=\varpi_j\bar{\varpi}_j=a_j^2-3b_j^2$）。则 $\frac{\alpha_+}{1+\sqrt{3}}$ 与 $\frac{\alpha_-}{1-\sqrt{3}}$ 互素，从而存在符号 $\delta\in\{\pm 1\}$、单位指数 $k\in\{0,\dots,5\}$、朝向 $\sigma\in\{\pm 1\}^r$ 与 $\beta=u+v\sqrt{3}\in\mathbb{Z}[\sqrt{3}]$，满足
   $$c^3 + \sqrt{3}\,K z^3 = \delta\,\gamma\,(u+v\sqrt{3})^6, \qquad \gamma = \varepsilon^k (1+\sqrt{3})\prod_{j=1}^r (a_j + \sigma_j b_j\sqrt{3})^{e_j},$$
   且 $\gcd(u,v)=1$、$u+v$ 为奇数、$3\nmid u$、$|u^2-3v^2|=s$。
3. **素因子 $q\mid K$ 处的 $O(\log q)$ 闭式必要条件**：因 $q\mid K$ 强制 $\operatorname{Im}_{\sqrt{3}}(\gamma\beta^6)\equiv 0\pmod q$ 且 $\operatorname{Re}_{\sqrt{3}}(\gamma\beta^6)\equiv\delta c^3\in(\mathbb{F}_q^\times)^3$：
   - 若 $\left(\frac{3}{q}\right)=-1$（惰性素数 $q\equiv 5,7\pmod{12}$）：在循环群 $\mathbb{F}_{q^2}^\times\cong(\mathbb{Z}[\sqrt{3}]/(q))^\times$ 中，$(\mathbb{F}_{q^2}^\times)^6$ 的指数为 $6$，而 $(\mathbb{F}_q^\times)^3$ 的指数为 $(q+1)\gcd(3,q-1)$；因 $6\mid(q+1)\gcd(3,q-1)$，恒有 $(\mathbb{F}_q^\times)^3\subseteq(\mathbb{F}_{q^2}^\times)^6$。由此若 $\gamma\beta^6\in(\mathbb{F}_q^\times)^3$ 则必 $\gamma\in(\mathbb{F}_{q^2}^\times)^6$；反之若 $\gamma=\alpha^6\in(\mathbb{F}_{q^2}^\times)^6$，取 $\beta=\alpha^{-1}$ 即得 $\gamma\beta^6=1\in(\mathbb{F}_q^\times)^3$。故存在非零 $(u,v)\pmod q$ 当且仅当 $\gamma^{(q^2-1)/6}\equiv 1\pmod q$（与 $(u,v)$ 无关！）。
   - 若 $\left(\frac{3}{q}\right)=+1$（分裂素数 $q\equiv 1,11\pmod{12}$，取 $s_3^2\equiv 3\pmod q$，记 $g_\pm = \gamma_0 \pm \gamma_1 s_3\pmod q$）：存在非零 $(u,v)\pmod q$ 当且仅当 $g_+g_-\not\equiv 0\pmod q$、$(g_-/g_+)^{(q-1)/\gcd(6,q-1)}\equiv 1\pmod q$ 且 $g_+^{(q-1)/\gcd(3,q-1)}\equiv 1\pmod q$。
4. **素因子 $P_j\mid M/2$ 处的立方特征条件**：在 $\varpi_{j,\sigma_j}$ 与其共轭 $\bar{\varpi}_{j,\sigma_j}$ 处，即使 $P_j\mid s$ 仍有 $\bar{\varpi}_{j,\sigma_j}\nmid\beta$ 且 $P_j\nmid cz$，故恒满足 $(-\sqrt{3}_{\varpi_j}K)^{(P_j-1)/3}\equiv 1\pmod{P_j}$、$(\gamma_{\bar\varpi_j}/2)^{(P_j-1)/3}\equiv 1\pmod{P_j}$ 与 $(\gamma_{\bar\varpi_j}/(2\sqrt{3}_{\bar\varpi_j}K))^{(P_j-1)/3}\equiv 1\pmod{P_j}$。

上述闭式判据已在 [certify_sqrt3_weighted_joins.py](../computation/certify_sqrt3_weighted_joins.py) 中对全部素数 $5\le q<80$ 与 $\mathbb{P}^1(\mathbb{F}_q)$ 穷举逐一交叉核验无误，并通过整解正对照 $(c,s,z,K,P)=(1,1,1,85,10837)$ 与真分母正对照 $(1,1,7,85,1275021037)$。

---

## 2. 上轮 5 条种子匹配记录的全高度结案（`5/5 excluded_all_coordinate_heights`）

对[上轮种子匹配证书](../computation/data/triangle_norm_seed_matches.json)中的全部 5 条记录执行 $\mathbb{Z}[\sqrt{3}]$ 下降与认证素因子复核，结果保存在 [sqrt3_weighted_join_closure.json](../computation/data/sqrt3_weighted_join_closure.json)：

| 种子编号 | $M$ 规模 | 左侧目标 | 结案方法 | 结论级别 | 关键见证 |
| ---: | --- | --- | --- | --- | --- |
| 24 | $1800598915117443269376129988226$（$P=M/2$ 经 Lucas $p-1$ 认证素数） | 勾股 $(2915,2916)$，$K=842448924955$ | $\mathbb{Z}[\sqrt{3}]$ 全局唯一分解下降 | `excluded_all_coordinate_heights`（全局 Hasse 原理失效） | 24 类全军覆没：模 27 排除 8 类，惰性范数环面 $q=5$ 排除 8 类，$q=17$ 排除 8 类（共享亏格 2 曲线有 8/12 符号约化类存活） |
| 24 | 同上（$\varpi = 967133112182119 + 108084841860996\sqrt{3}$） | 勾股 $(4621,4640)$，$K=545940323101055$ | $\mathbb{Z}[\sqrt{3}]$ 全局唯一分解下降 | `excluded_all_coordinate_heights`（全局 Hasse 原理失效） | 24 类全军覆没：模 27 排除 8 类，$q=5$ 排除 8 类，$q=29$ 排除 8 类 |
| 108 | 186 位 | 一般三项 $(2245,1050,1680)$ | 认证支撑素数局部障碍 | `excluded_all_coordinate_heights` | 认证素因子 $p=704269$（$v_p(M)=1$），`fails_at(R, M, 704269) == True` |
| 114 | 195 位 | 勾股 $(1372,2155)$ | 认证支撑素数局部障碍 | `excluded_all_coordinate_heights` | 认证素因子 $p=452893360009$（$v_p(M)=1$，181 位余因子亦素），`fails_at == True` |
| 116 | 195 位（同 114） | 勾股 $(1372,2155)$ | 认证支撑素数局部障碍 | `excluded_all_coordinate_heights` | 同上，$p=452893360009$ 局部排除 |

由此完全关闭上轮遗留的两个处处局部可解权数（无需再对它们的严格秩 1 椭圆商寻点，因为加权六次曲线本身在任意高度无有理点）。

---

## 3. 构造 11 条全局 $\mathbb{Z}[\sqrt{3}]$ 无阻勾股拼接与 C++17 约化格搜索

反向利用定理 1：若某对 $(M,K)$ 在全部完备域可解且至少存在一个通过模 27、全部 $q\mid K$、全部 $P_j\mid M/2$ 及 $p<200$ 良素数的类 $\gamma$，则条件 $K\mid\operatorname{Im}_{\sqrt{3}}(\gamma(u+v\sqrt{3})^6)$ 在 $\mathbb{Z}^2$ 上定义一组精确的二维子格（每个 $q^e\parallel K$ 贡献 2 或 6 个射影根；特别地当 $5\parallel K$ 且过 5 处筛时，$\mathbb{P}^1(\mathbb{F}_5)$ 全部 6 个方向均为根，故 $5$ 不缩小子格，行列式为 $K/5$）。经中国剩余定理合并与 Gauss 格约化后，由 32 核 C++17 OpenMP 引擎 [search_sqrt3_join_lattices.cpp](../computation/search_sqrt3_join_lattices.cpp) 在整盒 $\max(|u|,|v|)\le B$ 中遍历全部子格向量，并用 14 个 $p\equiv 1\pmod 3$ 良素数查找表快速过滤，再对幸存向量用任意精度检验实部、虚部是否同时为精确立方并用 `certify_candidate` 验收。

### 端到端正对照验证

- **素数 $P$ 端到端 C++ 正对照**（[construct_unobstructed_sqrt3_joins.py](../computation/construct_unobstructed_sqrt3_joins.py)）：真实有理分母解 $c=622309, s=11, z=400003, K=85, P=25041958444867139600165372952397$ 经 $\mathbb{Z}[\sqrt{3}]$ 下降、6 个子格构建与 C++ 搜索，精确找回 $(u,v)=(-1,2)$。
- **多素数 $M$ 端到端 C++ 正对照**（[search_compact_sqrt3_joins.py](../computation/search_compact_sqrt3_joins.py)）：3 素数分解 $M=2\cdot 61\cdot 13297\cdot 2388732387712637804389$、$c=496577, s=11, z=100141, K=85$ 经多素数下降与 C++ 搜索，精确找回两个共轭解 $(u,v)=(-1,2)$ 与 $(-4,3)$。
- 另有 [search_sqrt3_join_lattices.cpp](../computation/search_sqrt3_join_lattices.cpp) 内置 `--selftest` 斜格盒枚举完备性对照（170 点与暴力枚举完全一致）。

### 两批系统扫描汇总（全部在 $n\le 30{,}000$ 的 11,254 个容许勾股立方类上匹配）

| 扫描批次与种子池 | 种子数 | 检验配对数 | 处处局部可解 | $\mathbb{Z}[\sqrt{3}]$ 全高度关闭 | 全局无阻配对 | 约化子格总数 | 搜索界 $B=\max(\|u\|,\|v\|)$ | 累计遍历格向量 | 精确立方解 / 反例 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 批次 A：素数 $P=M/2$ 高斯范数种子（$r\le 240$） | 457 | 5,143,078 | 164 | 157 | **7** | 33,216（14 个非共轭类） | $2\times 10^{11}$ | 5,182,282,570 | 0 / 0 |
| 批次 B：紧凑多素数种子（整 $d=1,v_0\le 600$；分母 $5,13,17$ 配因子；合数 `materialize` $r\le 26$，$\omega(M/2)\le 4$） | 5,047 | 56,798,938 | 401 | 397（含共享素数 $q=13$ 一例） | **4** | 5,568（全部 16 个符号约化类） | $10^{12}$ | 1,310,491,020 | 0 / 0 |
| **去重合并**（扣除 12 个共享 $r\le 26$ 素数种子） | **5,492** | **61,806,968** | **551** | **540** | **11** | **38,784** | — | **6,492,773,590** | **0 / 0** |

> 注：（1）两批次共享 12 个 $r\le 26$ 的素数 $P$ 种子，对应 135,048 组重叠配对与 14 组重叠处处局部可解配对（在两批次中均已由 $\mathbb{Z}[\sqrt{3}]$ 下降关闭）；11 条无阻拼接、38,784 个约化子格与 6,492,773,590 个遍历向量两批次完全互不相交。（2）批次 B 中唯一的共享素数局部可解对 $(145,517)/1\times(1499,10976)$ 满足 $v_{13}(M)=2,v_{13}(K)=1$，经约去 $13^2$ 后的共享素数 $\mathbb{Z}[\sqrt{3}]$ 下降全部 48 个符号约化类被关闭（模 27 排 32 类、$q=122719577$ 排 8 类、$q=5$ 排 8 类），零跳过、零未决。

### 11 条全局无阻勾股拼接明细（结论级别：有限盒内无命中，全局仍开放）

| 批次 | 种子（$u_0,v_0,d$ 或 $H=(r,s)$） | $M$ 位数 | 勾股目标 $(m,n)$ | $K$ | 存活类（符号约化） | 单类子格数 | 子格行列式 | 搜索界 $B$ | 累计访问向量 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | $H=(112,59)$，$d=16025$ | 51 | $(5076,5419)$ | $147366231124607795$ | 4/12 | 48 | $2.947\times 10^{16}$ | $2\times 10^{11}$ | 260,575,363 |
| A | $H=(194,103)$，$d=48245$ | 57 | $(343,5948)$ | $68932851038074115$ | 4/12 | 288 | $1.379\times 10^{16}$ | $2\times 10^{11}$ | 3,342,384,175 |
| A | $H=(161,158)$，$d=50885$ | 57 | $(9261,12196)$ | $45029091879891635335$ | 4/12 | 288 | $9.006\times 10^{18}$ | $2\times 10^{11}$ | 5,116,563 |
| A | $H=(217,106)$，$d=58325$ | 58 | $(7244,7587)$ | $830497458555052205$ | 4/12 | 144 | $1.661\times 10^{17}$ | $2\times 10^{11}$ | 138,711,227 |
| A | $H=(228,109)$，$d=63865$ | 59 | $(1593,19772)$ | $129936932257297103245$ | 4/12 | 5,184 | $2.599\times 10^{19}$ | $2\times 10^{11}$ | 31,933,775 |
| A | $H=(208,201)$，$d=83665$ | 60 | $(4192,13453)$ | $6174407310060243155$ | 4/12 | 10,368 | $1.235\times 10^{18}$ | $2\times 10^{11}$ | 1,343,358,920 |
| A | $H=(234,193)$，$d=92005$ | 61 | $(5375,14636)$ | $765403055248776547$ | 4/12 | 288 | $7.654\times 10^{17}$ | $2\times 10^{11}$ | 60,202,547 |
| B | $(205,277)/1$（3 素因子） | **15** | $(4663,13924)$ | $65053473194075347045$ | 4/48 | 48 | $1.301\times 10^{19}$ | $10^{12}$ | 29,514,011 |
| B | $(149,319)/1$（4 素因子） | **16** | $(10976,29875)$ | $6922772197516833293$ | 4/96 | 864 | $6.923\times 10^{18}$ | $10^{12}$ | 998,444,404 |
| B | $(65,337)/1$（2 素因子） | **16** | $(10636,21949)$ | $1381981830274448119235$ | 4/24 | 192 | $2.764\times 10^{20}$ | $10^{12}$ | 5,557,051 |
| B | $(515,559)/1$（3 素因子） | **17** | $(5940,12239)$ | $41591817494608325615$ | 4/48 | 288 | $8.318\times 10^{18}$ | $10^{12}$ | 276,975,554 |

完整数据保存在 [unobstructed_sqrt3_joins.json](../computation/data/unobstructed_sqrt3_joins.json) 与 [compact_sqrt3_joins.json](../computation/data/compact_sqrt3_joins.json)。批次 B 的 4 条紧凑 $M$ 拼接将参数规模压缩了 35–45 个数量级且已覆盖全部 4 个存活符号约化类至 $|u|,|v|\le 10^{12}$（对应 $s=|u^2-3v^2|\le 3\times 10^{24}$），可作为后续在更高高度或椭圆商上寻点的最优先目标。

---

## 4. $965:504$ 唯一剩余轨道 $(3,42)$ 推进至双臂奇指标 $10^9$

对 $965:504$ 的 45 种 Cayley 奇倍轨道搭配，此前 44 种已全高度关闭，唯一余下的 $(3,42)$ 在[上轮证书](unified_square_cube_seeds.md#4-继续筛-965504-的真六次配对轨道)中查至双奇指标 $3\times 10^6$。

本轮在 [search_cayley_3_42_sparse.cpp](../computation/search_cayley_3_42_sparse.cpp) 与 [extend_cayley_3_42.py](../computation/extend_cayley_3_42.py) 中，保持原精确基模 $L_{\text{base}}=93360$（720 个剩余类）、$15987\mid j$、$73$ 处条件与 $v_{13}(i)-v_{13}(j)\equiv 1\pmod 3$ 不变，并在 C++17 OpenMP 中并入 19 条独立周期过滤器（含 4 个新增深度 2 素数 $53,109,137,157$）：

- **3M 回归交叉对照**：复跑 $B=3\times 10^6$，原 `refine_cayley_support.sparse_window(3_000_000, 3)` 的 9 对幸存者在新过滤器下全部落网且每对均通过独立精确赋值复核。
- **$B=10^9$ 完整窗口结果**（结论级别：双奇指标 $1\le i,j\le 10^9$ 全排除；因 $10^9 < 24,919,699,047$（4621 分歧门槛）且 $10^9 < 3\cdot 73^5$，该窗在奇指标上无遗漏）：
  - 右臂过 73 筛选的指标数：10,282；
  - 过基模与 13 处条件的总对数：1,872,953,826（C++17 用时 1.19 秒）；
  - 过 19 条周期筛与深度素数筛的幸存对数：7,104；
  - Python 独立除法多项式终筛（素数上限 100,000，精度 3，用时 17.35 秒）：**全部 7,104 对关闭，`undecided = 0`**；
  - 最大见证素数为 $p=23473$，对应指标 $(803134371,519209799)$；全量 7,104 条见证的 SHA-256 摘要及分布统计保存在紧凑证书 [cayley_3_42_extended.json](../computation/data/cayley_3_42_extended.json)（8.9 KB）。

---

## 5. 复算命令

从仓库根目录执行（先编译两份 C++17 OpenMP 程序至临时目录，再运行 Python 证书脚本，启用断言）：

```sh
g++ -O3 -std=c++17 -fopenmp computation/search_sqrt3_join_lattices.cpp -o /tmp/search_sqrt3_join_lattices
/tmp/search_sqrt3_join_lattices --selftest
g++ -O3 -std=c++17 -fopenmp computation/search_cayley_3_42_sparse.cpp -o /tmp/search_cayley_3_42_sparse

python computation/certify_sqrt3_weighted_joins.py
python computation/construct_unobstructed_sqrt3_joins.py --exe /tmp/search_sqrt3_join_lattices --r-bound 240 --n-bound 30000 --lattice-bound 200000000000
python computation/search_compact_sqrt3_joins.py --exe /tmp/search_sqrt3_join_lattices --v0-bound 600 --r-bound 26 --n-bound 30000 --lattice-bound 1000000000000
python computation/extend_cayley_3_42.py --exe /tmp/search_cayley_3_42_sparse --bound 1000000000 --finish-primes 100000
```
