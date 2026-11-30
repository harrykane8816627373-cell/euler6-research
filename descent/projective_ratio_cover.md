# 射影局部图与两项六次和的整数格搜索

设第一层给出正有理余数 $D$。写潜在右侧为 $D=x^6(r^6+s^6)$，其中 $x>0$ 有理，$r\ge s>0$ 为互素整数。用 $H=r$ 衡量比例高度。下文的格搜索从 $H\ge4001$ 开始，因此只需枚举 $r>s$。高度 4000 内的结果见[上一轮六次幂类匹配](../geometry/gaussian_ratio_lattices.md#匹配独立生成的比例与余数)。

## 每个素数的两种局部图

令 $p\ge5$，$e=v_p(D)\bmod6$，$u=p^{-v_p(D)}D$。若右侧能补全，$r^6+s^6$ 的赋值模 6 必为 $e$，其归一化单位在 $\mathbb F_p^\times/(\mathbb F_p^\times)^6$ 中必须和 $u$ 同类。

- 若 $p\nmid s$，看斜率 $\rho=r/s$。普通图要求 $\rho^6+1\ne0\bmod p$，此时必须有 $e=0$，且 $\rho^6+1$ 与 $u$ 同类。
- 若 $p\mid s$，本原性给出 $p\nmid r$，普通图还容许 $s\equiv0\pmod p$，条件是 $e=0$ 且 $u$ 的单位类为 1。
- 相消图来自 $\rho^6=-1\bmod p$，且 $r,s$ 都是单位。若 $e>0$，要求 $r-\rho s\equiv0\pmod{p^e}$，其中 $\rho$ 是提升后的根。若 $e=0$，相消要求正赋值被 6 整除，故取模 $p^6$。这张图保留到更深精度的可能性，单位类留到枚举后检验。

若 $p\equiv3\bmod4$，不存在 $-1$ 的六次根。因为 $r^6+s^6=(r^3)^2+(s^3)^2$ 且 $r,s$ 互素，这样的素数不能整除右侧的本原和。找到 $e\ne0$ 的一个此类素数就能排除该余数的所有比例高度。对有限域普通图为空的分裂素数仍须查相消图。

## 合并格与逐余数控制工作量

对选出的若干素数，每个局部分支是 $r-\rho s\equiv0\pmod q$ 或 $s\equiv0\pmod p$。将有限斜率用 CRT 合为 $r\equiv R s\pmod M$，无穷斜率合为 $s\equiv0\pmod N$。$M,N$ 互素，交集由 $(M,0),(RN,N)$ 张成，行列式为 $MN$。因为各素数的整个局部图都保留，所选条件取交集后仍覆盖所有潜在比例。遗漏某个素数只是放宽必要条件。程序按局部图的 $\sum 1/q$ 排序选择素数，在格数上限内整张图加入。

约简基 $a,b$ 给出最短向量下界。若 $\lVert a\rVert^2>2H^2$，整个格在高度盒中无候选。否则对 $(r,s)=ma+nb$，用逆矩阵直接界住 $m,n$。把两个系数区间长度相乘，再对各格求和，得到枚举工作量的整数上界。对每个余数二分选择预算内能覆盖的最大高度。进入该区间后枚举全部本原比，检验其余局部类，有匹配才检查精确六次方商。预算压低的区间逐项记录，格下界和有限搜索分别记账。

## 复算

```sh
python computation/search_projective_ratio_cover.py --selftest
python computation/search_projective_ratio_cover.py --trial-bound 100000 --height 1000000 --floor 4001 --max-lattices 216 --row-budget 20000 --report projective_ratio_778.json
python computation/search_projective_ratio_cover.py --height 1000000 --max-lattices 2048 --row-budget 120000 --retry-from projective_ratio_778.json --report projective_ratio_focus_163.json
python computation/search_projective_ratio_cover.py --height 10000 --max-lattices 4096 --row-budget 1800000 --retry-from projective_ratio_778.json --retry-from projective_ratio_focus_163.json --report projective_ratio_floor_12.json
```

默认重建上一轮的 778 个余数。已有精确余数缓存时，可用 `--candidates PATH` 读取旧审计工具的 `(seed,multiple,coordinates,residual)` JSON 格式。读取时复核四坐标与余数恒等式，结果的输入范围以给定缓存为准。再生成可使用 `join_residual_sixth_classes.select_residuals(11)`。实际复算使用了重新生成并复核过的缓存。自检逐项比较小盒的射影图与原式，包含有限和无穷斜率的混合 CRT，以及带分母的正对照 $164634913=(117/5)^6+(44/5)^6$。

## 778 个实际余数的结果

| 计算 | 余数数 | 确凿的全高度排除 | 到达该次目标高度 | 盒内实际检验的本原比例累计次数 |
| --- | ---: | ---: | ---: | ---: |
| 首次，目标 $10^6$ | 778 | 69 | 546 | 446791 |
| 对首轮未完成项复算，目标 $10^6$ | 163 | 0 | 51 | 1976454 |
| 对低覆盖项补齐，目标 $10^4$ | 12 | 0 | 12 | 219752 |

69 个全高度排除都来自一个可指名的惰性素数，且均来自上一轮的 422 个新余数。证书另用原余数核对素数性及两道整除式 $p^e\mid D$、$p^{e+1}\nmid D$，这里的 $e$ 是完整赋值。三次格搜索都没有共同的局部六次幂类幸存者。加上上一轮的 $H\le4000$，其余 709 个在 $H\le10^4$ 都排除，653 个达到 $H\le10^5$，597 个达到 $H\le10^6$。计数不含那 69 个全高度排除。每个余数的区间见[首轮 JSON](../computation/data/projective_ratio_cover/projective_ratio_778.json)、[补算 JSON](../computation/data/projective_ratio_cover/projective_ratio_focus_163.json)和[低覆盖 JSON](../computation/data/projective_ratio_cover/projective_ratio_floor_12.json)。

例如档案种子 $(347507,104706,227178,331464)$ 的第 15 倍，由 37、73、109 的相消图得到严格的必要下界 $H\ge4069529337673930$。这里的高度是右侧两个底数的既约比例高度。原五项方程的右端高度另由[直接搜索](crt_five_search.md)记录。

这轮的经验是先给每个余数找完整赋值证书，再按同时可用的局部图分配比例搜索。只有普通图的余数通常留下较密的格，单纯调大整个任务的高度上限没有同步扩大这些余数的搜索区间。逐项保留 `tested_through`，后续就能优先处理这类余数或换用下降证书。
