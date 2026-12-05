# 勾股余数的高斯因子分配与双分母反向构造

在勾股分支固定 $A^2+B^2=F^2$，写 $ABF=G^3K$。由
$$
F^6-A^6-B^6=3(ABF)^2,\qquad N=3K^2-c^6
$$
得到固定余数 $N$。若 $N=(u/h)^6+(v/h)^6$，则用 $Gc,Gu/h,Gv/h$ 补足三项，清分母约成本原整数即可回到原问题。本轮关闭五条这样的固定余数，并反向构造了 9,506 组实际双六次幂。[上轮的两个出发点](attachment_joint_descent_and_triangle_seeds.md)

## 在联合立方筛之后再分配高斯素因子

先设 $N$ 第六次幂自由，$v_2(N)=1$，奇支撑素数均在 $\mathbb Z[i]$ 中分裂。对 $u^6+v^6=Nh^6$ 取 $\gcd(u,v,h)=1$。若素数整除 $u,v$，则不整除 $h$，迫使其六次幂整除 $N$，故 $u,v$ 互素。$2\mid h$ 时 $u,v$ 都为奇数，左边的 2 进赋值只能为 1，故 $h$ 为奇数，且 $u,v$ 皆奇。惰性素数 $p\mid h$ 会同时整除 $u^3,v^3$，亦不可行。由唯一分解，可写 $u^3+iv^3=z_0H^6$，其中 $N(z_0)=N$，$N(H)=h$，并取遍支撑素数朝向及坐标次序。这里 $N(z)$ 表示高斯范数。整体共轭和单位可通过选取底数的符号与次序归入这些朝向。

若余数带可提取的六次幂，程序先除去这部分，两个有理底数按同一比例对应。表中的五个固定余数本身已是六次幂自由。

将同一个高斯整数拆成两因子
$$
u^3+iv^3=wq,\qquad w=u-iv,\qquad q=u^2-v^2+iuv,\qquad 4q=w^2+3\overline w^{\,2}.
$$
$1+i$ 只在 $w$ 中出现一次。其余公共高斯素因子将同时整除 $w,\overline w$，因为 3 不在范数的支撑，进而使其下方的素数同时整除 $u,v$。所以一个高斯素因子的全部赋值只能进入一边。对 $p\equiv5\bmod12$，立方映射在 $\mathbb F_p^\times$ 上为双射，而 $i^3=-i$，故整除 $u^3+iv^3$ 的分量必整除 $w$。只有 $p\equiv1\bmod12$ 可进入任一因子。这条规则也适用于来自分母的高斯素因子。

写 $z_0=z_1z_2$，整块分配支撑幂，得到
$$
w=\epsilon z_1H_1^6,\qquad q=\epsilon^{-1}z_2H_2^6,\qquad
z_1^2H_1^{12}+3\bar z_1^2\bar H_1^{12}=4\epsilon z_2H_2^6 .
$$
这里 $\epsilon\in\{1,i\}$，因为负号是高斯单位的六次幂。$N(H_1)$ 和 $N(H_2)$ 互素，且乘积为 $h$。这一步保留了每个原支撑幂进入的因子，也保留了分母的两个可能来源。

在奇支撑素数 $p$ 处，将 $z_1,4\epsilon z_2$ 的分裂分量记作 $(L,L'),(R,R')$，把消失的分量放在第一坐标。

| 消失的分量 | 必要的幂类 |
| --- | --- |
| $L=0$ | $L'^2/R'$ 与 $3L'^2/R$ 均为六次幂 |
| $R=0$ | $-3L'^2/L^2$ 为十二次幂，且 $-8L'^2/R'$ 为六次幂 |

第一行用 $w$ 的第二分量为单位；两式除以相同的 $H_1$ 分量的十二次幂。第二行中 $q$ 的第一分量消失，且 $w$ 的两分量均为单位。消去第一式后，第二式的系数为 $1-9=-8$。本原性排除每个因子的两个分量同时消失。这些检验允许 $p\mid h$，不设分母上限。良素数处可继续枚举 $H_1$ 的射影方向，包含只消失一个分量的方向，并检验右边的六次幂。2、3 处分别查模 128、81 的本原图，两侧 $H_j$ 的范数均为单位。[逐图证书](../computation/data/gaussian_sixth_factor_transfer.json)

## 五个固定余数的全高度结论

先做高斯坐标的联合立方筛，再对剩余朝向做上述分配。表中每一条分支均在一个支撑素数处失败。五条原有的三项六次幂加两个平方恒等式仍可逐项精确验算。

| $(m,n,c)$ | $F$ | 分配条数 | 障碍素数及计数 |
| --- | ---: | ---: | --- |
| $(1372,1917,41)$ | 5,557,273 | 64 | 157（60），61057（4） |
| $(343,2924,85)$ | 8,667,425 | 32 | 5（32） |
| $(2052,3773,145)$ | 18,446,233 | 16 | 5（12），29（4） |
| $(540,4999,5)$ | 25,281,601 | 32 | 5（32） |
| $(3773,4948,85)$ | 38,718,233 | 64 | 5（48），17（12），73（4） |

对前两条固定余数，还单独搜索 $N=b^6+W^2$，其中 $W$ 为正有理数。原支撑筛后每例只余两个坐标次序。模 13 的唯一可行方向为 $r/s\equiv5$ 或 $8$，取决于朝向，其中 $H=r+is$。因此任何这种单平方表示的既约分母都被 13 整除。将多个素数的射影立方方向组合成二维整数格，保留合法的无穷斜率，并按 $r^2+s^2$ 截断。第一例完整查至分母 $1,372,998,916$，第二例至 $378,691,600$。四个窗中的 1,107,932 个本原方向全部被余下的同余筛排除。对照复现 $65=2^6+1^2$ 和分母为 5 的 Newton–Rouse 双六次点。[分母窗与方向](../computation/data/gaussian_projective_cube_windows.json) · [Newton–Rouse](https://arxiv.org/html/2101.09390v2)

## 将必要条件移到勾股参数的生成端

设 $0<m<n$ 互素异奇偶。$A=2mn,\ B=n^2-m^2,\ F=n^2+m^2$，所以 $ABF=2mn(n^4-m^4)$。若勾股模板有全正解，后三项独立化为本原整数后满足 $c_0^6+d_0^6+e_0^6=3W^2$，且 $W$ 与 $ABF$ 属于同一有理立方类。模 8、9、7 迫使 $W$ 在 2、3、7 都为单位，并有 $W\equiv\pm1\bmod7$。另一方面，$ABF\bmod7$ 的完整射影读数是 $0,0,3,3,4,4,0,0$。非零值乘以单位立方后仍为 $\pm3$，所以 $v_7(ABF)$ 是正的 3 的倍数。若 $ABF=G^3K$ 且 $K$ 立方自由，另须 $K\equiv\pm1\bmod7$。

在 $p=3,7$，$-1$ 非平方，且本原参数只有 $m,n,n-m,n+m$ 中的一个含 $p$。模 $p$ 的这四个根穷尽 $ABF$ 的射影零点，故其中一块至少含 $p^3$。$n$ 是单位时只生成 $m\equiv0,\pm n\bmod p^3$；$p\mid n$ 时直接检验 $v_p(n)\equiv0\bmod3$。在 2 处只保留偶参数赋值为 $2\bmod3$。组合这几条限制，在 $5001\le n\le20000$ 访问 58,453 条 CRT 方向，15,112 条通过赋值检查，得到 5,051 个满足模 7 条件的不同 $K$，种子文件保留最小 120 个及其本原勾股三元组。[CRT 参数库](../computation/data/triangle_crt_pool.json)

以下范围令 $c$ 为正奇数、与 21 互素，且 $N>0$。完整分解一栏只计在分解预算内取得全部素因子证书、且奇支撑全部分裂的余数。

| 参数池 | $c$ 上界 | 正余数 | 通过小素数 | 完整分解并筛查 | 通过联合立方筛 | 通过因子分配 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 附件参数第 1–110 行 | 360 | 11,330 | 551 | 60 | 2 | 0 |
| 附件参数第 111–263 行 | 360 | 15,759 | 821 | 26 | 3 | 0 |
| CRT 参数前 120 行 | 260 | 8,880 | 407 | 17 | 0 | 0 |

中间一行新增三条精确混合恒等式，对应上一节的后三个 $F$。这三个计算窗共测试 35,969 个余数。五条进入新分配步骤的余数已全高度结案。没有取得完整素因子证书的余数只能按各自已经通过或失败的检查来判断。[前段报告](../computation/data/transfer_screened_triangle_remainders.json) · [后三条恒等式与障碍](../computation/data/transfer_screened_triangle_remainders_large.json) · [CRT 窗口](../computation/data/transfer_screened_triangle_crt.json)

## 从真实双六次幂反向匹配

从
$$
u^6+v^6=(u^2+v^2)(u^4-u^2v^2+v^4)
$$
出发，先选 $p\equiv5\bmod12,\ q\equiv1\bmod12$，令 $p^6$ 整除二次因子，$q^6$ 整除四次因子。把相应的两个模 $p$ 根与四个模 $q$ 根分别 Hensel 提升，再合成 $u\equiv tv\bmod(pq)^6$ 的格。对每个约化基枚举两系数绝对值皆不超过 3 的短组合，保留互素、非零且与所需素数互素的底数。每一条都精确给出整数 $M=((u^6+v^6)/(pq)^6)>0$，两处分母由不同因子承担。两项六次和的分裂根与短格思路可参照 [Newton–Rouse 的构造](https://arxiv.org/html/2101.09390v2)。

在 $p\le41,\ q\le109$ 的 24 种分母形状上得到 79 条实际恒等式。最小的 $M$ 为
$$
\left(\frac{147683}{65}\right)^6+
\left(\frac{709819}{65}\right)^6
=1696058418079421705883170 .
$$
其中 5 进分母来自二次因子，13 进分母来自四次因子。匹配勾股余数 $N$ 时，所需条件是 $N/M\in\mathbb Q^{\times6}$。一旦命中即可把两底数乘同一尺度，再清分母逐项验证原恒等式。用附件 263 组及新 120 组勾股参数生成 39,449 个正余数，采用 $c\le360$。初始种子库和这些余数在 11 处局部六次类索引上无交。[79 条双六次恒等式与匹配结果](../computation/data/split_denominator_sixth_seeds.json)

把范围扩大到 $p\le101,\ q\le181$，约化基系数绝对值至 24，每种分母至多保留 256 条，共 56 种分母形状，得到 9,506 条实际恒等式。144 个配对通过原先的 11 处局部类，对应 128 个目标和 132 条实际双六次幂。精确比值检查无命中，全部有额外的局部六次类障碍。首个障碍素数的分布为 11（74）、17（38）、23（15）、29（10）、41（1）、47（4）、53（2）。其中 $(428,4887,293)$ 对分母 65、分子 $1032901,5310143$ 的表示，在追加的素数中到 53 才被排除。扩展报告保存全部 144 个配对、局部见证与约分后分子分母的整数六次根下取整。五项反例仍未找到。[扩展种子及匹配见证](../computation/data/split_denominator_sixth_matches.json)

后续同时分配二次、四次范数的六次类，已全高度排除上述 39,449 个勾股余数。唯一仍有处处局部高斯覆盖的目标由椭圆商和 Eisenstein 联筛分别关闭。[后续证书及定向格](target_norm_classes_and_local_cover.md)

## 复算

~~~sh
python computation/construct_triangle_crt_pool.py --out computation/data/triangle_crt_pool.json
python computation/audit_gaussian_sixth_factor_transfer.py --out factor-transfer.json
python computation/search_gaussian_projective_cubes.py --out gaussian-cubes.json
python computation/construct_screened_triangle_remainders.py --start 0 --stop 110 --base-limit 360 --factor-transfer --out transfer-early.json
python computation/construct_screened_triangle_remainders.py --start 110 --stop 263 --base-limit 360 --factor-transfer --out transfer-late.json
python computation/construct_screened_triangle_remainders.py --input computation/data/triangle_crt_pool.json --start 0 --stop 120 --base-limit 260 --factor-transfer --out transfer-crt.json
python computation/construct_split_denominator_sixths.py --out split-pairs.json
python computation/construct_split_denominator_sixths.py --linear-cap 101 --prime-cap 181 --index-bound 24 --keep-per-denominator 256 --summary-only --out split-matches.json
~~~

除仓库中的正对照外，独立枚举有限域第六次幂核验了五条固定余数的全部 208 个支撑见证，并逐条重算双分母种子中的两个整除关系与原恒等式。
