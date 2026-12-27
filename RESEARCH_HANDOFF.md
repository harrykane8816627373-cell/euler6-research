# 研究交接

目标是找到 $a^6+b^6+c^6+d^6+e^6=f^6$ 的全正整数反例，或严格证明它不存在。五项问题仍未判定。两项无解由三次 Fermat 定理推出，三项和四项仍开放。其它范围见 [研究总览](README.md) 和 [逐轮证据](PROGRESS.md)。

## 现在从哪里继续

| 对象 | 已知范围 | 研究入口 |
| --- | --- | --- |
| 光滑圆锥与二次参数式 | 全高度排除全部定义在有理数域上的光滑圆锥，包括没有有理点的圆锥。无需继续扩大形状高度。四次及以上有理参数式仍可研究 | [完整证明](geometry/reflection_closure.md) · [显式二下降](geometry/reflection_two_descent.md) |
| 独立两对的单点反射 | $43:42$ 下 $L=1$ 已全高度排除 84/84。$L=5$ 时放大为 $(215,210)$，1,404 组处处局部可解，其中 925 组能在同一正有理三次点上过 11 处双平方。优先在正号 465 组中找 $\chi_2\ne0$ 且 $\chi_3$ 匹配的独立点，可从 $(7,102)$ 开始。OpenAI Math 386、387 的推论均为条件性。保留差的额外分母 | [分母五的构造及脚本](geometry/reflection_denominators.md) · [整数对和与分母条件](geometry/reflection_joint.md) · [二下降](geometry/reflection_selmer.md) · [条件性高度限制](geometry/reflection_heights.md) |
| 四个底数的共同分母及重复项 | 固定 $43:42$ 的全四项 $m\le110000$ 未命中。另在 $43\le F\le83$、$\gcd(F,42)=1$、第五项为 42 的重复项分支，仅 $59,65,71,79$ 处处局部可解，各至 $m=10^6$ 未命中。$79:42$ 下固定 $(0,13)$ 已严格排除。不应把 $m$ 与 $L$ 混用 | [完整局部判据、秩证书及编译复算](geometry/reflection_repeat.md) |
| Pearson 六项的降项 | 保持三个原底数与右端之比已排除。保持两个时余 9 组，共同分母至 10 已排除。仅保持一个时余 5 组 | [构造边界](geometry/pearson_replacements.md) · [逐组证书](computation/data/pearson_replacements.json) |
| 勾股形状密度 | 一次赋值素数排除密度一的形状。固定底数的平方自由权数密度公式引用 OpenAI Math 020。已筛过这类素数的旧表不增加排除数 | [范围与证明](geometry/weighted_pair_density.md) |
| 勾股五因子共同三次核 | 9,954 个权数中已证 6,079 个整族无解。新增 45 条固定拼接全部关闭，最后一条需同时读取双侧范数和镜像类 | [证明与复算](geometry/common_kernel_blocks.md) · [七个窗口和种子库](computation/data/kernel_block_search.json) · [最终证书](computation/data/kernel_join_closure.json) |
| 整族反射与联合筛 | 9,954 个 $M$ 中 2,923 个已整族排除。另按 $(M,K)$ 统计，28 条实二次筛命中和 11 条前置联合筛命中均已全高度关闭，两个层级有重叠 | [证明与下一步](geometry/frontloaded_weighted_joins.md) · [整族证书](computation/data/weighted_family_witnesses.json) · [联合窗口](computation/data/joint_weighted_windows.json) |
| 新勾股带权拼接 | 两盒共得 13 条新拼接，全部无条件排除。最后两条的 384 个朝向已全部完成三次提升与全高度排除 | [最终结案](geometry/open_weighted_mirror_closure.md) · [新种子库一](computation/data/inverse_weighted_seeds.json) · [新种子库二](computation/data/inverse_weighted_seeds_low_m.json) · [定向起点](computation/data/inverse_weighted_open_norm_seeds.json) |
| 勾股余数与反向双六次构造 | 原 39,449 个固定余数、旧四次平方类 $2353$ 的 383 个权数及五条旧匹配已全高度关闭。**旧实二次筛的 11 条拼接全部无条件结案。** 最新四条由完整二覆盖类联筛或 Cassels 配对的秩零证书关闭 | [11 条结案总表](geometry/large_join_two_cover_closures.md) · [椭圆商与三次类证书](geometry/weighted_343_and_7244_elliptic_closure.md) · [无分歧三次扩张证书](geometry/minimum_large_join_artin_closure.md) |
| 非对称圆锥曲线与低次有理曲线 | 全部 $d\in\{1,2,3\}$ 有理曲线无条件满足 $m=1$ 与 $X_1\equiv\zeta X_6\pmod{7^{6k}}$；一切对称、单/双对径配对及 $\min v_7(A_i)$ 重数 $\ge 2$ 的 $\mathbb{Q}$-有理圆锥曲线对全部 $D>0$ 全域排除。对照地在 $U_5(\mathbb{R})$ 上以 Kantorovich 严格证得一维非对称对径实圆锥曲线族 | [普遍 $7$-adic 刚性与实一维存在性](geometry/asymmetric_conics_rigidity.md) · [机器证书](computation/data/asymmetric_conics_certificate.json) |
| 等比三项与两项的自由尺度 | 经筛选的 29 组全部全高度排除。范围外的等比参数和一般形状仍可继续构造 | [累计结果与剩余两组联筛](computation/data/geometric_combined_descent.json) · [直接商和同源图](geometry/negative_direct_and_isogeny_pullbacks.md) |
| 一般三加二自由尺度 | 170 条处处局部曲线中，原有 13 条及新的 7 条已全高度排除。乘积商恢复 8 个实际正立方种子，三条来源纤维均已关闭 | [乘积商和种子库](geometry/complementary_mordell_quotients.md#同时追踪立方与平方的乘积商) · [完整核验](computation/data/three_two_product_quotient.json) |
| 直接反推单位位置 | 31 处单单位的全部 15 个位置分拆已查至 $F=25000000$，其中与 7 同项者至 $10^8$。形状至 64 的五单位三项组另有 340,750 条既约方向被任意有理尺度排除 | [必要条件与分支高度](descent/reverse_unit_owners.md) |
| 直接权数与圆锥乘积的三次覆盖 | 首末高度 800，两对形状分别至 64，641 条处处局部。474 条等权全高度排除，141 条新不等权可用三个附加椭圆商。覆盖点须带坏支撑的共同立方类 | [直接构造与完整反解](geometry/direct_weighted_sextics_and_cubic_cover.md) · [参数证书](computation/data/direct_weighted_sextics.json) |
| 共享首末的实际单平方与单立方 | 完整单立方盒至 1625，共 9 条。$95:84,529:210$ 均有两种种子。$1045:378$ 的固定配对已排空共同分母至 $10^{22}$，三次商的有符号坐标至 $36898232742531428991$ 无点 | [十二张比例图和新种子库](geometry/transposed_sextic_1045.md) · [原圆锥点](computation/data/retained_pair_shapes.json) |
| 单平方与单立方的共同余数 | 二倍图 $a<b\le10000$ 有 203361 个处处局部余数，679 个历史左余数无精确匹配。$965:504$ 的 45 种轨道搭配已全高度排除 44 种，最后 $(3,42)$ 的双奇指标窗已由 C++17 周期筛推进至 **$10^9$** 并全数关闭（`undecided=0`），更高指标仍待判定 | [十亿指标窗与证书](geometry/sqrt3_weighted_join_descent_and_lattices.md#4-965504-唯一剩余轨道-342-推进至双臂奇指标-109) · [双表示与深赋值](geometry/unified_square_cube_seeds.md) |
| 二同源双点与奇倍轨道 | 九条轨道最大实算底数 6443 位。$529:210$ 的 45 种轨道搭配全排除。$965:504$ 的 45 种搭配已全高度排除 44 种，仅余 $(3,42)$ 在双奇指标至 **$10^9$** 全部排除（7,104 个幸存对均由独立除法多项式关闭），高于 $10^9$ 的指标（特别是 4621 分歧门槛 $2.49\times 10^{10}$ 以上）仍待判定 | [紧凑十亿证书](computation/data/cayley_3_42_extended.json) · [原构造与复算](geometry/cayley_sixth_pairs.md) |
| 正单立方种子与逐项放宽 | $F\le1000$ 有七条精确正单立方种子。固定其两个旧底数的 42 个余数全高度排除。只保留一项时余 $529:210$ 与 $965:504$，均处处局部可补全。可用 $\Delta$ 和共同立方类接两边的 Mordell 点 | [恒等式、工具与种子](geometry/single_cube_mordell_join.md) |
| 全群对偶立方类与第二次下降 | 726 条完整局部共享纤维累计 271 条全高度排除。20 条独立配对累计排除 8 条。秩上界三的 $(493,252)$ 剩下 $(17,14),(29,18)$，第三方向的三条覆盖都到 $68,117,095,998$ 无点 | [切线读数、第二次筛和 493](descent/sextic_dual_and_second_cubic_sieve.md) |
| 共享底数转置与独立双锚点 | 共享族参数盒至 320。20 条处处局部的独立配对有 177 个正立方点，已知两方向的模 36 陪集均排除 | [转置、双锚点和联合平方](geometry/shared_leg_transpose_and_crossed_cubics.md) |
| 二配对的尺度比和指定三同源类 | 26 条各有精确尺度比空窗，最大高度 $98684282654$。43 个原配对平方类在 65536 内无替换。联合类在非挠部分，秩上界为 2 的开放例 $(323,210)$ | [直接格、反解与全局入口](geometry/direct_cube_ratio_descent.md) |
| 五项联动的三个可变比例 | 交叉乘积图的 1077 个完整局部补全已全高度关闭。独立两组后有 26 条处处局部曲线，各有真实有理圆锥起点，并在同一参数上过 2、3、7 的两个立方条件 | [构造、参数窗和机器证书](geometry/moving_five_term_parameters.md) |
| 真平方的变尺度因子对 | 反解生成六个真平方，八个种子在各自固定倍数图的 400 个分配全部排除。43 个四项形状全有理尺度关闭。相对比例可变时有 13 条新三项余数，$q\le8192$ 无命中 | [因子对、双立方商和新入口](geometry/square_factor_pair_cubics.md) |
| 八条三项余数的共同分母和比例 | 全八条 $q\le8192$，首选余数 $q\le32768$ 均无精确命中。固定比例高度 256 内关闭 159,539 个局部不可能纤维及 3 个秩零纤维，所有双小比例形状全高度排除 | [精确分母窗、联合比例与六商](geometry/ternary_sixth_frontier.md) |
| 真平方反解与有符号辅助腿 | 单辅助平方盒 $F\le900$ 有 65 个真平方。三素数单位图至 $F=4000$ 有两个真平方。固定三项的唯一完整局部余数已全高度排除，固定两项留下八个整局部余数，共同分母至 64 无解 | [精确种子、下降与开放三项](geometry/exact_square_frontiers.md) |
| 四项平方矩与可变方向 | $h\le18$ 的 18 个球面方向有 11 个全高度排除，7 个未决。两个秩为 $(1,1)$ 的双商对已准备小素数饱和和 11 处普通好约化证书。辅助腿可保留互反结构并放宽 5 进相消 | [反解、局部生成与证书](geometry/four_square_moment.md) |
| 固定系数联动族 | $\lambda=1$ 时，$1\le j<i\le10$ 的 31 个既约比例已全高度排除 | [最终证书](geometry/gaussian_six_linear_descent.md) |
| 可变系数的固定比例纤维 | $i:j=2:1$ 时，分子、分母均不超过 8 的 43 个既约正 $\lambda$ 已全高度排除。最后三个是 $7/8,7/2,7$ | [合并下降](geometry/lambda_cubic_closure.md) |
| 六次多截面 | $g\le1$ 时，$\deg z=8+2c_0$，$c_0$ 为在 $t=0,\infty$ 首项相消的端点数。两个端点均无首项相消的有理参数分支已排除。505 个一端或两端相消的样本只覆盖明确的有限模板 | [分歧证明、重建与样本](geometry/lambda_degree_six.md) |
| 高斯第一层和第二层两项余数 | 已有六个实际第一层有理种子，其余数可在每个完备域补全。共同的有理第二层尚未获得，13、109 处要保留分母相消 | [种子](geometry/gaussian_multisections.md#3-可独立检验的六个倍点) · [局部图](geometry/right_first_linked_norm.md#1-修订包复核) |
| 交换高斯斜率的新截面 | 原五个及新归一化的两个正有理种子均处处可局部补全。七点已做分裂素数赋值和大范围比例格筛，仍待全高度判定 | [原构造](geometry/gaussian_switched_slopes.md) · [新构造、赋值与比例高度](geometry/gaussian_split_valuation_lattices.md) |
| 改归一化的迭代高斯截面 | 11 个互异正有理种子，余数在 $\mathbb Z_{13}$ 可整补全，在其余完备域均可补全。三点的分裂素数已查到 $5\cdot10^7$ | [构造和比例格](geometry/gaussian_iterated_charts.md) |
| 迭代种子的右侧因子下降 | 十一点的二次、四次因子均须有 $5\cdot10^6$ 以上的奇赋值素数。两个优先点的必要支撑界为 $2\cdot10^8$，比例盒已查到 $3\cdot10^9$ 和 $3\cdot10^{11}$ | [模单位、秩与实跑范围](geometry/gaussian_projective_and_factor_descent.md) |
| 四项真右端的紧凑立方桥 | $K=89401195,67,970331546,1904037915$ 的正有理联合平方均已全高度排除。互异四底数至 43 的 116375 个本原四元组，以及至 145 的 38 个整数立方桥均已关闭 | [四块下降](geometry/four_block_difference.md) · [旧立方种子](geometry/gaussian_cubic_bridge.md) |
| 反向平方商的两参数构造 | $d=1027513$ 有两个独立方向。$Q-2P$ 固定右项 42，构造了一个在 87 个素数处同时可开三个局部平方的正有理三立方点。全局联合平方待解 | [指标、割线、完整范围](geometry/reverse_orbit_secants.md) |
| 两项余数与割线反解 | 若 $F^6-A^6-B^6$ 是立方，可自动保留 $C^6$ 并生成两个正有理立方。已有对照均局部失败。三个固定比例的有理定项窗已关闭 | [构造、下降、六次逆像](geometry/reverse_square_fibres.md) |
| 正立方生成的真实双六次右侧 | $57:88$ 全尺度分支在 $F\le2000000$ 已排除，四分支处处局部。新增五个双立方右侧比例，六例的两生成元指标盒至 500 无新单平方 | [全尺度、恒等式与秩证书](descent/fixed_right_scale_branches.md) · [双数环旧证书](descent/joint_gaussian_eisenstein_cubes.md) |
| $40:189$ 的深 7 图与替代表示 | 全尺度查到 $F=2000000$。若 $7\nmid q$ 且其它三项都被 49 整除，$F\ge11037137$。原 $D$ 的不同正有理两项表示须有共同分母至少 $811269216212102704198315678$ | [格、平方商和双数环复算](descent/fixed_40_189_deep_charts.md) |
| 联动立方锚点 | $26\mid n$ 必要。$n\equiv2\bmod4$ 时 $H+3E(\mathbb Q)$ 全高度排除，到 $n=10^6$ 时各正锚点的 $H+180E(\mathbb Q)$ 全部排除。第 182 倍的提升须秩至少 3 | [周期、群商和附件复核](geometry/linked_anchor_periodic_descent.md) |
| 两项勾股的立方类 | 勾股乘积的立方自由部分至少有三个不同素因子。独立约分后最大底数至 10000 的后三项全部排除 | [五块支撑与逆向生成](geometry/pythagorean_cube_class_complements.md) |
| 两环相位的双向生成 | 左侧 793 个独立候选，反推两环的区间外支撑。右侧先用 13、16 生成再匹配同一左记录，完整键无吻合 | [算法、参数与证书](geometry/bidirectional_norm_phase_generation.md) |
| 固定高斯相位与左侧支撑 | 奇倍至 23 的输入窗中，剩余 76 组固定配对在任意右侧高度均已排除。另关闭一个交叉奇倍轨道。继续构造可预置左侧两条线性块的六次类 | [射影表、指标周期和 CRT](geometry/projective_gaussian_feedback.md) |
| 573 个余数快照 | 连同 GMP-ECM 分层，共 217 个排除，356 个未决。记录的是该有限输入集 | [数据生成与分层](descent/mw_and_ecm_layers.md) |
| 原五项的直接搜索 | $1\le f\le250000$，五个整除分支全部穷举，零命中 | [覆盖与复算](descent/crt_five_search.md) |
| 高斯多截面的六个余数 | 右侧既约比例高度 $H\le4\cdot10^{12}$ 全部排除。$71442P$ 还须满足 $H\ge86301782088055$ | [分母相消化为整数格](geometry/gaussian_ratio_lattices.md) |
| 两端 C 型六次多截面 | $2:1,3:1$ 上每条比例各 25 个端点的全部两两组合和符号排除，相对缩放任意 | [Hermite 铅笔与范数空间](geometry/cc_hermite_pencil.md) |
| 778 个余数的比例补全 | 69 个全高度排除。其余 709 个覆盖至 $10^4$，其中 597 个覆盖至 $10^6$ | [射影格与逐项区间](descent/projective_ratio_cover.md) |
| 加权自动平方族 | 70 条固定平方类模型的无权补全均已全高度排除。最后一条由 2、7 进跨素数分量筛结案 | [闭合证书](geometry/weighted_family_closure.md) |
| 新无权局部优先恒等式 | 有一个恰共享一处分支的亏格 13 模板，在 2 处排除。新参数盒及各齐次图范围已记录 | [部分分支与复算](geometry/local_first_partial_branch.md) |
| 非比例无权立方配对 | 亏格 129、41 和 297 的完整提升处处有非零局部点。插值模型有三项精确平方的正全局种子。原亏格 41 的 $e=b$ 分支只有八个有理边界点 | [模型和种子](geometry/unpaired_cubic_chart.md) · [完整有理点证明](geometry/pythagorean_collision_descent.md) |
| 勾股共享平方分支 | $u\le10$ 的 44 个有序模型全部全高度排除。$e=kb$ 改型在 $k=2$ 时有亏格 53 处处局部样本，160 个改型只做了单项平方的有界搜索 | [平方类、配对商与改型](geometry/pythagorean_collision_descent.md) |
| 三坐标归一化余数 | 任取三项有 $f/\gcd(f,a_i,a_j,a_k)>2800$。1600 以内的 25814 个和新盒的 209240 个处处局部余数已全高度排除 | [首段证明](geometry/norm_absorption_and_joint_residuals.md) · [扩展证书](geometry/seeded_joint_elliptic_lifts.md#3-普通参数盒与可承受的多商筛) |
| 权数吸收与平方权曲面 | 等范数直接平方类匹配全高度排除。35 个固定差六次幂余数已排除所有扭转。两个实际平方权种子的固定曲面无非边界有理截面，有理图至少亏格 4 | [规范边界扭转、秩与截面](geometry/norm_absorption_and_joint_residuals.md) |
| 新高斯真种子 | 30 个精确正有理第一层点，全部处处有非零右侧局部点。比例高度至 $3\cdot10^{11}$ 均无共同键，全部仍全局未判定 | [顺序和证书](geometry/seeded_joint_elliptic_lifts.md#2-生成并保留-30-个尚未全局判定的真种子) |
| 等主项立方尺度 | 首批 62 条处处局部纤维排除 45 条，另核验新增 54 条处处局部纤维，合计 71 条未决。原签名点的所有后继切线均不能提供正部分提升 | [初批陪集](geometry/kq_three_coset_sieve.md) · [新输入、形式群与对偶覆盖](geometry/kq_signed_tangent_and_dual_direction.md) |
| 固定圆周比的可动基 | 原轨道与二挠点平移轨道均有精确基点。Jacobi 与 Eisenstein 符号可用固定素数的倍点同余预筛。尚未获得处处局部可解的非等主项尺度 | [指标、构造与证书](geometry/kq_reciprocal_index_sieve.md) |

**下一轮让同一个实类也贯穿五因子。** `construct_kernel_blocks.py` 默认跳过三批已证整族。对每个未被整立方吸收的 $q$，将 `pass_k_prime` 允许的实类与镜像指数成对保存，再合并五块。对 8 个二覆盖超时的权数可单独走实类和镜像筛。重点权数 $95^6+233^6$ 已查至 $n=10^8$，原七个窗口的 45 条命中均已全高度关闭。[新判据与下一步](geometry/common_kernel_blocks.md#下一步) · [失败路线](failed_attempts/obstructed_routes.md)

**此前的 13 条新拼接已全高度排空。** 对新的 $M=2P$ 拼接，可复用循环子群与整数 Euler 上界认证三挠。若镜像域 3 秩为零，可在原方程完整射影像上联筛同一个镜像三次虚单位，或用它配合定向范数代表。[证明与复算](geometry/open_weighted_mirror_closure.md)

**上一批 11 条勾股拼接已全高度排空。** 三条倒数商由同一个全局二类在多处不能同时满足完整坐标而关闭，说明正秩商仍可直接形成证书。新权数可先筛完整商像，再选择值得构造圆锥起点并推进的分支。五项无权问题仍未判定。[结案方法与复算](geometry/large_join_two_cover_closures.md)

**接续双表示余数与 $(3,42)$ 轨道。** 在 $965:504$ 上只剩 $(3,42)$，已用 19 路 C++17 周期筛将双奇指标窗扩至 $10^9$ 全排除（仍低于 $4621$ 分歧门槛 $24,919,699,047$ 与 $3\cdot 73^5$）；继续扩窗可在 C++ 层追加 $353,829,313$ 等高命中素数，或换左侧三项配双表示右池。[十亿窗口证书](geometry/sqrt3_weighted_join_descent_and_lattices.md#4-965504-唯一剩余轨道-342-推进至双臂奇指标-109) · [原复算](geometry/unified_square_cube_seeds.md)

**接续二同源配对。** 早期有限域筛留下三组，后续完整赋值已关闭 $(3,14)$ 和 $(6,21)$，仅余 $(3,42)$（在双奇指标不超过 300 万的窗口内已全排除，更高指标待判定）。$529:210$ 需换轨道或换首末比例。左侧另有真余数时用同一 $d$ 配对，最后由 $2\ell/Y_+$（即 $D+E=\sqrt[3]{|2\ell/Y_+|}$）判定共同尺度。[可逆公式和索引窗口](geometry/cayley_sixth_pairs.md)

**接续正单立方路线。** 用 $S=A^6+B^6+C^6$ 构造同一平方类 $\Delta$ 的真余数，再匹配独立右曲线的纵坐标立方类。若从七个整数种子出发，固定 $F$ 时至多保留原四项中的一项。可优先处理仍处处局部的 $529:210$ 和 $965:504$，或换左侧三项继续拼接。[逆式和重启条件](geometry/single_cube_mordell_join.md)

**优先求指定三同源类中的实际有理点。** 首末 $(323,210)$ 配以 $10:7$、$28:3$ 时，联合三同源商的无条件秩上界为 2。取得指定非挠立方类后，只需检查配对乘积平方与单项平方。此前 $(221,168)$ 的两组 $13:12$、$17:14$ 的尺度比例已查完 1537788181。若换臂，现有平方类与行列式目录说明应同时改变候选曲线的构造。[指定类及正区间逆式](geometry/direct_cube_ratio_descent.md#4-同时修正两个立方类的代数入口)

**等主项优先检查剩余的单立方类。** $15036/30277$ 和 $97944/120217$ 各只剩一个三分点立方类模三阶挠点，可再做独立覆盖下降或尝试实际有理点构造。四条秩上界为 2 的纤维中，六个覆盖模型已经精确搜索至齐次坐标高度 $3\times10^9$。$420/1189$ 的第二方向搜索可停止。生成非等主项基点时可先筛新的大坏素数与 Jacobi 分块条件。[必要类与搜索边界](geometry/kq_three_coset_sieve.md#3-仍未判定纤维的三分点立方类)

**新增纤维优先处理对偶覆盖。** $134904/243697$ 的单类覆盖已搜至 $3\times10^{14}$。$706860/731341$ 的目标三分点类含 $P-T$，继续时应验证新非零对偶类可实现与否，此覆盖已经格搜到 $3\times10^{15}$。两条仍待判定；原签名点反复取切线已全高度排除。[两条覆盖和实际搜索](geometry/kq_signed_tangent_and_dual_direction.md#4-两条明确的独立方向)

**非等主项优先改换有理方向。** 第三倍的两轨道已把勾股生成元至 32767 的参数窗筛完，最后 16 个候选均有具体坏素数。寻找新方向时先利用 $q-p,q+p$ 约束指标，并用 Lucas 递推检查 $U,V$ 的坏素数。候选右端所有坏素数通过后，进入九商下降及同一有理基点的联合平方。[统一赋值和分块证书](geometry/kq_third_and_difference_valuations.md)

**先筛固定四项和的非边界分配。** 每个 $K$ 的差六次式在各完备域近对角线处都有解。两条通用边界分配由立方类 2 排除，只有仍有其它分配的常数进入全局构造。筛后可按 $F-A\mid Kq^3$ 直接构造带共同分母 $q$ 的正立方种子，并在同一椭圆点上检查两个平方。已关闭的主种子保留作六商正秩和局部可解的失败对照。[证明、工具与复算](geometry/four_block_difference.md)

**反向构造沿双方向和两参数割线继续。** 用 $d=1027513$ 的 $P,Q$ 先判指标的实相位和 $2i+j\bmod10$。以 $Q-2P$ 和 $B=42$ 的精确割线点为起点，优先令一个立方底数成为真正有理平方，再求另外两个。旧签名点的单切线有统一 3 进障碍。$1139:336$ 的双整数项分支也已排除，范围要求其中一项是 42 的整数倍。[判据和开放的割线入口](geometry/reverse_orbit_secants.md)

**也从两项余数直接构造平方底数。** 选择处处局部且仍有 Eisenstein 分配的参数，再生成精确正立方点。可以用 $F^6-A^6-B^6=r^3$ 的切线公式直接保有 $C^6$，或从其它余数模型得到两个正立方。已有正点可用齐次六次式复核割线归属。三项平方和的分支已由 3 进排除，两项勾股的一般分支保留，先把小素数立方分配到两条腿。[公式、条件与逆像](geometry/reverse_square_fibres.md)

**固定真实右侧后再改变左侧单位图。** 比例 $57:88$ 已有可验算的两个六次幂表示。在尺度被 2 或 3 整除时，按左侧唯一单位的位置分图，并保留 $7\mid q$ 和模 $7^6$ 的必要条件。其它正立方候选可在算大倍点前耦合高斯、Eisenstein 两环的同一个坐标对。[匹配证书和适用范围](descent/joint_gaussian_eisenstein_cubes.md)

**两侧独立生成时优先用两环逆表。** 高斯相位限定 Eisenstein 可用剩余类。左侧余数对已分配因子的素数用精确赋值限制，单位精度不足时保留候选。可输入新的左四元组族，并以同一左记录的完整键进行交集，精确吻合后才恢复立方点。[双向匹配与外接格式](geometry/bidirectional_norm_phase_generation.md)

**独立两边的原记录。** 左侧筛到所有完备域可解，再用已知必要的右侧比例高度决定顺序。普通三坐标盒已有 2800 的全高度排除证书，宜用作对照。选取算得动且尚存的余数后，先做秩零剪枝，再对三个商匹配同一个有理 $T$。匹配后直接恢复两根，并验算本原原式。[三商映射和恢复](geometry/seeded_joint_elliptic_lifts.md)

**从非等值的共享分支继续。** 在 $e=kb$ 的图保留 $k,q$ 独立变化，先构造非边界的有理平方种子，再匹配另外的比值条件。原亏格 41 的第 52 倍仍可作为实数及 2、3、7 的联合正对照和 11 进负对照。新工具可先检查其他 $e=b$ 模型的平方类及秩零配对商。[新参数图和复算](geometry/pythagorean_collision_descent.md#6-改成非等值的平方比例)

**优先区分两个因子的区间外支撑。** $(9702,3,31)$ 与 $(10206,27,7)$ 的已知素因子无论如何分配均不足。若补全存在，应在 $2\cdot10^8$ 以上找 $5\bmod12$、$1\bmod12$ 两类奇赋值素数。第二点的四次因子新素数还应在 17 处为非平方。可用剥除单位检验缩小这些素数的分配，再尝试共同有理提升。[必要支撑与上界](geometry/gaussian_projective_and_factor_descent.md#2-两个优先点必须各有两个区间外的素数)

**不强制 13 进相消的原记录。** $(9702,3,31)$ 在 $5\cdot10^7$ 内只有 5、337、4801 的已知强制相消支撑，比例高度至 $16759828$ 已查完。可利用这三个模根定向生成右侧，再检验各椭圆商的共同参数。$(10206,27,7)$ 为次选。$(13734,27,7)$ 的两条新增大素数说明不能以小范围赋值判断比例稠密性。[定向结果](geometry/gaussian_iterated_charts.md#4-实际搜索)

**原换斜率种子的尺度。** $(11466,7)$ 当前的必要比例高度在七点中最低，已用模 $13^7$ 与五条分裂素数赋值检查比例高度至 $607768142444482$。$(9702,13)$ 已查至 $1831694963923384371$。生成新种子时可先批量统计分裂素数赋值，优先选择比例格较稠密的输入，再联合三个椭圆商。[新证书和比例范围](geometry/gaussian_split_valuation_lattices.md#3-把非零赋值变成比例同余格)

**优先寻找新的实际第一层种子。** 保留高斯参数与右侧比例的独立变化，用 $D/(r^6+s^6)\in\mathbb Q^{\times6}$ 匹配共同的有理提升。先用规范化的局部六次幂类匹配，再对幸存者检查精确六次方商。13、37、61、73、109 的整表示缺口可用来预判种子是否强迫很高的比例高度。旧六点已对所述比例范围复算，适合作分母与大倍点对照。[局部类匹配与格筛](geometry/gaussian_ratio_lattices.md)

**六次多截面优先尝试新结构。** 两端相消时可先做 Hermite 铅笔和三维范数空间筛，一次覆盖全部相对缩放。单端相消仍可用新的六次数域原始元和现有四次分块测试。椭圆底曲线的两个三倍纤维若给出非平凡三挠除子类，也尚未被有理参数的证明排除。[自定义模板接口](#自定义六次模板) · [分歧与立方类证明](geometry/lambda_degree_six.md)

**延续有限的比例覆盖时读取逐项高度。** 先比较 [三次射影格结果](descent/projective_ratio_cover.md#778-个实际余数的结果)，用 `--retry-from` 从相同输入的报告续算。对仍很稠密的格，先增加独立局部条件或做下降再上调高度。全部可复用程序及其适用范围见[工具索引](computation/RESEARCH_TOOLS.md)。

**沿自动幂次路线优先换配对结构。** 对仍使用相同配对和的恒等式，先用两平方和比值、局部系数平方类和齐次圆锥筛。继续改变两对和或两端配对，再用幂次覆盖工具确认部分分支重合。高斯多截面的未闭合轨道可复用全群 2、7 进系数约束。[局部优先恒等式](geometry/local_first_partial_branch.md) · [跨素数推广](geometry/weighted_family_closure.md)

关键符号在不同文件里会复用。联动族取 $d=i^6+j^6$、$K=2d^2+24(ij)^6$、$k_0=3d$、$t=(f+a)/\lambda$、$Z=z/\lambda$、$\mu=1/\lambda$，其中 $(u,v)=(iz,jz)$。闭合证明里的 $D$ 是倒数 Mordell 曲线的常数，六次多截面里的 $D(t)$ 是有理函数。重新拼接代码时先按方程核对常数和挠点的坐标。[归一化](geometry/lambda_multisections.md#1-归一化与七个椭圆商)

## 从新克隆复算

从仓库根目录执行。已复跑的环境是 Python 3.12、SymPy 1.14.0、PARI/GP 2.17.4。若命令行里不是 `gp`，用 `--gp` 传入可执行文件路径。C++17、GMP-ECM 和 Lean 用于各自的历史工具。下面的主证书只需要 Python、SymPy 与 PARI/GP，Python 断言需启用。

```sh
python -m pip install -r computation/requirements.txt
python computation/verify_lambda_cubic_closure.py --gp gp --full-grid --report lambda_grid_report.json
gp -q -f -s 128000000 computation/search_lambda_degree_six.gp
python computation/probe_degree_six_templates.py computation/examples/degree_six_templates.json --ratio 2 1 --gp gp
```

合并命令应返回 43 条 `excluded_all_coordinate_heights`。每条报告都带本次返回的证书方法，缺条会报错。七商的单独命令仍有用途，它保留秩区间和三条交给下一阶段的纤维，可重跑秩零边界模型。`verify_all.py` 是较早的证书入口，最新结果由上方命令复算。示例表和报告都是精确有理输入，丢弃生成缓存后可重新计算。[七商与边界命令](geometry/lambda_multisections.md#4-附件复核与实跑范围) · [较早命令目录](README.md#复现)

### 自定义六次模板

复制 [JSON 示例](computation/examples/degree_six_templates.json)，用 `--ratio I J` 指定互素正整数 $I>J$。`numerator`、`denominator` 按常数项起的顺序给出至多七个系数，接受整数和例如 `"2/3"` 的字符串。程序共同清分母；齐次化次数为 6，至少一个多项式必须达到该次数。字段 `numerator_cube`、`denominator_cube` 若给出，则必须是相应端点的非零次数至多 2 的三次幂底数，允许额外的有理常数乘子。省略该字段或写 `null` 表示该端点按首项相消分支处理，相应多项式须是不可约六次式。

用 `--report PATH` 保存重跑所需的参数、系数、状态及时间。`excluded_modular` 报告首个排除素数和失败的四次根组（`quartic=1` 对应 $3k_0^2$，`2` 对应 $k_0^2/3$）。`--skip-modular` 可直跑精确数域阶段来复核筛选。`excluded_cubic_endpoints`、`excluded_number_field`、`excluded_norm_lift` 只适用于给定的有理模板。`invalid_template`、`timeout`、`error` 分别记录，三者任一出现会返回非零退出码。若得到 `integer_counterexample`，GP 与 Python 均会用任意精度复核正性和原六次式，并给出本原顺序 $(a,b,c,d,e,f)$。当前示例预期是一条模筛排除、一条立方端点排除。[模板工具](computation/probe_degree_six_templates.py) · [GP 数域重建](computation/search_lambda_degree_six.gp)

## 可复用环节

| 环节 | 可直接复用的工具 | 验收口径 |
| --- | --- | --- |
| 从有限域筛到精确群运算 | [双平方筛](computation/sieve_double_square_mw.py)、[正向与倒数 Mordell 提升](computation/search_lambda_lifts.py) | 输出系数盒、实际用到的非挠点、模筛后余量与精确提升数。保留 $O$ 和倒数图的合法 $x=0$ 约化 |
| 立方类和六线性下降 | [三同源矩阵](computation/verify_k3_cubic_rank.py)、[Eisenstein 六次类](computation/verify_gaussian_six_linear.py) | 核对参数的平方自由或无立方条件、分母图、挠点纵坐标的缩放。保守上界与精确 Selmer 群分别记录 |
| 大整数余数 | [互素块审计](computation/audit_elliptic_residuals.py)、[GMP-ECM 分层](computation/ecm_residual_layers.py) | 新因子先做整除与回乘验证；无因子证据时保留未知。分解不完整时仍可使用已经验证的支撑证书 |
| 最终整数验收 | [精确候选验收](computation/search_elliptic_quadruples.py) 中的 `certify_candidate` | 先清分母并约本原，再逐项核对六次幂、全正和坐标次序 |

每次接手先查 [失败路线](failed_attempts/obstructed_routes.md)，再记录新增的可行窗口、可复算的命令和仍然缺失的提升。把有限搜索的范围写进报告，避免后续重跑同一个系数盒或把有界阴性当作全高度排除。
