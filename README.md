# 欧拉六次幂方程的算术几何研究

研究正整数方程 $\sum_{i=1}^k x_i^6=f^6$，主问题为 $k=5$，另研究 $k=2,3,4$。本仓库保留来稿的研究目录和计算，并记录独立复核与后续研究。继续研究先读 [研究交接与复算入口](RESEARCH_HANDOFF.md)，逐轮证据见 [进展](PROGRESS.md)。

[可复用工具](computation/RESEARCH_TOOLS.md) · [已失败或受阻的路线](failed_attempts/obstructed_routes.md)

| 项数 | 当前结论 |
|---:|---|
| 2 | 无解，由三次 Fermat 定理推出。 |
| 3 | 仅 B1、B2 可能，且本原解须有 $f/\gcd(f,a)>100000$。B2 要求 Mordell 秩至少为 3、实二次类数被 3 整除。偶平方自由部分强制实类群与镜像类群 3-秩相等，奇平方自由部分强制 2 上方的理想类在类群里可被 3 整除。全局存在性未定。 |
| 4 | 固定首项后有完整整局部判据。本原解须有至少 3 对满足三个椭圆商各自秩至少 2。偶平方自由部分的配对强制实类群与镜像类群 3-秩相等。全局存在性未定。 |
| 5 | 所有不等配对的 Mordell 商 $M_{d^3}$ 均须秩至少 2。同 2-赋值的不等配对强制实二次类数被 3 整除，且实类群与镜像类群 3-秩相等。四个奇数配对各自要求 2 上方的实二次理想类在类群里可被 3 整除。共享 2、3、7 赋值的项还须服从跨二次域的闭环条件。全局存在性未定。 |

## 证明、文献与代码

- [五项超曲面上不存在定义在有理数域的光滑圆锥曲线](geometry/reflection_closure.md) · [三进反射](geometry/conic_reflection.md) · [显式二下降与 OpenAI Math 006 的扭转应用](geometry/reflection_two_descent.md)
- [单点反射构造与八条处处局部可解的纤维](geometry/reflection_point_fibres.md) · [二进障碍、有理拐点与秩的必要条件](geometry/reflection_local_images.md)
- [单点反射的二下降及同线交点](geometry/reflection_selmer.md) · [两交点联合检验，$F:e=43:42$ 的整数对和窗口已排除 84/84](geometry/reflection_joint.md)
- [对和分母为 5 的 1,404 条处处局部纤维、925 组联合构造与 OpenAI Math 386、387 的条件性推论](geometry/reflection_denominators.md)
- [四个底数的共同分母至 110,000、重复项的有理局部判据及四个比例各至 1,000,000](geometry/reflection_repeat.md)
- [OpenAI Math 383 的条件性推论，覆盖共同分母及 26 个底数、对和与对差的联合根基](geometry/reflection_heights.md)
- [Pearson 六项等式的 56 种直接替换](geometry/pearson_replacements.md)
- [勾股形状的密度零结论与 OpenAI Math 020 的平方自由值应用](geometry/weighted_pair_density.md)

- [从共同三次核构造勾股五因子，整族排除累计 6,079 个，45 条新拼接全高度结案](geometry/common_kernel_blocks.md)
- [非平凡模 9 证书排除 2,923 个整族，镜像与二覆盖前置后关闭 39 条新拼接](geometry/frontloaded_weighted_joins.md)
- [二覆盖联筛完成 11 条勾股拼接的全高度结案](geometry/large_join_two_cover_closures.md)
- [两条大权数的秩零椭圆商与 128 个三次理想提升](geometry/weighted_343_and_7244_elliptic_closure.md)
- [无分歧三次扩张与最小大权数的无条件全高度排除](geometry/minimum_large_join_artin_closure.md)
- [最小大权数的三阶理想证书、三次原像与镜像域](geometry/minimum_large_join_cubic_lifts.md)
- [四条紧凑勾股拼接全高度结案与七条大权数的定向范数构造](geometry/weighted_join_support_and_oriented_norms.md)
- [实、虚二次理想类联筛，两条勾股拼接全高度排除及有理圆锥起点库](geometry/joint_real_imaginary_weighted_descent.md)
- [$\mathbb{Z}[\sqrt{3}]$ 唯一分解下降、11 条全局无阻勾股拼接格搜索与 $(3,42)$ 十亿指标窗](geometry/sqrt3_weighted_join_descent_and_lattices.md)
- [非对称圆锥曲线的 $7$-adic 刚性、对径族全域排除与实数域一维存在性](geometry/asymmetric_conics_rigidity.md)
- [左右六次类联合筛、两个完整局部勾股拼接与新真种子](geometry/weighted_local_joins_and_triangle_square_norms.md)
- [有理第三项的完整分母窗、椭圆定向分母与三条真双六次种子](geometry/rational_third_legs_and_formal_denominators.md)
- [目标六次类、54,933 个固定余数的全高度排除及亏格 55 覆盖](geometry/target_norm_classes_and_local_cover.md)
- [勾股余数的高斯因子分配、五条全高度排除与双分母恒等式](geometry/gaussian_factor_transfer_for_triangle_remainders.md)
- [29 个固定等比候选全高度排除与两条勾股混合恒等式](geometry/attachment_joint_descent_and_triangle_seeds.md)
- [负号直接商排除两族、同源覆盖与 207 条正立方尺度](geometry/negative_direct_and_isogeny_pullbacks.md)
- [乘积商同类、实二次范数与五个平移覆盖](geometry/product_kummer_and_translated_covers.md)
- [三个倒数商的共同二下降、三次域类数条件和指定四次覆盖](geometry/shared_reciprocal_class_field.md)
- [模 7 深切线格、精确 Selmer 余秩与第三个独立椭圆商](geometry/tangent_lattice_and_selmer_corank.md)
- [三同源下降再关闭四组参数，秩三候选化为一条三次曲线](geometry/rank_three_isogeny_cubics.md)
- [分母交换后的椭圆商、16 条全高度排除与秩三纤维](geometry/complementary_mordell_quotients.md)
- [从 31 进单位倒推整数底数及无分母上限的比例排除](descent/reverse_unit_owners.md)
- [三项加两项、双生成点的 52 处提升与第三方向的必要性](geometry/geometric_three_two.md)
- [直接的带权六次参数盒、亏格四乘积覆盖与椭圆商](geometry/direct_weighted_sextics_and_cubic_cover.md)
- [按局部单位位置转置 $1045:378$，分母至 $10^{22}$ 和新单平方种子](geometry/transposed_sextic_1045.md)
- [两种真实种子的交点、分母单位根与 $1045:378$ 的五项候选曲线](geometry/shared_square_cube_charts.md)
- [单平方与单立方的同余数构造、深赋值与三百万指标筛](geometry/unified_square_cube_seeds.md)
- [二同源、Cayley 变换与奇倍点的双六次幂构造](geometry/cayley_sixth_pairs.md)
- [正单立方种子、双 Mordell 拼接与逐项放宽](geometry/single_cube_mordell_join.md)
- [平方类换臂、直接尺度比与联合三次下降](geometry/direct_cube_ratio_descent.md)
- [五项联动的乘积、独立配对与共同立方参数](geometry/moving_five_term_parameters.md)
- [真平方因子对、同尺度立方条件与差六次幂下降](geometry/square_factor_pair_cubics.md)
- [三项余数的共同分母筛与固定比例下降](geometry/ternary_sixth_frontier.md)
- [真平方种子、有符号辅助腿与两项下降](geometry/exact_square_frontiers.md)
- [四项平方矩、两个同横坐标椭圆商与定向局部种子](geometry/four_square_moment.md)
- [五项原方程的全分支 CRT 穷举](descent/crt_five_search.md)
- [高斯多截面的右侧整数格与六次幂类匹配](geometry/gaussian_ratio_lattices.md)
- [两端相消的六次多截面与 Hermite 铅笔](geometry/cc_hermite_pencil.md)
- [射影局部图、惰性素数证书与逐余数格搜索](descent/projective_ratio_cover.md)
- [加权六次幂恒等式、共享分支与自动幂次提升](geometry/automatic_sextic_lifts.md)
- [70 个加权族闭合与另一条曲线上的跨素数分量筛](geometry/weighted_family_closure.md)
- [局部优先的无权恒等式与真正的部分共享分支](geometry/local_first_partial_branch.md)
- [非比例立方配对、完整局部提升与全局种子](geometry/unpaired_cubic_chart.md)
- [勾股分支的全高度排除、平方类和配对椭圆商](geometry/pythagorean_collision_descent.md)
- [任意三项的归一化下界、范数扭转及平方权曲面的截面限制](geometry/norm_absorption_and_joint_residuals.md)
- [真实有理种子、三商共同提升与归一化上界 2800 的排除](geometry/seeded_joint_elliptic_lifts.md)
- [可动非等主项基点、等主项立方种子和 3 进提升障碍](geometry/kq_moving_base_and_cubic_seeds.md)
- [等主项全群三倍点陪集、跨素数立方类及未决纤维](geometry/kq_three_coset_sieve.md)
- [可动非等主项的互反指标筛与二挠点平移](geometry/kq_reciprocal_index_sieve.md)
- [奇倍差平方赋值、Lucas 递推与第三倍分块下降](geometry/kq_third_and_difference_valuations.md)
- [带符号切线的全高度障碍与第二有理方向](geometry/kq_signed_tangent_and_dual_direction.md)
- [基础约束、局部点及三项分支定理](theory/independent_round1.md)
- [七个亏格 2 商、全 Jacobian 和双平方条件](geometry/quotient_catalogue.md)
- [反例构造 · 圆锥截面、椭圆倍点与七项替换搜索](geometry/constructive_conic_pencil.md)
- [四坐标的椭圆构造、亏格 61 完整提升与两个扭转商](geometry/elliptic_quadruple_construction.md)
- [573 个余数的完整局部与算术下降审计](descent/elliptic_residual_audit.md)
- [联动比例的亏格 41 截面与带符号立方恒等式](geometry/linked_ratio_and_signed_section.md)
- [双平方参数曲面、亏格 4 纤维与第一层联合筛](geometry/joint_cube_section.md)
- [可控素因子支撑的余数构造](geometry/controlled_residual_pencils.md)
- [高斯范数族的处处局部构造与第一层 K3 曲面](geometry/adelic_gaussian_pencils.md)
- [从真实右端构造正有理立方种子与六商秩筛](geometry/gaussian_cubic_bridge.md)
- [固定四项六次和的四块下降与带分母的立方种子](geometry/four_block_difference.md)
- [双方向反向平方种子与两参数割线](geometry/reverse_orbit_secants.md)
- [真实平方的立方余数入口、勾股条件与割线反解](geometry/reverse_square_fibres.md)
- [正立方余数的高斯–Eisenstein 联合下降](descent/joint_gaussian_eisenstein_cubes.md)
- [固定 57:88 的全尺度分支与双立方恒等式](descent/fixed_right_scale_branches.md)
- [40:189 的深 7 进格、秩四平方商和有理分母下界](descent/fixed_40_189_deep_charts.md)
- [联动立方锚点的全高度群商和百万倍指标筛](geometry/linked_anchor_periodic_descent.md)
- [把联合数环相位前置的双向生成](geometry/bidirectional_norm_phase_generation.md)
- [高斯相位的射影下降、倍点周期和同余构造](geometry/projective_gaussian_feedback.md)
- [勾股分支的五个立方类与后三项反向生成](geometry/pythagorean_cube_class_complements.md)
- [右侧因子平方类下降与射影比例格](geometry/gaussian_projective_and_factor_descent.md)
- [迭代高斯截面与 13 进整表示的构造](geometry/gaussian_iterated_charts.md)
- [批量分裂素数赋值、两个新高斯种子和并行比例格](geometry/gaussian_split_valuation_lattices.md)
- [高斯 K3 换斜率的五个正有理种子和右侧联合筛](geometry/gaussian_switched_slopes.md)
- [高斯 K3 亏格 1 多截面与无穷多个处处局部可补全的第一层有理点](geometry/gaussian_multisections.md)
- [右侧形式群、亏格 19 联动曲线与四个椭圆商](geometry/right_first_linked_norm.md)
- [共享横坐标的亏格 3 商、六个全高度排除与统一立方类](geometry/gaussian_cube_quotient.md)
- [显式 Mordell 种子、倒数椭圆商与三个未决比例](geometry/gaussian_mordell_anchor.md)
- [亏格 4 的四个椭圆因子、外部覆盖搜索与两个未决比例](geometry/gaussian_genus_four_split.md)
- [Eisenstein 下降封闭全部 31 个低高度联动比例](geometry/gaussian_six_linear_descent.md)
- [可变平方和系数的七个椭圆商、三重多截面障碍与联合构造筛](geometry/lambda_multisections.md)
- [共同立方类、倒数 Mordell 曲线与 43 条可变系数纤维的全高度排除](geometry/lambda_cubic_closure.md)
- [可变系数曲面六次多截面的分歧与六次数域构造](geometry/lambda_degree_six.md)
- [双平方 Mordell–Weil 筛与 393 个余数的 GMP-ECM 分层](descent/mw_and_ecm_layers.md)
- [相切子族的双向拼接、两个数域的下降与参数高度下界 1400](geometry/tangent_cover_descent.md)
- [可提升椭圆点的秩下界、显式截面与模 31 的五对约束](geometry/tangent_mordell_sections.md)
- [处处可提升且无有理点的亏格 25 圆锥截面纤维](geometry/adelic_conic_fibre.md)
- [五项的逐对全局约束、Selmer 类与逐处可解的反例纤维](descent/pair_isogeny.md)
- [指定 Selmer 类的精确矩阵与无穷排除族](descent/selmer_matrix.md) · [共享素数的跨纤维约束](descent/shared_prime_coupling.md)
- [旧矩阵之外的本原分解附加行](descent/primitive_factor_rows.md) · [模 2、3、7 的联合符号条件](descent/local_sign_patterns.md)
- [四项余数的完整整局部判据](descent/four_sixth_local.md) · [由本原因子强制的互补对平方符号](descent/complementary_pair_characters.md)
- [普遍奇赋值定理与三次互补条件](descent/odd_cyclotomic_trigger.md) · [偶余数的 2-同源附加行](descent/even_twist_row.md)
- [Eisenstein 六次幂下降、三项射线证书与五项共同坐标](descent/eisenstein_sixth_lifts.md)
- [分圆因子的三次幂障碍与亏格 2 归约](descent/cyclotomic_cubes.md) · [模 13 相消边与固定右端的首位](descent/cancelled_pairs_mod13.md)
- [三次扭转亏格 2 曲线的完整有理点证明](descent/cubic_twist_points.md)
- [三项方程分支与有界证书](theory/k3_branch_audit.md) · [四项方程的三项余数局部表](descent/three_sixth_local.md) · [第 5–11 轮附件复核](literature/rounds5_11_audit.md)
- [三项方程的秩障碍](descent/k3_cubic_rank.md) · [三同源秩上界与处处局部见证](descent/cubic_rank_bounds.md)
- [配对的三个椭圆商秩下界](descent/mordell_pair_rank.md) · [实二次域的类群与单位条件](descent/pair_quadratic_fields.md)
- [统一的三同源类群秩上界与 B2 无分歧三次扩张](descent/scholz_mordell_rank_bound.md)
- [模 43 等素数的三次分裂检验与共同类群条件](descent/cubic_frobenius_probes.md)
- [联合二同源、三同源和根数的秩障碍](descent/coupled_two_three_rank.md)
- [2 上方的理想类、精确三同源 Selmer 维数及配对障碍](descent/dyadic_class_selmer.md)
- [3 处的精确反射、偶配对类群限制与三项 B2 的模 67 联合筛选](descent/primary_reflection_b2.md)
- [配对三次类的素理想条件与跨二次域的闭环相容性](descent/primary_pair_cycles.md)
- [开簇的 Brauer 群、Kummer 下降和整点区别](geometry/open_adelic_descent.md)
- [一次独立复核后的文献说明](literature/literature_review.md)
- [失败路线及后续研究的核心问题](failed_attempts/obstructed_routes.md) · [未证明的问题](conjectures/open_conjectures.md)
- [第二轮证书脚本与候选参数接口](computation/verify_coupled_selmer.py) · [第一轮证书](computation/verify_independent_round1.py) · [Lean 4 有限证书](formalization/Round1Certificate.lean)
- [第三轮证书脚本与候选参数接口](computation/verify_primitive_rows.py) · [第三轮 Lean 局部证书](formalization/Round3Local.lean)
- [第四轮证书脚本与固定首项筛选](computation/verify_four_residual.py) · [第四轮 Lean 有限证书](formalization/Round4Local.lean)
- [第四轮论文源稿](paper/draft_round4_residual.md) · [第三轮论文源稿](paper/draft_round3_lifting.md) · [第二轮论文源稿](paper/draft_round2.md) · [第一轮论文 TeX 源稿](paper/draft_independent_round1.tex)

## 复现

当前联动族的证书与构造工具可从仓库根目录运行。模板输入格式、失败状态和开放分支见 [研究交接](RESEARCH_HANDOFF.md)。

~~~sh
python -m pip install -r computation/requirements.txt
python computation/verify_lambda_cubic_closure.py --gp gp --full-grid
gp -q -f -s 128000000 computation/search_lambda_degree_six.gp
python computation/probe_degree_six_templates.py computation/examples/degree_six_templates.json --ratio 2 1 --gp gp
~~~

以下为历史实验及基础证书目录。Python 3.12、SymPy 1.14.0、Lean 4.28.0 和 PARI/GP 2.17.4 已实跑。

~~~sh
gp -q -f computation/verify_cyclotomic_cubes.gp
gp -q -f computation/verify_twist3_descent.gp
gp -q -f computation/verify_mordell_pair_rank.gp
gp -q -f computation/verify_scholz_mordell_bound.gp
gp -q -f computation/verify_cubic_frobenius_probes.gp
gp -q -f computation/verify_coupled_two_three_rank.gp
gp -q -f computation/verify_dyadic_class_selmer.gp
gp -q -f computation/verify_primary_reflection_b2.gp
gp -q -f computation/verify_primary_pair_cycles.gp
gp -q -f computation/verify_conic_pencil.gp
gp -s 64000000 -q -f computation/verify_elliptic_quadruples.gp
python computation/search_elliptic_quadruples.py --multiples 7 --polynomial-bound 700
python computation/audit_elliptic_residuals.py --trial-bound 10000000 --full-bits 155
gp -s 512000000 -q -f computation/verify_linked_and_cubic.gp
gp -s 64000000 -q -f computation/verify_joint_geometry.gp
python computation/verify_controlled_sections.py
python computation/search_adelic_gaussian.py --bound 360 --max-hits 1000 --ranks
python computation/search_gaussian_ratio.py
gp -s 512000000 -q -f computation/search_gaussian_conic.gp
python computation/sieve_double_square_mw.py
g++ -O3 -std=c++17 computation/find_signed_cube_sections.cpp -o find_signed_cube_sections
./find_signed_cube_sections 3200 > signed_sections.txt
python computation/search_joint_cube_sections.py signed_sections.txt
python computation/audit_elliptic_residuals.py --cache candidates.json --trial-bound 10000000 --full-bits 155
python computation/ecm_residual_layers.py --candidates candidates.json --factor-cache ecm_blocks.json --report ecm_results.csv
g++ -O3 -std=c++17 computation/find_small_residuals.cpp -o find_small_residuals
./find_small_residuals 300 > small_residuals.txt
python computation/analyze_small_residuals.py small_residuals.txt --ranks
gp -s 512000000 -q -f computation/verify_tangent_sections.gp
python computation/verify_tangent_rank31.py
python computation/search_tangent_covers.py --bound 1400 --height 180
gp -s 64000000 -q -f computation/verify_adelic_conic_fibre.gp
python computation/search_conic_pencil.py --bound 45 --cube-multiples 24 --pencil-multiples 8 --skip-coarse-rejected
python computation/search_seven_specializations.py --gp gp
python computation/verify_primary_pair_cycles.py
python computation/verify_primary_reflection_b2.py
python computation/verify_dyadic_class_selmer.py
python computation/verify_coupled_two_three_rank.py
python computation/verify_cubic_frobenius_probes.py
python computation/verify_scholz_mordell_bound.py
python computation/verify_twist3_torsion.py
python computation/verify_mordell_pair_rank.py
python computation/verify_k3_cubic_rank.py
python computation/verify_cancelled_pairs13.py
python computation/verify_eisenstein_lifts.py
python computation/verify_eisenstein_lifts.py --k3-rays
python computation/verify_odd_cyclotomic.py
python computation/verify_k3_exact.py
python computation/verify_four_residual.py
python computation/verify_four_residual.py 372675286840447 1
python computation/verify_primitive_rows.py
python computation/verify_primitive_rows.py 65 3242 62714 633025 6359977
python computation/verify_coupled_selmer.py
python computation/verify_coupled_selmer.py 65 2017 408241
python computation/verify_independent_round1.py
python computation/verify_all.py
python computation/verify_round2.py
python computation/verify_round3.py
lean formalization/Round1Certificate.lean
lean formalization/Round3Local.lean
lean formalization/Round4Local.lean
lean formalization/EisensteinLift19.lean
lean formalization/CancelledPairs13.lean
lean formalization/CubicFrobenius43.lean
lean formalization/PrimaryReflection67.lean
lean formalization/PrimaryPairCycles.lean
~~~

第四轮带参数的命令接受 $f,a$，输出固定余数和阻碍本原整局部表示的素数。通过整局部筛选后，仍须判定是否存在全局整数表示。第三轮带参数的命令检查两项余数的旧矩阵和附加行。独立 Lean 文件使用 Lean 4.28.0 与自带 Std，核验有限余数和组合命题。第一轮证书另以三次 Fermat 定理为参数验证两项无解的归约。全局结论以各节证明为依据。

Eisenstein 证书也可接受单个或多个正整数参数 $D$，报告通过筛选的有序六次类。空列表排除两个非零有理六次幂之和，非空列表仍需检验平方提升。
