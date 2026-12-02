# 可复用的反例搜索工具

逐轮结果进入[进展](../PROGRESS.md)，重启条件进入[失败路线](../failed_attempts/obstructed_routes.md)。以下工具的运行命令、验证对照和已经搜索的边界在对应说明中。

| 工具 | 输入与输出 | 适用范围 |
| --- | --- | --- |
| [`search_four_square_moment.cpp`](search_four_square_moment.cpp) 与 [`audit_four_square_moment.py`](audit_four_square_moment.py) | 整数投影穷举、球面方向的三个椭圆商、同横坐标的幂次筛、定向局部构造及二次 Chabauty 输入 | 参数盒可核对小窗。秩零证书覆盖固定矩的所有尺度。返回点的有限指标盒保留约化到无穷点的分母图。[恒等式与复算](../geometry/four_square_moment.md) |
| [`search_crt_five.cpp`](search_crt_five.cpp) 与 [`verify_crt_five.py`](verify_crt_five.py) | 给定右端整数区间，输出全五分支计数和首个候选 | 原五项方程，允许重复加数。报告可由独立程序核对小区间。[证明和命令](../descent/crt_five_search.md) |
| [`sieve_gaussian_ratio_lattices.py`](sieve_gaussian_ratio_lattices.py) | 从高斯倍点余数读取分母相消素数，输出格的最短长度和比例盒幸存者 | 固定高斯轨道和六个旧种子，保留有分母图。[证明和命令](../geometry/gaussian_ratio_lattices.md) |
| [`search_gaussian_switched_slopes.py`](search_gaussian_switched_slopes.py) | 以两层倍点指标生成新斜率，用结点多项式和模最大公因子认证完整局部性，再检验右侧比例格 | 高斯 K3 的可变斜率截面，含模 $p^7$ 的分母相消分支。[证明和命令](../geometry/gaussian_switched_slopes.md) |
| [`search_gaussian_opposite_chart.py`](search_gaussian_opposite_chart.py) | 将固定项换成 $a=1$，分段搜索两层倍点指标并给出完整局部证书 | 高斯 K3 新斜率，复用换斜率结点证明。[推导和复算](../geometry/gaussian_split_valuation_lattices.md#1-换归一化构造新截面) |
| [`scan_gaussian_split_valuations.py`](scan_gaussian_split_valuations.py) 与 [`search_gaussian_valuation_lattices.py`](search_gaussian_valuation_lattices.py) | 用素数乘积模数读非零赋值，转换为 Hensel 比例格并并行枚举 | 支持两种高斯归一化。输出整数高度、格数、实际遍历和未决素数。[批量模算与比例格](../geometry/gaussian_split_valuation_lattices.md) |
| [`search_gaussian_iterated_charts.py`](search_gaussian_iterated_charts.py) 与 [`scan_gaussian_iterated_valuations.py`](scan_gaussian_iterated_valuations.py) | 两次换截面，按需切换归一化。使用结点参数与除法多项式模余式计算完整惰性支撑 | 可认证附件同图种子、新整 13 图及分裂素数赋值。输出可接已有比例格工具。[证明与复算](../geometry/gaussian_iterated_charts.md) |
| [`verify_gaussian_factor_descent.py`](verify_gaussian_factor_descent.py) | 由已查素数和剥除单位排除二次、四次因子的平方自由类 | 必要条件适用于任意比例高度。可选 PARI/GP 独立复核扭曲曲线。[证明与复算](../geometry/gaussian_projective_and_factor_descent.md) |
| [`search_gaussian_projective_ratio.py`](search_gaussian_projective_ratio.py) 与 [`gaussian_projective_ratio.cpp`](gaussian_projective_ratio.cpp) | 将单位类的射影直线并入强制相消格，使用宽整数并行穷举比例盒 | 保留无穷射影线和深相消。有限表幸存后回到精确六次幂键。[实现与范围](../geometry/gaussian_projective_and_factor_descent.md#3-射影剩余类提前进入比例格) |
| [`construct_gaussian_cubic_bridge.py`](construct_gaussian_cubic_bridge.py) | 从非挠点和高斯范数生成真右端，列出最小分母相位，再按六商秩筛保留可用的精确立方差 | 输出紧凑种子、两平方同点的局部证书与单平方商指标记录。[证明及复算](../geometry/gaussian_cubic_bridge.md) |
| [`descend_four_block_difference.py`](descend_four_block_difference.py) | 对固定四项和枚举四块六次类，按同一射影参数筛选，再由两个带符号立方商排除分配 | 接受带重复底数的单例，支持有限四项盒及指定分母界的正有理立方构造。[证明及复算](../geometry/four_block_difference.md) |
| [`search_compact_cubic_bridges.cpp`](search_compact_cubic_bridges.cpp) | 用所给四底数上界，精确匹配四项六次和与正整数立方差 | 输出可直接交给四块下降的整数匹配表。[范围及复算](../geometry/four_block_difference.md#6-复算) |
| [`sieve_quadratic_product_orbits.py`](sieve_quadratic_product_orbits.py) | 在倍点展开前，用有理实周期界与模 31 指标类判定四项和的完整局部性 | 复算模 379 独立性、小范围精确坐标及两个大指标窗。[证明和命令](../geometry/reverse_orbit_secants.md) |
| [`construct_reverse_tangent_seeds.py`](construct_reverse_tangent_seeds.py) | 固定一项六次幂，由两切平面做割线，利用局部平方类和中国剩余定理构造精确正有理点 | 记录单切线统一 3 进障碍、亏格 2 单平方覆盖及双整数项支撑下降。[计算范围](../geometry/reverse_orbit_secants.md#5-固定两个整数项的范围和复算) |
| [`audit_reverse_square_fibres.py`](audit_reverse_square_fibres.py) | 审计固定比例下的有理定项、勾股归一化余数和正立方公式 | 复用 [`search_joint_residuals.cpp`](search_joint_residuals.cpp) 的比例与立方搜索，并逐项认证完整局部性和支撑下降。[复算](../geometry/reverse_square_fibres.md#5-复算) |
| [`invert_reverse_secant.py`](invert_reverse_secant.py) | 用齐次六次投影多项式对给定三立方点回收两斜率 | 检查一般分母图及无限斜率，保留例外投影状态。[证明](../geometry/reverse_square_fibres.md#4-从目标点反解两参数割线) |
| [`verify_joint_norm_cubic_seeds.py`](verify_joint_norm_cubic_seeds.py) | 审计正立方候选，并对同一坐标对联合检查高斯与 Eisenstein 六次类 | 接收 `--positive-cubes` 的精确输出来生成分解、全局排除及有理正对照。[复算](../descent/joint_gaussian_eisenstein_cubes.md#4-复算) |
| [`generate_joint_norm_frontier.py`](generate_joint_norm_frontier.py) | 对高斯读数反查 Eisenstein 相位，结合左侧独立余数的赋值与单位类生成整数参数 | 支持坐标盒、椭圆左种子和有理输入，保留两环非单位图，精确匹配后恢复立方点。[原理和命令](../geometry/bidirectional_norm_phase_generation.md) |
| [`descend_gaussian_phase_pairs.py`](descend_gaussian_phase_pairs.py) | 用射影方向读相位局部类，以最大公因数隔离左侧支撑，并将必要条件前置到椭圆指标 | 对有解的有限局部表，通过 CRT 构造高斯根、精确右侧整数对和独立 Eisenstein 参数。[证明和命令](../geometry/projective_gaussian_feedback.md) |
| [`search_fixed_sixth_scale_branches.cpp`](search_fixed_sixth_scale_branches.cpp) 与 [`verify_fixed_sixth_scale_search.py`](verify_fixed_sixth_scale_search.py) | 对固定右侧比例，枚举 2、3 单位位置。用 `--right-unit-7` 进入右侧独占 7 进单位的三项图 | $7\mid q$ 和 $7\nmid q$ 两图分别精确匹配。右侧已有两个 7 进单位时只需前图。[范围和命令](../descent/fixed_40_189_deep_charts.md#5-复算) |
| [`audit_fixed_right_pinned.py`](audit_fixed_right_pinned.py) 与 [`audit_40_189_cube_cover.py`](audit_40_189_cube_cover.py) | 独立复核三项投影，枚举深 7 进格，再检查秩四曲线上的立方提升及双数环相位 | 输出深层首项下界与替代有理表示的分母下界。保留带分母的已知正对照。[证明和命令](../descent/fixed_40_189_deep_charts.md) |
| [`audit_linked_anchor_family.py`](audit_linked_anchor_family.py) 与 [`check_single_square_attachment.py`](check_single_square_attachment.py) | 从锚点约化周期读有限群商和两个平方条件，另核对固定常数附件的精确整数与下界 | 输出整类指标排除、锚点重建散列及惰性支撑界，保留分裂素数的分母图。[方法与复算](../geometry/linked_anchor_periodic_descent.md) |
| [`construct_dual_cubic_seeds.py`](construct_dual_cubic_seeds.py) 与 [`audit_dual_cubic_orbits.py`](audit_dual_cubic_orbits.py) | 从两项六次幂反推正整数立方分解，构造双切线与正混合点，再在二维 Mordell 指标上筛查两项的独立平方类 | 输出整数精确匹配、两方向独立的模素数证书和保留分母图的有限指标审计。[恒等式与复算](../descent/fixed_right_scale_branches.md#2-一条统一生成正立方对的恒等式) |
| [`search_fixed_cubic_collision.cpp`](search_fixed_cubic_collision.cpp) | 固定真实右侧比例 $57:88$，用高精度整同余生成左侧候选 | 保留为互素尺度图的旧对照，可复现 5153532 条正余数。[范围](../descent/joint_gaussian_eisenstein_cubes.md#3-将已经全局确定的右侧送回原式) |
| [`verify_pythagorean_cube_classes.py`](verify_pythagorean_cube_classes.py) | 对反向生成的三项余数检查五块立方类，并用三个 Mordell 商交叉复核 | 配合 [`search_pythagorean_complements.cpp`](search_pythagorean_complements.cpp) 生成 $c^6+d^6+e^6=3W^2$ 的全部精确见证。[证明和复算](../geometry/pythagorean_cube_class_complements.md) |
| [`join_residual_sixth_classes.py`](join_residual_sixth_classes.py) | 重建第一层余数并独立生成右侧比例。局部键匹配后用精确开方恢复有理缩放 | 档案和新倍点的有限比例盒。可复用余数生成函数和带分母正对照。[命令](../geometry/gaussian_ratio_lattices.md#匹配独立生成的比例与余数) |
| [`search_projective_ratio_cover.py`](search_projective_ratio_cover.py) | 精确余数，输出惰性赋值证书或带逐项高度的格报告。可用 `--retry-from` 续算 | 普通有限斜率、无穷斜率及分母相消共同进入格。全高度排除和有限阴性有各自的状态。[证明和命令](../descent/projective_ratio_cover.md) |
| [`sieve_cc_hermite.py`](sieve_cc_hermite.py) | 由六次数域中的原始元生成两端，对整体范数做插值与公因式检验 | 两端均相消且底曲线可有理参数化的六次多截面。对已给端点一次覆盖全部相对缩放。[证明和命令](../geometry/cc_hermite_pencil.md) |
| [`power_lift_cover.py`](power_lift_cover.py) | 输入一元有理函数及平方、立方或六次幂要求，计算覆盖次数、亏格和常数幂类，并检验指定参数 | 可复用的 Kummer 覆盖诊断。有幂根时输出有理函数因子式。[示例输入](examples/power_lift_covers.json) · [复算](../geometry/automatic_sextic_lifts.md#工具与复算) |
| [`verify_weighted_sextic_lift.py`](verify_weighted_sextic_lift.py) | 生成正加权族，核验非挠点，对无权缩放和剩余参数做精确搜索 | 四平方共享分支，包含 2、3、7 进证书及 $34/15$ 族的参数搜索。[证明和命令](../geometry/automatic_sextic_lifts.md) |
| [`verify_cross_prime_components.py`](verify_cross_prime_components.py) | 满二挠保守下降、良约化挠群界、小倍点和形式参数 | 验证闭合证书，并对另一条高斯秩一曲线给出跨素数全群条件。[证明和命令](../geometry/weighted_family_closure.md) |
| [`search_partial_branch.py`](search_partial_branch.py) | 先筛 2、3、7 的单位范数、系数平方类和圆锥，再构造无权立方恒等式 | 生成新的部分共享分支形状，最终平方筛保留有限与倒数齐次图。[证明和命令](../geometry/local_first_partial_branch.md) |
| [`verify_unpaired_cubic_chart.py`](verify_unpaired_cubic_chart.py) | 从平方起始项和可选的立方种子构造无权恒等式，输出配对和、分支、局部平方类及椭圆种子证书 | 对两个线性样本支持指定正参数高度和 Mordell 子群倍点范围。插值构造保留同一曲线的有理边界和正的部分提升。[证明和命令](../geometry/unpaired_cubic_chart.md) |
| [`verify_pythagorean_collision.gp`](verify_pythagorean_collision.gp) | 构造勾股模型的基本商、平方类、互易商和配对椭圆商，给出无条件秩上下界与零秩挠点 | 可检查单个模型或勾股参数盒，也能精确搜索 $e=kb$ 改型中的两个单平方商。[证明和命令](../geometry/pythagorean_collision_descent.md) |
| [`search_joint_residuals.cpp`](search_joint_residuals.cpp) 与 [`verify_joint_residuals.py`](verify_joint_residuals.py) | 枚举归一化三项，通过全部局部检验后做 Eisenstein 六次幂类下降，保留有分母图 | 两个余项高度任意。以 $F\le2800$ 盒验证，末级失败记录到具体素数。[复算命令](../geometry/seeded_joint_elliptic_lifts.md#5-复算) |
| [`verify_norm_absorption_followup.py`](verify_norm_absorption_followup.py) | 枚举等范数碰撞、验证平方权和带符号种子、符号核验九个差六次幂商并调用 GP 取秩界 | 分开记录无扭转证书、全扭转固定余数排除和有界搜索。[复算](../geometry/norm_absorption_and_joint_residuals.md#5-复算) |
| [`search_seeded_joint_lifts.py`](search_seeded_joint_lifts.py) 与 [`verify_joint_elliptic_lifts.py`](verify_joint_elliptic_lifts.py) | 从实际椭圆种子生成处处局部可解的余数，用格匹配右侧比例，或用三个商的同一有理参数直接恢复六次根 | 第一层巨大坐标可以用倍点精确保存。覆盖带分母正对照、二商部分提升对照与秩零对照。[证明、输入及复算](../geometry/seeded_joint_elliptic_lifts.md) |
| [`verify_equal_leg_cubic_seeds.py`](verify_equal_leg_cubic_seeds.py) 与 [`verify_kq_rank_queue.py`](verify_kq_rank_queue.py) | 认证对角六次纤维的完整局部性，生成有理立方点并执行九商秩与挠群筛 | 秩零、未计算、栈错误和超时分别记录。[模型及证明](../geometry/kq_moving_base_and_cubic_seeds.md) |
| [`search_kq_moving_base.py`](search_kq_moving_base.py) 与 [`search_kq_second_direction.py`](search_kq_second_direction.py) | 用椭圆奇倍生成非等主项完整基点，用立方类与二维格寻找第二自由方向 | 保留新尺度的坏素数及 Jacobi 证书。记录定向搜索的模型和坐标高度。[复算](../geometry/kq_moving_base_and_cubic_seeds.md#5-下一步与复算) |
| [`verify_kq_three_cosets.py`](verify_kq_three_cosets.py) 与 [`search_kq_filtered_thirds.py`](search_kq_filtered_thirds.py) | 对等主项六次曲线做全群三倍点陪集筛、Eisenstein 跨素数类筛，并对剩余三分点覆盖做格搜索 | 保留分母图、逐素数约束、待定立方类和坐标高度。[证明、证书及复算](../geometry/kq_three_coset_sieve.md) |
| [`search_kq_reciprocal_indices.py`](search_kq_reciprocal_indices.py) 与 [`kq_local_points.py`](kq_local_points.py) | 在原轨道、二挠点平移及两种勾股取向上，先筛倍点指标，再展开基点 | 模板包含固定坏素数的精度区间、Jacobi 和 Eisenstein 符号、组合周期与坐标展开后的完整局部复核。[证明和命令](../geometry/kq_reciprocal_index_sieve.md) |
| [`search_kq_third_parameters.cpp`](search_kq_third_parameters.cpp) 与 [`verify_kq_third_parameters.py`](verify_kq_third_parameters.py) | 用齐次低次式筛第三倍参数，再对分块做完整赋值和互反检验 | 通用搜索另可启用差平方指标筛和固定系数 Lucas 筛。[证明与命令](../geometry/kq_third_and_difference_valuations.md) |
| [`verify_kq_tangent_orbits.py`](verify_kq_tangent_orbits.py) 与 [`search_kq_positive_partial.py`](search_kq_positive_partial.py) | 对循环指标的零点和极点图作单平方检查，对正部分提升做完整分母格枚举 | 后者用同名 C++ 模筛及两个带分母正对照。逐纤维记录搜索边界。[证明与命令](../geometry/kq_signed_tangent_and_dual_direction.md) |
| [`search_kq_dual_direction.py`](search_kq_dual_direction.py) | 复核目标三分点类，构造并搜索能区分秩 1 与 2 的非零对偶覆盖 | 给出射影根、格基和高度下界，记录有界搜索。[两个覆盖](../geometry/kq_signed_tangent_and_dual_direction.md#4-两条明确的独立方向) |

验收反例始终使用 [`certify_candidate`](search_elliptic_quadruples.py)，清分母并约成 $(a,b,c,d,e,f)$ 的本原正整数，再用任意精度核对原式。若某计算只通过局部条件或命中预算，应在记录中保留它的实际状态。
