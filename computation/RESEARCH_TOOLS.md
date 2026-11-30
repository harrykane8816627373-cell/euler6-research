# 可复用的反例搜索工具

逐轮结果进入[进展](../PROGRESS.md)，重启条件进入[失败路线](../failed_attempts/obstructed_routes.md)。以下工具的运行命令、验证对照和已经搜索的边界在对应说明中。

| 工具 | 输入与输出 | 适用范围 |
| --- | --- | --- |
| [`search_crt_five.cpp`](search_crt_five.cpp) 与 [`verify_crt_five.py`](verify_crt_five.py) | 给定右端整数区间，输出全五分支计数和首个候选 | 原五项方程，允许重复加数。报告可由独立程序核对小区间。[证明和命令](../descent/crt_five_search.md) |
| [`sieve_gaussian_ratio_lattices.py`](sieve_gaussian_ratio_lattices.py) | 从高斯倍点余数读取分母相消素数，输出格的最短长度和比例盒幸存者 | 固定高斯轨道和六个旧种子，保留有分母图。[证明和命令](../geometry/gaussian_ratio_lattices.md) |
| [`join_residual_sixth_classes.py`](join_residual_sixth_classes.py) | 重建第一层余数并独立生成右侧比例。局部键匹配后用精确开方恢复有理缩放 | 档案和新倍点的有限比例盒。可复用余数生成函数和带分母正对照。[命令](../geometry/gaussian_ratio_lattices.md#匹配独立生成的比例与余数) |
| [`search_projective_ratio_cover.py`](search_projective_ratio_cover.py) | 精确余数，输出惰性赋值证书或带逐项高度的格报告。可用 `--retry-from` 续算 | 普通有限斜率、无穷斜率及分母相消共同进入格。全高度排除和有限阴性有各自的状态。[证明和命令](../descent/projective_ratio_cover.md) |
| [`sieve_cc_hermite.py`](sieve_cc_hermite.py) | 由六次数域中的原始元生成两端，对整体范数做插值与公因式检验 | 两端均相消且底曲线可有理参数化的六次多截面。对已给端点一次覆盖全部相对缩放。[证明和命令](../geometry/cc_hermite_pencil.md) |

验收反例始终使用 [`certify_candidate`](search_elliptic_quadruples.py)，清分母并约成 $(a,b,c,d,e,f)$ 的本原正整数，再用任意精度核对原式。若某计算只通过局部条件或命中预算，应在记录中保留它的实际状态。
