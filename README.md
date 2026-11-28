# 欧拉六次幂方程的算术几何研究

研究正整数方程 $\sum_{i=1}^k x_i^6=f^6$，主问题为 $k=5$，另研究 $k=2,3,4$。本仓库保留来稿的研究目录和计算，并记录独立复核与后续研究。先读 [进展与结果分级](PROGRESS.md)。

| 项数 | 当前结论 |
|---:|---|
| 2 | 无解，由三次 Fermat 定理推出。 |
| 3 | 仅 B1、B2 可能，B3–B5 已排除。全局存在性未定。 |
| 4 | 全局存在性未定。 |
| 5 | 已有四项余数的完整整局部判据。B3、B4、B5 中的假设解必触发四个偶数项的互补对平方符号约束。全局存在性未定。 |

## 证明、文献与代码

- [基础约束、局部点及三项分支定理](theory/independent_round1.md)
- [七个亏格 2 商、全 Jacobian 和双平方条件](geometry/quotient_catalogue.md)
- [五项的逐对全局约束、Selmer 类与逐处可解的反例纤维](descent/pair_isogeny.md)
- [指定 Selmer 类的精确矩阵与无穷排除族](descent/selmer_matrix.md) · [共享素数的跨纤维约束](descent/shared_prime_coupling.md)
- [旧矩阵之外的本原分解附加行](descent/primitive_factor_rows.md) · [模 2、3、7 的联合符号条件](descent/local_sign_patterns.md)
- [四项余数的完整整局部判据](descent/four_sixth_local.md) · [由本原因子强制的互补对平方符号](descent/complementary_pair_characters.md)
- [开簇的 Brauer 群、Kummer 下降和整点区别](geometry/open_adelic_descent.md)
- [一次独立复核后的文献说明](literature/literature_review.md)
- [失败路线及后续研究的核心问题](failed_attempts/obstructed_routes.md) · [未证明的问题](conjectures/open_conjectures.md)
- [第二轮证书脚本与候选参数接口](computation/verify_coupled_selmer.py) · [第一轮证书](computation/verify_independent_round1.py) · [Lean 4 有限证书](formalization/Round1Certificate.lean)
- [第三轮证书脚本与候选参数接口](computation/verify_primitive_rows.py) · [第三轮 Lean 局部证书](formalization/Round3Local.lean)
- [第四轮证书脚本与固定首项筛选](computation/verify_four_residual.py) · [第四轮 Lean 有限证书](formalization/Round4Local.lean)
- [第四轮论文源稿](paper/draft_round4_residual.md) · [第三轮论文源稿](paper/draft_round3_lifting.md) · [第二轮论文源稿](paper/draft_round2.md) · [第一轮论文 TeX 源稿](paper/draft_independent_round1.tex)

## 复现

Python 3.12 与 SymPy 1.14.0 已实跑。以下命令从仓库根目录执行。

~~~sh
python -m pip install sympy==1.14.0
python computation/verify_four_residual.py
python computation/verify_four_residual.py 372675286840447 1
python computation/verify_primitive_rows.py
python computation/verify_primitive_rows.py 65 633025 6359977
python computation/verify_coupled_selmer.py
python computation/verify_coupled_selmer.py 65 2017 408241
python computation/verify_independent_round1.py
python computation/verify_all.py
python computation/verify_round2.py
python computation/verify_round3.py
lean formalization/Round1Certificate.lean
lean formalization/Round3Local.lean
lean formalization/Round4Local.lean
~~~

第四轮带参数的命令接受 $f,a$，输出固定余数和阻碍本原整局部表示的素数。通过整局部筛选后，仍须判定是否存在全局整数表示。第三轮带参数的命令检查两项余数的旧矩阵和附加行。独立 Lean 文件使用 Lean 4.28.0 与自带 Std，核验有限余数和组合命题。第一轮证书另以三次 Fermat 定理为参数验证两项无解的归约。全局结论以各节证明为依据。
