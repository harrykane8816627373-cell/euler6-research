# Scholz–Mordell 附件复核

来稿 `euler6_scholz_mordell_bound_update.zip` 包含一篇数学说明及一份 Python 脚本。SHA-256 为 `597cd5109134a28f2c3f6f4430cdcf64bf719d7bd611dfc416a76ec524c7ddcb`。复核基线为 `630c5729b19823ddb472c443089388cafe5990ac`。

1. 来稿秩上界的奇素数赋值论证有效，可用同一个局部乘积公式涵盖所有分裂奇素数。来稿在 $3\nmid d$ 的前提下漏列 $d\equiv3,7\bmod8$，例如 $d=7$。这两类的 2 均分歧。另一方面，若 $3\mid d$，可对对偶曲线除以 $3^6$ 改用单位常数模型。由此补出所有无平方因子 $d>1$ 的上界。[完整证明](../descent/scholz_mordell_rank_bound.md)
2. 来稿混用了同源 Selmer 群的出发曲线与目标曲线。正文按实际 Kummer 商标明两个二次域各对应的同源。对奇数配对且镜像类群无 3 部分的情形，精确秩结论也同时给出两个对偶同源的 Tate–Shafarevich 核的消失。[Cohen–Pazuki 命题 1.4、2.2](https://www.impan.pl/shop/en/publication/transaction/download/product/82564)
3. 来稿的 B2 七种构型表引用了基线仓库中不存在的 `k3_b2_unified_obstruction.md` 和 `odd_odd_class_group.md`。附带脚本只是按既定分支计数，对三项 B2 的九种构型没有建立数学证明。另一个有限检查只枚举了 $Y$ 为 3-单位的点，而且 $d\bmod27$ 本身不决定 $d^3\bmod729$。本仓库使用直接的差式扩张证明九种构型共同满足的结论，另由和式给出真正额外的约束。[独立证明与证书](../descent/scholz_mordell_rank_bound.md)

三次虚单位、反射及三次域判别式均有经典来源。与本题直接相关的是把差式扩张和同一个二次域的和式扩张放在一起，并用 7 的 Frobenius 区分它们。这里只记录独立推导与适用范围，未对发表优先权作判断。[Scholz 原文](https://www.digizeitschriften.de/download/pdf/243919689_0166/log20.pdf) · [Kishi–Miyake 的二次类数参数化](https://www.sciencedirect.com/science/article/pii/S0022314X99924551) · [Cohen–Thorne §§2–3](https://arxiv.org/pdf/1301.3563)
