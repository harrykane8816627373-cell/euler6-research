# 从目标分配二次与四次范数

把一个已固定的三项余数写成 $N=F^6-A^6-B^6-C^6>0$，寻找两个正有理六次幂的补全。勾股输入先用 $N=3K^2-c^6$ 约去已知公因子的六次幂。本轮在同一个有理比例上固定二次和四次因子的六次类，再用高斯下降、Eisenstein 下降和椭圆商联筛。五项正整数反例仍未找到。[上轮的双分母构造](gaussian_factor_transfer_for_triangle_remainders.md)

## 二次与四次因子必须用同一比例

先除去 $N$ 的整数六次幂部分。对剩下的六次幂自由 $N$，设 $u^6+v^6=N h^6$，$\gcd(u,v,h)=1$。若素数同时整除 $u,v$，它的六次幂就整除 $N$，故 $u,v$ 互素。设
$$
U=u^2+v^2,\qquad V=u^4-u^2v^2+v^4.
$$
$3\nmid U$，且 $V\equiv 3v^4\bmod U$，所以 $\gcd(U,V)=1$。$V$ 只含 $1\bmod12$ 的素因子。$2$ 在 $U$ 中至多一次，所有 $5\bmod12$ 的支撑幂也只能进 $U$。余下的 $1\bmod12$ 支撑幂按整块分配，得到
$$
N=LQ,\qquad U=Lh_1^6,\qquad V=Qh_2^6,\qquad \gcd(h_1,h_2)=1,\qquad h=h_1h_2 .
$$

在奇素数 $\ell>3$ 的射影方向取 $l=u^2+v^2$、$q=u^4-u^2v^2+v^4$ 的剩余类。如果四个 $l,q,L,Q$ 都是单位，则存在同一个射影缩放使两式同时过关，当且仅当
$$
l/L\in\mathbb F_\ell^{\times2},\qquad (q/l^2)/(Q/L^2)\in\mathbb F_\ell^{\times6}.
$$
第一式允许缩放二次因子，第二式在该缩放下保持不变。若 $l=0$ 或 $q=0$，保留合法分母图，在非零的一边比较平方类。在原支撑处对应 $(3Q/\ell)=1$ 或 $((t^2+1)L/\ell)=1$，其中 $t^4-t^2+1=0\bmod\ell$。后式的符号与四个根的选择无关，因为它们只差变号和求逆。2、3 处分别用模 16、9 的本原坐标枚举。代码用小素数的全仿射扫描独立复核共同缩放判据。[实现与对照](../computation/audit_split_norm_classes.py)

## 预先把一个范数做成精确六次幂

按高斯素因子朝向选 $N(z)=L$ 的本原 $z=z_1+iz_2$。由 $\gcd(u,v)=1$，可以写成 $u+iv=z(r+is)^6$，整体单位可通过变号或交换坐标吸收。记
$$
\Gamma_z(r,s)=V\bigl(\operatorname{Re}(z(r+is)^6),\operatorname{Im}(z(r+is)^6)\bigr).
$$
这样 $U=L(r^2+s^2)^6$ 已是精确恒等式，剩下一条 $\Gamma_z=Qh_2^6$。实际目标的支撑素数可在枚举格向量之前使用。

- 若 $\ell\mid L$，$z$ 的分裂分量有一个消失。保留本原性时，另一分量缩放一个六次幂，所以 $V(z)/Q$ 必须已经是单位六次类。
- 若 $\ell\mid Q$，令 $t=u/v$ 为四次因子的模 $\ell$ 根，并写 $z_\pm=z_1\pm iz_2$。用两个分量相除，得到
$$
\left(\frac{r+is}{r-is}\right)^6
=\frac{t+i}{t-i}\frac{z_-}{z_+}.
$$
检查四个 $t$ 即可排除指定朝向，即使 $\ell$ 很大也无需遍历整个有限域。
- 在可行朝向上，先指定一个素数进入 $h_1=r^2+s^2$，另一个进入 $h_2$，对四次根作 Hensel 提升，再与目标局部类的射影方向组合。让分母进入格条件后才生成底数。[高斯分支和格工具](../computation/steer_split_norm_lattices.py)

## 两类有限输入的全高度结论

下表计数的是固定三项的目标记录。每个目标的两项补全允许任意有理分母和分子。基础筛 $p\le421$ 检查 2、3 和不能承担分母的惰性素数；每个通过基础筛的余数都以 PARI/GP 严格分解。对分解所得的全部分配检查同一比例。通过该步的分配继续用 Euler 四次式排除平方 $Q$，并核验其余高斯朝向。相等底数另由 $N=2t^6$ 精确检验。[Euler 四次式在仓库中的证明](../descent/pair_isogeny.md#euler-四次式的判定)

| 输入 | 固定余数 | 基础筛后完整分解 | 首轮剩余分配 | Euler 四次式排除分配 | 高斯朝向通过 | 完整补全 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 原 263 组与新 120 组勾股参数，奇 $c\le360$，$c$ 与 21 互素 | 39,449 | 1,938 | 690 | 635 | 1 | 0 |
| 八组固定 $F,A,B$，第三个整底数 $1\le C\le2245$，余数为正 | 15,484 | 40 | 13 | 12 | 0 | 0 |

这关闭了原来从 9,506 个实际双六次对匹配过的全部 39,449 个勾股余数。一般三加二只关闭表中的固定 $F,A,B,C$；若 $C$ 是未枚举的有理坐标，仍可产生新目标。表中的最后一条朝向需要下一节的全局检验。[勾股完整分解及分配](../computation/data/target_norm_classes_triangle.json) · [一般三加二分配](../computation/data/target_norm_classes_general.json)

## 唯一留下的高斯覆盖处处局部可解

勾股参数 $(m,n,c)=(1715,4428,187)$ 对应 $F=22548409$。约去 $42^6$ 后，
$$
N=17804156477085578082932591181462866
=2\cdot17^2\cdot7377697\cdot4175156405541093861969001 .
$$
唯一通过高斯筛的朝向是
$$
L=2413240402402752252218082578,\quad Q=7377697,\quad
z=18903619984037+45341962395797i .
$$
覆盖 $\Gamma_z(r,s)=Qh_2^6$ 的亏格为 55。其二元 24 次式是 4 个相异四次根的逆像。复合映射 $u:v$ 在分裂坐标中为缩放后的六次幂映射。4 根均避开它的两个分歧值，因此有 24 个简单零点。对次数 6 的覆盖应用 Riemann–Hurwitz 得 $2g-2=-12+24\cdot5$。

同样的简单零点论证适用于 $p\nmid 6LQ$ 的约化。对 $p>12100$，Hasse–Weil 下界 $p+1-110\sqrt p>0$ 保证有平滑剩余点。逐一记录其余 1,444 个良素数的射影见证。遇到 $\Gamma_z=0\bmod p$ 的方向，用简单零点作 Hensel 提升。2、3 处用精确单位六次类；支撑上，$\ell\mid L$ 取 $r:s=1:0$，$\ell\mid Q$ 直接合成 $\Gamma_z\equiv Q\bmod\ell^2$ 的 24 条提升。实处取非零参数便有正根。这给出高斯覆盖的完整局部可解证书。[全部局部见证](../computation/data/target_norm_cover_certificate.json) · [两项有理六次幂的局部与椭圆商方法](https://doi.org/10.4153/S0008439522000157)

## 两条全局路线关闭该覆盖

第一条取 $t=u/v$，把 $V=Qh_2^6$ 送到
$$
E_Q:Y^2=X(X^2-QX+Q^2),
\qquad X=Qt^2,\qquad Y=Q^2 u h_2^3/v^3 .
$$
所有所求点给 $X>0$。PARI/GP 在该商及其二同源商上均给出秩区间 $[0,0]$，Cassels 配对读数为 2。$E_Q$ 在 5、7、11、13、17 的群阶分别为 4、8、16、12、20。首两处约化限制挠群阶整除 4。若某点的二倍为 $(0,0)$，倍点公式强制 $X=\pm Q$。此时 $Y^2=Q^3$ 或 $-3Q^3$，均无有理解。故 $E_Q(\mathbb Q)=\{O,(0,0)\}$。[PARI 的秩上下界及 Cassels 配对](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

第二条在 Eisenstein 整数中写 $u^2+\omega v^2=\eta\pi J^6$，其中 $\pi$ 是 $7377697$ 的两种朝向之一，$\eta$ 为六个单位之一。两分量须为平方，两分量和还须在 $L$ 的六次类。模 16 分别只留下 $\eta=1+\omega$，这两个朝向在模 27 都失败。各完备域可以各自选单位，全局分解只能用同一个。两条证书各自关闭此余数。覆盖的有理边界也为空。若 $u$ 或 $v$ 为零，非零坐标的四次幂等于 $Qh_2^6$ 会迫使 $Q$ 为平方；$h_2=0$ 则与四次因子正定矛盾。这条亏格 55 曲线因而给出 Hasse 原理失效的一例。至此，两张表的 54,933 个固定余数全部排除。[12 个单位朝向及椭圆商证书](../computation/data/target_norm_cover_certificate.json)

## 种子库记录构造达到的层次

在 $(p,q)=(5,13),(5,37),(17,13),(17,37)$ 上，先合并少数局部条件，9,216 个格在约化基双指标绝对值至 3 时共检验 72,282 个本原部分种子（按分母模板计）。无一通过最终的逐素数检验。四个非空模板的最短样本都先在 $7377697$ 处失败。$q=61$ 在同一高斯朝向连四次相消根都没有。[短格种子与失败位置](../computation/data/target_norm_steering_triangle.json)

随后把 $7377697$ 的提升及全部 $p\le509$ 的条件一起送进格，并加入其余支撑条件。由此得到 16 个不同的精确部分种子，较大整数底数有 813 至 819 位。它们逐条满足 $u^2+v^2=Lh_1^6$ 以及规定的分母赋值，四次因子在 99 个指定素数处都与 $Q$ 属于同一六次类。逐个换到更大的素数时仍会失败，最晚到 541。秩零商与单位朝向表给出了对任意高度的独立失败证书。[16 条大整数种子及精确条件](../computation/data/target_norm_cover_certificate.json)

后续把八组输入的第三项放宽至既约分母 64，并排除了相应两项补全。配合这一轮的整第三项结论，任何可能的三项解都要求三个底数的既约分母至少为 65。[后续有理窗及椭圆定向种子](rational_third_legs_and_formal_denominators.md)

## 复算

~~~sh
python computation/audit_split_norm_classes.py --source triangle --gp /path/to/gp --out triangle-classes.json
python computation/audit_split_norm_classes.py --source general --base-bound 2245 --gp /path/to/gp --out general-classes.json
python computation/steer_split_norm_lattices.py --input triangle-classes.json --out triangle-steering.json
python computation/steer_split_norm_lattices.py --input general-classes.json --out general-steering.json
python computation/certify_target_norm_cover.py --classes triangle-classes.json --steering triangle-steering.json --gp /path/to/gp --out last-cover.json
~~~
