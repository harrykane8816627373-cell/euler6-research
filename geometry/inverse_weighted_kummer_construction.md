# 从完整五项反推带权拼接

后续以类数上界、完整双侧范数筛及镜像虚单位联筛关闭了最后两条。下面保存本构造轮的参数与中间状态。[结案证明与证书](open_weighted_mirror_closure.md)

2026-12-11。本轮在两个明确的参数盒中构造 **13 条新拼接，11 条已无条件全高度排除**。两条最大判别式分支仍缺全局证书，分别保存了 128 和 256 个定向有理圆锥起点。没有找到五项正整数反例。[新种子库一](../computation/data/inverse_weighted_seeds.json) · [新种子库二](../computation/data/inverse_weighted_seeds_low_m.json) · [覆盖审计](../computation/data/inverse_weighted_cover_audit.json) · [小权数审计](../computation/data/inverse_weighted_cover_audit_low_m.json) · [圆锥参数族证书](../computation/data/inverse_weighted_kummer_pencils.json)

## 从必要条件反向选择参数

取互素异奇偶的 $0<m<n$，令 $A=2mn$、$B=n^2-m^2$、$F=n^2+m^2$。写 $ABF=G^3K$，其中 $K$ 立方自由。精确双六次种子满足 $u^6+v^6=M d^6$。恒等式

$$
F^6-A^6-B^6=3(ABF)^2
$$

将五项补全等价为该固定拼接的 $c^6+Ms^6=3K^2z^6$ 正有理解。找到一点以后，清分母并约分

$$
(Az,Bz,Gc,Gu s/d,Gv s/d;Fz)
$$

即可恢复本原正整数反例。程序用仓库的逐项整数验证器复算。该等价式限于已经指定的勾股三边与双六次底数比。

在生成阶段先按 $R=3K^2$ 的局部六次类对勾股参数建位集索引。每个 $M$ 只需取容许的 $R$ 类并交各处位集，再检查 $pmid MK$ 及 $mathbb Z[sqrt3]$。本轮选平方自由偶权数 $M$ 和 $(M,K)=1$，保留每个 $K$ 的一个本原勾股代表。

| 参数盒 | 精确 $M$ 种子 | $K$ 类 | 小素数位集交集 | 进入实二次下降的新配对 | 通过实二次下降 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $v_0le760, nle55000$ | 7,382 | 41,607 | 1,099,736 | 1,643 | 8 |
| $v_0le350, Mle10^{16}, nle105000$ | 1,775 | 141,468 | 857,662 | 1,134 | 6 |

两个盒均保留已有的固定分母生成法和高斯参数 $rle26$。8 条与 6 条中只有 $(1372,52753)$ 重合。各盒的配对计数有交集，分支按 $(M,K)$ 去重。位集生成器以独立逐对枚举作小盒对照。

## 前置镜像域与定向理想类

对本原解，$c^3+s^3j$ 在 $j^2=-M$ 的整数环中给出

$$
(c^3+s^3j)=mathfrak p_3!prod_{qmid K}mathfrak p_q^{2v_q(K)}mathfrak b^6.
$$

当 $qmid 3K$，本原性与 $v_q(3K^2)in{1,2,4}$ 排除 $q$ 同时整除 $c,s$。范数因此只在分裂后的一侧积累坏素数指数。$qmid M$ 时平方自由性排除该共同支撑。对同一组朝向，前面的乘积必须在 $6mathrm{Cl}(mathbb Q(j))$ 中。共轭配对允许固定 3 上的一侧。若只认证实镜像类群是一个群的商，便可用 Scholz 反射给出 $r_3(mathbb Q(j))le r_3(mathbb Q(sqrt{3M}))+1$。超时保留候选类数据，不据此排除朝向。[PARI 类群认证](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html#bnfcertify)

$(1372,52753)$ 与 $(37044,79367)$ 的实镜像 $3$ 秩均认证为零。前者的虚类群为 $C_{1941924}	imes C_2$，没有九阶类。32 个朝向给出 384 个精确范数代表，12,288 个带符号配对全部排除。对 $(15223,21740)$，约化型精确计数得类数 $416661048$，与精确理想关系验证的 $C_{69443508}	imes C_6$ 同阶。全部 27,648 个带符号配对排除。此例的镜像域完整认证仍缺，这不影响虚类群的约化型证书。$(34735,37044)$ 的类数计数为 $202178304$，范数联筛剩 256 个带符号配对，最终由下述圆锥参数族关闭。

## 把幸存二类变成两个平方和一个立方

第一张亏格二图为 $v^2=3(t^6+M)$，其中 $t=c/s$、$v=3K(z/s)^3$。直接椭圆商为 $Y^2=X^3+27M$，取 $X=3t^2$ 与 $Y=3v$。其倒数商为 $Y'^2=X'^3+27M^2$，取 $X'=3M(s/c)^2$ 与 $Y'=9MK(z/c)^3$。每个良好素数从同一组原射影三元组读多个商的二下降标签，保留各商的归约极点。保存全局基，由它们的局部像筛二 Selmer 掩码。带分母对照 $(c,s,z)=(1,1,7)$ 保留联合像，正反圆锥均在参数 $(-2:1)$ 反解出 $(c/z,s/z)=(1/7,1/7)$。[PARI 二覆盖](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

设 $	heta^3=-M$。基覆盖给出 $w^2=F(u)$、$X=H(u)/w^2$。程序在 $mathbb Q(	heta)[u]$ 验证 $H-3	heta F$ 为一个常数乘多项式平方。在任意非零取值处读出常数平方类。将掩码选择的基类相乘就得到 $delta$，故解必须满足

$$
deltaeta^2=3c^2-3	heta s^2,qquad eta=b_0+b_1	heta+b_2	heta^2.
$$

右边的 $	heta^2$ 系数为零。消去该系数得到关于 $(b_0:b_1:b_2)$ 的有理圆锥。若圆锥有点，就完整参数化为三个齐次二次式。再取常数、$	heta$ 系数与范数，得到齐次形式

$$
c^2=A_4(u,w),qquad s^2=B_4(u,w),qquad
z^3=C_6(u,w),qquad A_4^3+MB_4^3=3K^2 C_6^2.
$$

程序逐项核验最后的多项式恒等式。完整提升要求两个四次式同时为有理平方，六次式为有理立方。对不通过模素数幂的掩码，另用每个本原射影方向的独立剩余幂表复核。对剩余掩码，可按这三个形式的共同方向直接筛有理参数或追踪定向理想类。

**第一对商在同一个三次域里给出同一平方类。** 因为 $X'+3	heta^2=(	heta s/c)^2(X-3	heta)$，正反图虽可互相复算，继续交同一平方类的局部像不会提供独立的全局障碍。真正更强的联筛点是让圆锥参数式与实、虚范数代表给出同一个 $(c^3:s^3:z^3)$，或使用其他商。

$(37044,79367)$ 说明了这一步的作用。它同时通过首对二覆盖、镜像域认证和双侧范数联筛。直接商掩码为 7。圆锥参数本原高度检查至 213,867,933，访问 2,414,265 个向量。之后在同一个射影像联筛中，模 89 排除 24 个带符号配对中的 16 个，模 313 排除余下 8 个，遂全高度结案。若在某素数上多项式同时归零或有坏分母，程序跳过该素数以保留可能出现的约消。

## 逐条状态

| 勾股参数 | 结论及证据 |
| --- | --- |
| $(1372,52753)$ | 第一直接商二类空。镜像与范数证书独立排除 |
| $(34735,37044)$ | 掩码 $1,2,4,7$ 的圆锥参数式分别被模 $8,17,5,8$ 排除 |
| $(15223,21740)$ | 掩码 3 的直接图至 $10^9$、对应倒数掩码 5 至 $10^8$ 无点。虚类群无条件认证后，范数联筛全高度排除 |
| $(509,45796)$ | 掩码 3 的圆锥参数式在模 11、23 各自排空 |
| $(761,5756),(729,43604)$ | 第二直接商二类空 |
| $(37044,79367)$ | 首对二覆盖和双侧范数原本均有幸存者。同一射影像联筛在模 89、313 排空 |
| $(25292,101871),(88684,97945)$ | 圆锥参数式排空全部 1 个和 8 个直接掩码 |
| $(23627,69932),(67247,73764)$ | 第一直接商二类空 |
| $(18719,37044),(28640,49221)$ | 各六张椭圆商在每张 95 秒、3.6 GB PARI 栈下仍超时。已核验 384 个定向圆锥起点 |

[余下两条的定向起点](../computation/data/inverse_weighted_open_norm_seeds.json)覆盖 3 和全部 $K$ 支撑素数上的朝向。它们满足二次范数恒等式，下一道条件是理想的三次提升及原坐标同时为立方。

## 独立从后三项直接反推

另一路先找全正本原三元组 $c^6+d^6+e^6=3W^2$。这已经完成了带权方程的坐标平方和立方约束，剩下把 $W$ 的立方自由部分实现为勾股三边乘积的立方类。为保留完整性，按五个两两互素的勾股因子逆向分配支撑。此条件及小支撑禁阻见[已有证明](pythagorean_cube_class_complements.md)。

把逐三元组同余测试改为六张位集按「前两项和的剩余」反取第三项。原有模筛和精确平方核验保持一致。检查到本原后三项最大底数 40,000。248,813,215,860 个非降序三元组通过位集覆盖，23,106,326 个进入精确平方核验，得到 25 个平方种子，比旧窗口新增 10 个。其中 6 个立方支撑少于三，4 个由五因子联筛全高度排除。每条精确种子列在[后三项扩展证书](../computation/data/pythagorean_cube_classes_extended.json)。

## 复算

以下命令在仓库根目录执行，`gp` 可替换为本地 PARI/GP 可执行文件。完整覆盖基的重新生成需要相应栈容量。保存数据可以直接复核标签和圆锥参数式。

```sh
python computation/generate_inverse_weighted_joins.py --out seeds.json
python computation/generate_inverse_weighted_joins.py --v0-bound 350 --n-bound 105000 --max-m 10000000000000000 --out seeds-low.json
python computation/audit_inverse_weighted_joins.py --gp gp --in seeds-low.json --norm-support --cover-timeout 30 --class-timeout 25 --stack-mb 1600 --out audit-low.json
python computation/audit_inverse_weighted_joins.py --in computation/data/inverse_weighted_seeds.json --replay-covers computation/data/inverse_weighted_cover_audit.json --out replay.json
python computation/construct_inverse_kummer_pencil.py --gp gp --seeds seeds-low.json --covers audit-low.json --tag 37044 79367 --prime-limit 1200 --height 1000000000 --budget 3000000 --out pencils.json
python computation/couple_inverse_kummer_norms.py --gp gp --seeds seeds-low.json --audit audit-low.json --pencils pencils.json --out coupled.json
python computation/construct_oriented_norm_seeds.py --gp gp --source seeds.json --tag 18719 37044 --tag 28640 49221 --full --out open-norm-seeds.json
g++ -O3 -std=c++17 -fopenmp computation/count_imaginary_reduced_forms.cpp -o reduced-forms
./reduced-forms 107057358155472986 8 > count.json
python computation/audit_inverse_weighted_joins.py --gp gp --in seeds.json --tag 15223 21740 --replay-covers replay.json --reduced-class-count count.json --out class-certificate.json
g++ -O3 -std=c++17 computation/search_pythagorean_complements.cpp -o complements
./complements 40000 > complements.csv 2> complement-counts.json
python computation/verify_pythagorean_cube_classes.py complements.csv complement-counts.json --gp gp --json complements.json
```
