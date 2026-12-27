# 研究进展

## 2026-12-27 · 分母五的反射构造与重复项局部判据

- **无条件构造。** 固定 $43:42$，两对带符号底数的和有最小公分母 $L=5$，允许两差有额外分母。1,920 组中恰有 1,404 组在所有完备域能开出两个平方。925 组各有无穷多个正有理三次点，在同一组的 11 个指定素数处同时满足双平方。$(215,210;7,102)$ 的 $-9P$ 在包括 3 和 7 的 20 个奇素数处通过，但在 2 处失败。[证明和显式点](geometry/reflection_denominators.md) · [验证器](computation/verify_reflection_denominators.py)
- **条件性构造。** 采用 OpenAI Math 第 386 组的秩等式，925 组中的 465 组可同时跳出 $\mathbb ZP+3\mathcal J(\mathbb Q)$。第 387 组的首项公式另给出独立方向的高度界。尚未证明新方向有非零 $\chi_2$，未独立验证两篇预印本。[假设及推导](geometry/reflection_denominators.md#4-利用-openai-math-的两条新结论) · [根数符号](computation/data/reflection_denominator5.txt) · [GP 复核](computation/reflection_denominators.gp)
- **重复项的全高度结果。** $2x^6+y^6+z^6=D>0$ 的有理局部可解性完全由 $2,3,7,19,31,223$ 决定。$(79,42;0,13)$ 处处局部可解，但商秩 $[1,1]$，严格排除。另两例 $(395,210;0,143)$ 与 $(67,42;0,19)$ 秩为 $[1,1]$ 与 $[2,2]$，分别还有 11 和 19 处的障碍。[证明、范围与三个例子](geometry/reflection_repeat.md) · [局部验证器](computation/verify_reflection_repeat.py)
- **有限搜索未命中。** 对 $43:42$ 的四个底数查最小公分母 $m\le110000$。重复项分支中 $59,65,71,79$ 与 42 的四个比例均查至 $m=10^6$。没有找到五项正整数反例，原问题仍开放。[独立四项搜索](computation/search_reflection_denominators.cpp) · [重复项搜索](computation/search_reflection_repeat.cpp)
- **复算。** 在仓库根目录执行，启用 Python 断言。省略 --search 跳过有限搜索，省略 --gp 跳过根数符号重算和秩上界复核。

~~~sh
g++ -O3 -std=c++17 -fopenmp computation/search_reflection_denominators.cpp -o reflection_denominators
g++ -O3 -std=c++17 -fopenmp computation/search_reflection_repeat.cpp -o reflection_repeat
python computation/verify_reflection_denominators.py --gp gp --search ./reflection_denominators
python computation/verify_reflection_repeat.py --search ./reflection_repeat
~~~

## 2026-12-15 · 两个反射交点的联合检验完成整数对和窗口

- **固定条件下全高度排除 84/84。** 归一化 $(F,e)=(43,42)$。若其它四个有理底数能通过换序、变号使两对和同时为整数，则不存在解。两对内部的差可有任意分母。此前两步分别排除 50 组、28 组。[本轮排除最后六组](geometry/reflection_joint.md)，并给出原整数底数上的等价配对检验。
- **五组靠同一行检验，一组靠全群读数。** 对 $(6,49),(7,12),(9,14),(11,42),(12,49)$，同时检验 $Q,P-Q$ 的两个平方类，保留无穷远图。$(16,21)$ 取得三个模 3 独立的有理点，秩区间为 $[3,3]$，仅使用 3 饱和性。整个有理点群的 $\chi_3$ 为零，目标读数为 2。[验证器](computation/verify_reflection_joint.py) · [四份新增参数证书](computation/data/reflection_joint.json)
- **五项正整数问题仍未判定。** 同一比例下无法使两对和同时为整数的情形仍待构造，其它比例也未由此排除。另由 [OpenAI Math 第 383 组定理 A 推出条件性联合根基界](geometry/reflection_heights.md)，在某个真闭集外同时限制全部底数、两项和与两项差。该推论不参与 84 组的排除。
- **复核。** 采用书面证明和计算证书，未全程形式化。以下从根目录执行，Python 启用断言。第四条省略两个参数时沿用表中基底长度。第四条输出的六组进入第五条。

~~~sh
python computation/verify_reflection_images.py
python computation/verify_reflection_fibres.py
gp -q -f -s 2000000000 computation/verify_reflection_ranks.gp
python computation/verify_reflection_selmer.py --gp gp
python computation/verify_reflection_joint.py
~~~

## 2026-12-13 · 反射构造的二下降、四次幂和同线交点

- **固定参数全高度排除再增 28 组。** 归一化取 $(F,e)=(43,42)$，两对带符号底数的和 $a,b$ 为整数。上轮 84 组余 34 组。本轮用完整二 Selmer 群的局部像排除 20 组，对 24 个剩余覆盖类加四次幂条件又排除 6 组。最后用同线交点 $P-Q$ 的平方类排除 $(7,24),(20,21)$。合计排除 **78 组**。仅余 $(6,49),(7,12),(9,14),(11,42),(12,49),(16,21)$。差的有理分母无界，窗口外的两对和未作同样排除。[完整论证与逐组表](geometry/reflection_selmer.md) · [验证器](computation/verify_reflection_selmer.py)
- **$(8,21)$ 已解决。** 无需补齐第三个独立点。唯一幸存向量 $011$ 的四次式必须为 $d^2z^4$。模 7 后 $d\in\{-3,15\}$，模 121 后仅余 $-3$，模 23 排空。判别式支撑、两张射影图和 $w=0$ 的约化均在证书中。
- **对一般解的推论。** 偶数对和为模 4 余 2 时，两个奇偶同态直接强制椭圆商秩至少为 2。另在 [OpenAI Math 383 的高度推论](geometry/reflection_heights.md)中，按两份预印本的定理给出共同分母的统一增长界，以及真闭集外更强的公因子界。未求出数值常数，78 组排除不依赖这些预印本。
- **五项问题仍开放。** 计算证书配合书面证明，未全程形式化。34 个二 Selmer 维数均已用 GP 复算，87 个基底元素另查局部可解性及独立性。下列命令从根目录执行，Python 须启用断言，最后一条每次分配 2 GB GP 栈。去掉最后一条中的两个参数可快速重放保存的基底。

~~~sh
python computation/verify_reflection_images.py
python computation/verify_reflection_fibres.py
gp -q -f -s 1200000000 computation/verify_reflection_ranks.gp
python computation/verify_reflection_selmer.py --gp gp
~~~

## 2026-12-13 · 单点反射的二进障碍与有理拐点

- **对任意本原五项解的必要条件。** 至少可在两个位置选出 $42\mid e$，余下四项任意分对和变号。椭圆商无非零有理挠点，切线起点 $P$ 无限阶。真正的双平方点 $Q$ 必在 $\mathbb ZP+3\mathcal J(\mathbb Q)$ 之外。无有理拐点时，$P,Q$ 模 3 独立，故秩至少为 2。[二进证明、另两处约化与有理拐点例外](geometry/reflection_local_images.md)
- **固定参数的全高度排除。** 固定 $(F,e)=(43,42)$，归一化后两对和为整数，实数大小及单位分布留下 84 组，全部无有理拐点。29 组局部受阻，另 21 组由秩及全群检验排除，余 34 组。后 21 组中有八组已验证处处局部可解并有正有理三次点。$(9,28)$ 的秩区间收紧为 $[3,3]$，同点双平方在模 210 排空。[无分母映射、饱和与各组数据](geometry/reflection_point_fibres.md) · [窗口复核](computation/verify_reflection_images.py)
- **五项正整数问题仍未判定。** 局部域与几何部分为书面证明。下面三项共同完成计算复核。Python 启用断言，GP 需运行到最后的验证通过信息。

~~~sh
python computation/verify_reflection_images.py
python computation/verify_reflection_fibres.py
gp -q -f -s 1200000000 computation/verify_reflection_ranks.gp
~~~

## 2026-12-13 · 排除全部光滑有理系数圆锥曲线，并检验两条单点反射纤维

- **全高度几何结论。** 五项六次超曲面不含定义在 $\mathbb Q$ 上的光滑平面圆锥曲线。上轮留下的变化中心也已排除，无需加大 1024 的高度界。三阶子式的平方性给出固定椭圆曲线 $Y^2=X^3-2275X-37150$。显式二下降证明它只有无穷远点。三进论证和 11 的两立方和障碍补齐了没有有理点的圆锥。[证明和边界](geometry/reflection_closure.md) · [独立二下降](geometry/reflection_two_descent.md) · [符号与整数核验](computation/verify_reflection_closure.py)
- **单列依赖预印本的推论。** 借助 OpenAI Math 006，得到带符号平方自由扭转中通过非退化四次条件的密度为 $1/2$。这只描述一个必要条件。无权排除不依赖该预印本。[扭转与解析秩](geometry/reflection_two_descent.md#4-带权反射为何会给出不同答案)
- **单点构造。** 固定 $(F,e,a,b)=(43,42,6,35),(43,42,7,36)$，其中 $a,b$ 是两对带符号底数的和。两条处处局部可解的纤维均有正有理三次点，椭圆商秩区间分别为 $[2,2],[3,3]$。对所用素数逐个认证饱和，模 5040、110880 排空全部双平方提升。另一个有限整数种子窗至 $F=410$ 未命中。[可逆构造和复算](geometry/reflection_point_fibres.md) · [全群筛](computation/verify_reflection_fibres.py)
- **五项正整数问题仍未判定。** 几何和下降证明以书面推导为主，Lean 只覆盖反射步骤中的有限域推论。运行以下命令复核，Python 需启用断言，GP 须输出最后的验证通过信息。

~~~sh
python computation/verify_conic_reflection.py
lean formalization/ConicReflection.lean
python computation/verify_reflection_closure.py
gp -q -f -s 1200000000 computation/verify_reflection_ranks.gp
python computation/verify_reflection_fibres.py
g++ -O3 -std=c++17 computation/search_reflection_points.cpp -o search_reflection_points
./search_reflection_points 410
~~~

## 2026-12-13 · 二次参数式必有反射，Pearson 六项替换与勾股权数密度

- **全高度结构定理。** 任意非恒定的有理二次参数式经变号和排列后都有反射交换两项、固定三项。三进首项表排除不同赋值，混合二次项迫使一个反射精确成立。剩余有理圆锥归结为一条二元二次约束及一个三项六次式分解。[证明与反解](geometry/conic_reflection.md) · [符号验算](computation/verify_conic_reflection.py) · [Lean 有限域步骤](formalization/ConicReflection.lean)
- **反射形状。** 恒定中心全部排除。两个不随尺度变化的参数各取既约高度至 1024，模 729 留下 13,133,082 对，无一通过有理六次幂检验。[行列式与空窗](geometry/conic_reflection.md#6-两个形状参数与精确空窗)
- **直接构造的精确边界。** Pearson 六项中任取三项都不能换成两个有理六次幂。四换三的 15 组中，6 组对任意分母排除，其余 9 组排除共同分母至 10。五换四剩下 5 组未判定。[分母与复算](geometry/pearson_replacements.md) · [56 组记录](computation/data/pearson_replacements.json)
- **勾股子族。** 对固定 $v$，可使 $c^6+(u^6+v^6)s^6=3W^2$ 有非零有理点的 $u$ 密度为零。另以 OpenAI Math 020 的定理 1.1 为输入，求出固定 $\gcd(v,42)=1$ 时互素条件下平方自由权数的正密度。[证明与有限对照](geometry/weighted_pair_density.md)
- 五项全正整数问题仍开放。从仓库根目录运行下列命令，Python 启用断言。第二条仅形式化反射证明的有限域推论。

~~~sh
python computation/verify_conic_reflection.py
lean formalization/ConicReflection.lean
python computation/reflection_shapes.py
python computation/pearson_replacements.py > pearson.json
python computation/weighted_pair_density.py
~~~

## 2026-12-12 · 大支撑素数的共同三次核与双侧范数同点检验

- **同一批 9,954 个权数中，整族排除累计 6,079 个。** 实二次域判据新增 3,061 个，实类和镜像指数在同一局部方向的检验再增 95 个。三批互不重叠，均允许任意右侧 $3W^2$ 和有理尺度。[证明与复算](geometry/common_kernel_blocks.md) · [实类证书](computation/data/weighted_sqrt3_family_witnesses.json) · [同点证书](computation/data/weighted_joint_family_witnesses.json)
- **45 条新拼接全部无条件全高度排除。** 用共同指数生成五个互素因子，重点权数 $95^6+233^6$ 查到 $n=10^8$，另有 35 个新权数查到 $n=2400$ 万。45 条通过镜像和普通支撑的拼接中，44 条由实二次下降关闭。最后的 $(17480516,79556999)$ 通过预筛，双侧范数与镜像联筛把 320 个组合在模 1171 时排空。[七个窗口](computation/data/kernel_block_search.json) · [逐条核对](computation/data/kernel_support_audit.json) · [最终证书](computation/data/kernel_join_closure.json)
- 二覆盖预筛用于选择方向，有 8 个权数超时。上述证明不依赖二覆盖基完整性。五项正整数问题仍开放。运行 `python computation/audit_kernel_hits.py --verify computation/data/kernel_support_audit.json` 复核 45 条的支撑与实类，最后一条和整族的独立验证见[完整命令](geometry/common_kernel_blocks.md#复算)。

## 2026-12-12 · 先排除整族，再联筛镜像与二覆盖

- **9,954 个平方自由偶权数中，2,923 个已无条件整族排除。** 用一份 $a^2+Mb^2=n^3$ 的非平凡模 9 见证，结合反射与 3 处的分歧矛盾，排除 $c^6+Ms^6=3W^2$ 的全部非零有理点。该结论允许任意右权数和有理尺度。[证明与复算](geometry/frontloaded_weighted_joins.md) · [整数证书](computation/data/weighted_family_witnesses.json)
- **新构造的 39 条不同 $(M,K)$ 全高度排除。** 28 条通过实二次下降，另 11 条通过前置镜像与二覆盖联筛及普通支撑检查，后者均被 $K$ 的大支撑素数排除。完整复核 30 个镜像空间及两组正对照。部分二覆盖基的类群认证超时，所有 39 条排除都独立由镜像证书给出。整族和固定拼接有重叠。[种子库](computation/data/frontloaded_weighted_joins.json) · [镜像证书](computation/data/frontloaded_weighted_certificates.json) · [联合窗口](computation/data/joint_weighted_windows.json)
- **独立放开勾股关系。** 正侧三底数均与 42 互素，独立约分后右侧高度至 2,000,000、正侧形状至 800，6 组匹配均未通过精确六次方检查。另将三倍平方的正侧形状扩至 60,000，28 个本原种子的勾股来源全部排除。五项正整数问题仍开放。[精确比值](computation/data/reverse_three_square_weights.json) · [28 条种子](computation/data/pythagorean_cube_classes_60000.json)
- 复核本轮证书可运行 `python computation/verify_frontloaded_joins.py --gp gp --euler-exe ./quadratic-euler-upper`。编译、搜索和独立整数复核见[完整命令](geometry/frontloaded_weighted_joins.md#复算)。

## 2026-12-11 · 镜像三次虚单位与范数筛关闭最后两条新拼接

- **$(18719,37044)$、$(28640,49221)$ 均无条件全高度结案。本批 13 条新勾股拼接全部排除。** 精确循环子群阶配合有理数 Euler 乘积上界，证明两个虚二次类群的 3 秩均为零。Scholz 反射同样排除实镜像域的非平凡无分歧循环三次扩张。[上界证明、逐条证书与复算](geometry/open_weighted_mirror_closure.md)
- **384 个朝向均有精确的三次提升。** $(18719,37044)$ 的 128 个朝向有 256 个六次根代表。双侧范数筛留下 8 个带符号配对，最后由镜像域的同一三次虚单位类在模 31、79 的矛盾全高度排除。$(28640,49221)$ 的 256 个朝向有 512 个六次根代表，全部 16,384 个带符号配对由双侧范数筛排除。[机器证书](computation/data/inverse_weighted_final_closure.json)
- 五项正整数反例仍未找到。

## 2026-12-11 · 反向构造 13 条新勾股带权拼接

- **11 条新拼接全高度排除，两条待证。** 先从完整五项恒等式取得 $M,R$ 的必要局部六次类，用索引生成新拼接。前置实镜像的 3 秩上界、虚二次的定向理想类，并在同一射影六次点读取椭圆商的二覆盖标签。余下两条已保存覆盖全部朝向的 384 个圆锥起点。[构造、复算与逐条状态](geometry/inverse_weighted_kummer_construction.md)
- **多基类掩码可以直接转成一条圆锥参数族。** 在同一个三次域里精确相乘平方类，再将圆锥参数化为两个四次平方与一个六次立方条件。$(37044,79367)$ 本来同时通过二覆盖和范数筛，最后在同一个射影像中以模 89、313 排空 24 个候选。$(15223,21740)$ 的约化型类数为 416,661,048，完整范数联筛排空 27,648 对。[参数族与联筛证书](computation/data/inverse_weighted_kummer_pencils.json)
- **直接从后三项的平方恒等式反推。** 本原后三项底数至 40,000 共得 25 个精确平方种子，其中 10 个为新增。10 个新增种子的勾股乘积立方类全部排除。五项正整数反例仍未找到。[精确种子与五因子筛](computation/data/pythagorean_cube_classes_extended.json)

## 2026-12-11 · 二覆盖与 Cassels 配对完成全部 11 条拼接结案

- **三条大权数由二 Selmer 基与完整坐标的有限域像全高度排除。** $(9261,12196)$、$(5375,14636)$ 在模 37 的所有全局类均为零，完整六次点只允许非零类。$(1593,19772)$ 的两个全局类由模 43、211 分别排除。[推导与逐条证书](geometry/large_join_two_cover_closures.md#从二-selmer-基到全局矛盾)
- **最后的 $(4192,13453)$ 由倒数椭圆商全高度排除。** 联筛两商至多剩一对二覆盖类。该覆盖的参数高度窗 $112556188$ 无点。扩大栈后的精确证书给出倒数商二 Selmer 维数 2、Cassels 配对秩 2、平凡挠群，秩为零。**原 11 条拼接全部无条件结案，五项正整数反例仍未找到。**[全局证书及批次范围](geometry/large_join_two_cover_closures.md)

## 2026-12-11 · 两条大权数由倒数椭圆商全高度结案

- **$(343,5948)$ 与 $(7244,7587)$ 无条件排除。** 两条权数的第二张亏格二图都映入 $Y^2=X^3-M^3(3K^2)^2$，其秩为零，挠子群平凡。二 Selmer 维数依次为 0、2，Cassels 配对秩依次为 0、2。原 11 条拼接剩四条。五项正整数反例仍未找到。[映射和秩证书](geometry/weighted_343_and_7244_elliptic_closure.md) · [六权数批次](computation/data/large_join_elliptic_quotients.json)
- **$(343,5948)$ 的 128 个理想朝向全部完成精确三次提升核验。** 七个单坐标范数关系直接给出所有朝向的根。镜像域的 3 处分歧虚单位及 19 上方的三次可除证书，使模 19、81 的筛选可覆盖额外的三挠类，独立关闭 104 个朝向。椭圆商排除余下 24 个。[逐朝向证书](computation/data/weighted_343_cubic_relations.json) · [镜像域证书](computation/data/weighted_343_mirror_classes.json)

## 2026-12-11 · 无分歧三次扩张全高度关闭 $(5076,5419)$

- **最小大权数无条件结案。** 实镜像域的 14,719 条精确范数关系给出一个无分歧三次扩张的 Kummer 根元。已知三阶类上的 Artin 值非零，直接排除 40 个朝向的三次提升。另认证镜像域中 $31,5419,55131337$ 上的素理想类可被 3 整除，使先前 144 个根代表的逐类局部排除覆盖全部三挠分支，关闭余下 24 个朝向。[证明与复算](geometry/minimum_large_join_artin_closure.md) · [全高度证书](computation/data/minimum_large_join_artin.json)
- **原 11 条拼接只剩六条。** 实镜像域的完整 3 秩与虚二次类群的全体九阶类仍待认证。本曲线的排除已由有限个经认证的 Artin 读数和局部像给出。五项正整数反例仍未找到。

## 2026-12-11 · 最小大权数的三阶子群、144 个三次原像及镜像域

- **无条件认证 $(5076,5419)$ 的一个三阶理想类。** 确证一个阶为 $27791761449065249043349512$ 的循环子群，64 个朝向的理想类在其已知三阶子群上的投影为 $24+20+20$。24 个朝向逐个构造三次原像，得到 144 个精确六次生成元，全部 4,608 个带符号配对已排空。其余 40 个朝向若能三次提升，类群必须含有阶 9 的元素。[推导与完整复算](geometry/minimum_large_join_cubic_lifts.md) · [逐项理想证书](computation/data/minimum_large_join_cubic_lifts.json)
- **镜像反射在 3 处给出严格秩差。** 已知阶三类的主立方生成元在两个 3 进嵌入下分别模 9 为 4、7，构造出判别式 $108M$ 的三次域并得到 $r_3(\mathbb Q(\sqrt{-M}))=r_3(\mathbb Q(\sqrt{3M}))+1$。完整 3-主部分认证仍待完成。五项正整数反例仍未找到。[精确镜像域证据](geometry/minimum_large_join_cubic_lifts.md#精确的镜像域证据)

## 2026-12-11 · 权数支撑处排空紧凑拼接，构造 1,216 个定向范数起点

- **最后两条紧凑勾股拼接全高度排除。** 重建上一轮 64、128 个幸存类配对，在 $p\mid MK$ 处检查非零嵌入与同一个立方单位的六次类。$(10636,21949)$ 由 $5,19$ 排空，$(5940,12239)$ 由 $5,11,53,61,12239,185076721$ 排空。全部四条紧凑权数结案，已独立核验 2,688 次小素数判据。[推导与复算](geometry/weighted_join_support_and_oriented_norms.md#在支撑素数处核对相同的立方坐标) · [逐类证书](computation/data/weighted_join_support_descent.json)
- **七条大权数均完成虚二次下降的平方部分。** 从原有理圆锥点按局部割线方向做 CRT，生成覆盖 $3K$ 的全部 1,216 种理想朝向，并把下一阶段归约到 $[I]\in 3\,\mathrm{Cl}(\mathbb Q(\sqrt{-M}))$。五项反例仍未找到，七条大权数仍待判定。[构造与反解](geometry/weighted_join_support_and_oriented_norms.md#从有理圆锥点构造每一种虚二次朝向) · [精确起点库](computation/data/oriented_weighted_norm_seeds.json)

## 2026-12-11 · 同一射影点的实、虚二次联合下降

- **两条紧凑勾股拼接全高度排除。** 复算旧五条匹配证书后，对 11 条仍开放拼接中的四条紧凑权数认证虚二次类群。在同一 $(c^3:s^3:z^3)$ 上联筛 13,184 个实、虚类配对，关闭 $(4663,13924)$ 和 $(10976,29875)$。其余两条分别剩 64、128 个配对，七条大权数仍待虚二次认证。[推导与复算](geometry/joint_real_imaginary_weighted_descent.md) · [全高度证书](computation/data/imaginary_weighted_join_descent.json)
- **保存 11 个本原有理圆锥起点和三个精确反解图。** 旧名单每个权数都有 $\mathbb Q$-圆锥点。三张图分别把最后一个立方条件留在 $s/z$ 或 $c/z$ 上。33 个亏格二模型的仿射横坐标高度 $<2{,}000{,}000$ 均无点。原 11 条拼接仍有九条开放，五项正整数反例仍未找到。[起点库与有界证书](computation/data/weighted_join_conic_probes.json)

## 2026-12-06 · $\mathbb{Z}[\sqrt{3}]$ 全局下降结案、11 条无阻勾股拼接格搜索、$(3,42)$ 十亿指标与非对称圆锥曲线 $7$-adic 刚性

- **上轮 5 条种子匹配记录全高度结案（`5/5 excluded_all_coordinate_heights`，`undecided=0`）**。建立加权勾股六次曲线 $c^6+M s^6=3K^2 z^6$ 的 $\mathbb{Z}[\sqrt{3}]$ 唯一分解下降与 $O(\log q)$ 闭式特征判据。此前未决的两条处处局部可解匹配 $M=1800598915117443269376129988226$ 配 $(2915,2916)$ 与 $(4621,4640)$ 均被证明为全局 Hasse 原理失效（24 个类全在模 27 与惰性范数环面 $5,17$ 或 $5,29$ 处落空）；种子 108 与 114/116 由认证素因子 $704269$ 与 $452893360009$ 局部排除。[推导与复算](geometry/sqrt3_weighted_join_descent_and_lattices.md) · [全高度证书](computation/data/sqrt3_weighted_join_closure.json)
- **构造 11 条全局 $\mathbb{Z}[\sqrt{3}]$ 无阻勾股拼接并完成 64.93 亿格向量搜索**。在 $n\le 30{,}000$ 的 11,254 个勾股立方类上共测试 61,806,968 组去重配对（两批次原始累计 61,942,016 组，含 12 个共享 $r\le 26$ 素数种子）：素数 $P$ 高斯范数池（$r\le 240$，457 种子）得 164 条处处局部、全高度关闭 157 条、留下 7 条无阻（33,216 子格查至 $|u|,|v|\le 2\times 10^{11}$，遍历 5,182,282,570 向量）；紧凑多素数池（5,047 种子，含 15–17 位整种子、分母 $5,13,17$ 与合数 `materialize` $r\le 26$）得 401 条处处局部、全高度关闭 397 条（含共享素数 $q=13$ 一例）、留下 4 条 15–17 位紧凑无阻拼接（全部 16 个存活符号约化类、5,568 子格查至 $|u|,|v|\le 10^{12}$，遍历 1,310,491,020 向量）；两批次合计遍历 38,784 子格共 6,492,773,590 个向量（去重关闭 540/551 条处处局部可解曲线）。含素数与多素数端到端 C++ 带分母正对照；有限盒内零精确立方解，全局仍开放。[素数池证书](computation/data/unobstructed_sqrt3_joins.json) · [紧凑多素数证书](computation/data/compact_sqrt3_joins.json)
- **$965:504$ 的 $(3,42)$ 轨道双臂奇指标推进至 $10^9$**。C++17 OpenMP 19 路周期筛在 1.19 秒内完成 $1\le i,j\le 10^9$（过基模与 13 处共 1,872,953,826 对），全部 7,104 个幸存对由独立除法多项式终筛关闭（`undecided=0`，最大见证素数 23473），并通过原 300 万窗逐对回归校验。[紧凑 SHA-256 证书](computation/data/cayley_3_42_extended.json)
- **$X_5$ 上低次有理曲线的普遍 $7$-adic 刚性与实对径圆锥曲线族存在性**。无任何对称假设证明 $1\le d\le 7$ 时 $m\le\lfloor(8-z_6)/(8-d)\rfloor$，从而 $d\in\{1,2,3\}$ 恒有 $m=1$ 且 $X_1\equiv\zeta X_6\pmod{7^{6k}}$；对一切 $\mathbb{Q}$-有理圆锥曲线（含 $v_7(D)$ 偶奇两支）建立 $v_7(A_1)=0<k\le\min_{j\ge 2}v_7(A_j)$，全域排除全部对称、单/双对径配对及等首项圆锥曲线。相对照地，用 100 位精度 Newton–Kantorovich 证书（$h\le 3.29\times 10^{-98}\ll\frac12$）严格证明 $U_5(\mathbb{R})$ 上存在一维光滑非对称对径实圆锥曲线族。**五项正整数反例仍未找到。**[定理与证明](geometry/asymmetric_conics_rigidity.md) · [机器证书](computation/data/asymmetric_conics_certificate.json)

## 2026-12-05 · 左右六次类联筛与两个处处局部勾股拼接

- 旧四次平方类 $2353$ 的全部 383 个勾股输入由 13、31 处全高度排除。八个一般三项余数中，七个排除了整个平方类，最后一个在 19 处排除了指定椭圆陪集的全部指标。用形式对数另构造出一条分母 37、5 处赋值为 2 的真双六次幂，两个分子各 133,756 位。[全高度证书与精确种子](computation/data/formal_denominator_joins.json)
- 从高斯条件 $u^2+v^2=2h^6$ 直接构造三项平方曲线，完整局部可解性不需要分解大余数。生成 96 条小种子和 21 条不同的双分母种子。第二分母的首个可用素数是 193。[证明与种子库](geometry/weighted_local_joins_and_triangle_square_norms.md#用高斯范数构造局部可解的三项平方曲线)
- 同一真实双六次和 $M=1800598915117443269376129988226$ 与 $(2915,2916)$、$(4621,4640)$ 两个指定勾股权数在每个完备域匹配。共享亏格二曲线的仿射有理高度至 1,000,000 无点，各有一个严格秩 1 的权数椭圆商仍无生成点。五项正整数反例未找到。[权数配对](computation/data/triangle_norm_seed_matches.json) · [有界搜索与椭圆探针](computation/data/triangle_weighted_join_probes.json)

## 2026-12-05 · 有理第三项与椭圆指标的定向分母

- 八条三项余数的任一底数若有正有理补全，其既约分母至少为 65。本轮对分母 2–64 的 19,498,722 个正既约分数排除了任意有理分母的两项补全。21,580 个余数完成严格分解，最后十条由 Eisenstein 朝向排除，其中一条另有秩零证书。[完整范围、证明及复算](geometry/rational_third_legs_and_formal_denominators.md) · [逐窗证书](computation/data/rational_third_leg_certificate.json)
- 在 $Q=2353$ 的四次扭曲商上，用两个指标的一条形式群线性同余强制指定素数承担分母。得到三条精确的双六次幂，既约分母分别为 37、73、97。最大两个分子各 71,767 位。[椭圆指标和种子库](computation/data/steered_reciprocal_norm_seeds.json)
- 两范数分配给出可逆的亏格二桥 $3r^2+Q_1w^6=L^2$。三个实际种子均通过两个椭圆读数、共同平方及原恒等式逆向复核。五项正整数反例仍未找到。[桥点、平方逆式与命令](geometry/rational_third_legs_and_formal_denominators.md#可逆的亏格二桥)

## 2026-12-05 · 指定六次类的范数构造与亏格 55 的全局障碍

- 在同一比例上分配二次和四次范数的六次类，对 1,978 个通过基础筛的余数完成严格分解。39,449 个勾股目标和 15,484 个一般三加二目标的两项有理六次补全全部排除，目标固定三项，分母无上限。[范围、证明和复算](geometry/target_norm_classes_and_local_cover.md)
- 唯一留下的高斯覆盖对应 $(m,n,c)=(1715,4428,187)$，完整核验每个完备域都有点。全局由 $Q=7377697$ 的秩零椭圆商排除，也由 12 个 Eisenstein 朝向的模 16、27 联筛独立排除。[局部见证和两种全局证书](computation/data/target_norm_cover_certificate.json)
- 把目标支撑和 $p\le509$ 的类同时加入分母格，构造 16 个部分种子。二次范数逐项精确，四次范数在 99 个素数处属于指定六次类，较大底数达 819 位。五项反例仍未找到。[短格试验和种子库](geometry/target_norm_classes_and_local_cover.md#种子库记录构造达到的层次)

## 2026-12-05 · 高斯因子分配与双分母反向构造

- 把 $u^3+iv^3$ 拆为互素的高斯线性因子与二次因子，分别分配支撑和分母。上轮 $F=5557273,8667425$ 的 96 条剩余分支在支撑处全部失败，固定二项六次目标全高度无解。另得三条精确勾股混合恒等式，其固定余数的 112 条分支也全高度排除。[证明与复算](geometry/gaussian_factor_transfer_for_triangle_remainders.md) · [三条新恒等式](computation/data/transfer_screened_triangle_remainders_large.json)
- 两个旧余数若有一项六次加一个平方的表示，既约分母必须被 13 整除。四个格窗共 1,107,932 个本原方向无命中，两例分别查完至分母 1,372,998,916 和 378,691,600。[完整分母窗](computation/data/gaussian_projective_cube_windows.json)
- 从 2、3、7 的必要赋值倒推勾股参数，在 $5001\le n\le20000$ 得到 5,051 个不同的立方类。另把分母的两个素因子分别强制进入二次与四次范数因子，从 56 种分母形状构造 9,506 条实际双六次幂。与 39,449 个勾股余数匹配，144 个配对通过初筛，但均在追加至 53 的素数中排除。五项反例未找到。[勾股参数库](computation/data/triangle_crt_pool.json) · [基础种子与扩展配对](computation/data/split_denominator_sixth_matches.json)

## 2026-12-05 · 三份附件复核、29 个固定等比候选结案和新勾股恒等式

- 29 组旧等比候选已全部在任意高度排除。本轮新增九组。$(798,761)$ 用附件的模 151 陪集证书，$(203,114)$ 和 $(532,243)$ 用同点二下降与对偶三同源联筛，其余六组由负号直接商或 Cassels–Tate 配对核排除。[证明及复算](geometry/attachment_joint_descent_and_triangle_seeds.md) · [29 组汇总与后两组证书](computation/data/geometric_combined_descent.json)
- 附件的 6 条真单平方及 31 条勾股混合种子已复核。31 个勾股余数的 476 个定向高斯图均无法同时开立方；其中 26 个余数连一边也无法开立方。$F=6505,10417$ 释放一项后的两条固定二项纤维也全高度排除。[附件核验和种子](computation/data/constructive_attachment_inputs.json) · [逐图障碍](computation/data/triangle_gaussian_single_square.json)
- 把高斯图筛前置于勾股余数生成，在 4,060 个新目标中得到两个真实三项六次幂加两个平方的起点，分别为 $F=5557273,8667425$。二项六次目标均处处局部可解，既约分母至 $10^6$ 无第一条可开立方的边。未找到五项正整数反例。[新恒等式及方向](computation/data/screened_triangle_remainders.json) · [分母窗口](computation/data/screened_triangle_single_square.json)

## 2026-12-05 · 负号商全高度排除、同源联筛与正立方尺度

- $(399,314)$、$(633,266)$ 的负号直接商 $Y^2=X^3-P^3Q$ 严格秩零，且良约化群阶互素性排除非零挠点。这一步将此前的累计排除数从 20 增至 22，后续已完成整张清单。[负号商、秩与挠点](geometry/negative_direct_and_isogeny_pullbacks.md) · [逐组证书](computation/data/negative_direct_geometric_quotient.json)
- 两个直接商继续共享一个二下降值。对同一个原六次点联筛两边，并用可对齐四次式次序的 Cassels 配对核处理仍开放的类。[直接商共同类与证书](computation/data/paired_direct_classes.json)
- $(798,761)$ 的乘积像恒在一个三同源类。合用已知共同平方类时得到两张度 12 的图，另作无条件三同源图。三窗合计 566,956 个本原向量，均未命中。[同源反解与格搜索](computation/data/product_isogeny_pullbacks.json)
- 675 次精确逆变换构造出 207 条正立方尺度，$(798,761)$ 有 27 条。两个尺度各自均有明确平方障碍，五项反例仍未找到。[正立方种子库](computation/data/positive_geometric_product_seeds.json) · [四条复算命令](geometry/negative_direct_and_isogeny_pullbacks.md#复算)

## 2026-12-05 · 乘积商二下降、二进直线与五类覆盖

- 乘积商的二下降值也等于三个倒数商的共同类。$(532,243)$、$(633,266)$ 若有正解，乘积商有理秩至少为 3，$2^\infty$-Selmer 余秩至少为 4，$3^\infty$-Selmer 余秩恰为 4。类群的普通二秩等于正负倒数商的二 Selmer 维数中较小者。[证明和根数复核](geometry/product_kummer_and_translated_covers.md) · [有限域证书](computation/data/product_kummer_link.json)
- $(798,761)$ 的五个互补商二下降类归到倍点图与同一个四次覆盖的有理平移。无条件穷举五个齐次参数窗，共 1,094,881 个本原向量，最大高度 3,369,628，均未命中。[平移与五窗](computation/data/translated_complementary_covers.json)
- 为选定类群判据的二进直线，搜 $X=2m b^2$ 的负倒数商点。在 $m\le50\,000$、奇数 $b\le10^{60}$ 的指定范数族中，217 个参数共查 335,278 个轨道元素，零命中。类群二秩上界仍待证。五项反例未找到。[三条复算命令](geometry/product_kummer_and_translated_covers.md#复算) · [二次范数证书](computation/data/negative_dyadic_line.json)

## 2026-12-05 · 倒数商的共同二下降与类数条件

- 三个倒数椭圆商从同一个六次点得到同一平方类，且在 $K=\mathbb Q(\sqrt[3]{4PQ})$ 中给出无分歧二次特征。九组未决参数的两个已知特征均彼此独立。$(532,243)$ 和 $(633,266)$ 若含正解，各自的共同类必须给出第三个独立特征，因而各自的三次域类数须被 8 整除。类群二秩上界待定。[恒等式和局部证明](geometry/shared_reciprocal_class_field.md) · [Frobenius 见证](computation/data/shared_reciprocal_classes.json)
- $(798,761)$ 若含正解，共同类或者给出第三个独立特征，或者限于同一四次覆盖上的两条分支。覆盖参数的射影高度分别查到 19,939,205 和 185,746,849，共 436,704 个本原向量无命中。五项反例仍未找到。[覆盖和窗口](computation/data/joint_reciprocal_cover.json)
- 用 `python computation/sieve_shared_reciprocal_classes.py --gp /path/to/gp --out shared.json` 复算共同平方类和联合筛，再用 `python computation/search_joint_reciprocal_cover.py --gp /path/to/gp --out joint.json` 复算四次格窗。

## 2026-12-05 · 模 $7^4$ 切线格和乘积商的 Selmer 余秩

- $(798,761)$ 的三个三次模型同时使用三个系数的全部素因子和模 $7^4$ 的切线整格，三个本原坐标盒都查至 50,526,189,573,390,366,155，共 625,475 个格线处理后的本原向量，无新点。复算使用 `python computation/search_ternary_tangent_lattices.py --out tangent.json`。[切线公式与证书](geometry/tangent_lattice_and_selmer_corank.md) · [三个坐标窗](computation/data/rank_three_tangent_lattices.json)
- 乘积椭圆商的根数为 $-1$，两个三同源 Selmer 维数恰为 $(3,1)$，$3^\infty$-Selmer 余秩恰为 3。若其 Tate–Shafarevich 群的 3-主部分有限，乘积商的有理秩恰为 3，固定均衡三次曲线有有理点。[奇偶证明](geometry/tangent_lattice_and_selmer_corank.md) · [逐素数根数](computation/data/geometric_selmer_parity.json)
- 倒数商 $Y^2=X^3+4PQ^4$ 的两个显式独立点在九组仍开放的参数上都给出了全射影障碍及相关饱和性。因此九组若有反例，倒数商必须至少秩 3。$(798,761)$ 的三个商两两不同源。五项反例仍未找到。[三个商的比较](computation/data/geometric_reciprocal_quotients.json)

## 2026-12-04 · 三同源下降再关闭四组，定位 $(798,761)$ 的三次覆盖

- 乘积椭圆商的秩上界、三种挠点偏移与有限域饱和性共同关闭 $(399,272)$、$(817,588)$、$(931,522)$、$(931,738)$。29 组等比候选累计 20 组全高度排除。复算使用 `python computation/sieve_geometric_product_rank.py --out product_rank.json`。[证明和复算](geometry/rank_three_isogeny_cubics.md) · [证书](computation/data/geometric_product_rank.json)
- $(798,761)$ 若有正六次点，乘积商必须达秩 3。其秩 3 等价于系数 $(Q-(xy)^3,Q,Q+(xy)^3)$ 的一条对角三次曲线有有理点。三个等价模型查 886,258 个既约比例，无命中。原秩三商的二下降由 8 类缩到 5 类，原商及其三同源的六个四次式扩大到仿射既约分子 $5\cdot10^7$、分母 5000，仍无新点。五项反例仍未找到。[三次模型](computation/data/rank_three_isogeny_cubics.json) · [二覆盖](computation/data/rank_three_two_covers.json)

## 2026-12-04 · 交换分母关闭 $(294,95)$，定位秩三纤维

- $(294,95)$ 的固定三加二六次曲线已全高度排除。由有符号恒等式直接生成 $Y^2=X^3+P^3Q^2$ 上的两个独立点。二下降给出秩 2、已知两点在所需素数上饱和，六处全射影模像没有公共指标。29 个旧等比参数的双点子群全部排除，其中 16 条有秩 2 证书并全高度排除。$(798,761)$ 的同一商严格为秩 3，第三独立方向存在，坐标仍未取得。复算使用 `python computation/close_geometric_complementary_quotient.py --gp /path/to/gp --rank-three-search --out complementary.json`。[构造和证明](geometry/complementary_mordell_quotients.md) · [秩区间与模表](computation/data/geometric_complementary_quotient.json)
- 一般三加二的 170 条中，乘积 Mordell 商秩零再关闭 7 条，使已关闭总数达到 20。8 个实际正立方种子均出自已排除的三条纤维。29 个对角三次比例格共精确检验 484,332 个比例，只复现两类有符号恒等式；最大的比例窗约为 $4.75\cdot10^{19}$。五项正整数反例仍未找到。[新秩零证书及正立方种子](computation/data/three_two_product_quotient.json) · [对角三次比例格](computation/data/geometric_cubic_quotients.json)

## 2026-12-04 · 从单位分布倒推，构造两个独立的 Mordell 点

- **五项反例仍未找到。** 在 $x^2,xy,y^2$ 与 $x,y$ 的三加二构造中，$(294,95)$ 的同一有理点在全部 $p\le223$ 和另外四个支撑素数处同时满足平方、立方条件，随后的 227 处排除该点。15 处联合约化排除全部双指标。进一步检验 $2,3,5,7,13$ 饱和后，该固定纤维若有正解，其 Mordell 秩至少为 3。[公式与证明](geometry/geometric_three_two.md) · [52 处证书](computation/data/geometric_three_two_lift.json)
- 一般三加二参数盒有 170 条处处局部曲线，秩零及全挠点排除 11 条，秩一饱和加模 19 再排除 2 条。等比参数扩大至 $x\le1000$ 后，29 个经过局部筛并已证两点独立的子群均有任意指标的五单位障碍。29 个第三点搜索窗只恢复各自的两条已知表示。复算使用 `python computation/audit_geometric_third_direction.py --out third.json`。[参数库](computation/data/geometric_three_two_frontier.json) · [饱和与第三点搜索](computation/data/geometric_third_direction.json)
- 31 单单位的 15 个分拆在实际右端 $F\le25000000$ 全覆盖，与 7 共用单位的分支查至 $10^8$。允许五个 31 进单位时，固定三项形状至 64，340,750 条既约分子不超过 $10^7$ 的方向在任意有理尺度下关闭。复算使用 `python computation/reverse_unit_owners.py --out units.json`。[严格范围](descent/reverse_unit_owners.md) · [有理比例证书](computation/data/reverse_projective_blocks.json)

## 2026-12-04 · 直接生成权数与亏格四的乘积覆盖

- 首末比至 800、两对底数形状各至 64，从局部系数类直接生成，不以真平方或真立方种子为输入。641 条处处局部，其中 167 条不等权，超出旧清单 141 条。474 条等权全部由 Eisenstein 下降全高度排除。[范围、证明及复算](geometry/direct_weighted_sextics_and_cubic_cover.md) · [权数与下降证书](computation/data/direct_weighted_sextics.json)
- 圆锥割线的三个整二次型给出一个亏格四的三次乘积覆盖。有限支撑上的立方赋值相容时，可以从同一参数恢复全部六个原底数。显式得到三个亏格二商及其椭圆商。非退化二次型的立方无法写成至多七个有理线性式的六次幂和，障碍已在 3 处出现。[乘积、反解与统一障碍](geometry/direct_weighted_sextics_and_cubic_cover.md)

## 2026-12-04 · 单位位置转置与更大的种子库

- **固定配对的分母完整窗至 $10^{22}$。** 按 $2,3,7,13,19,61$ 的单位位置拆成 12 张图，对每图选择一个投影并保留合法的射影无穷远。12,541,868,893 个格向量无最终候选。$1045:378$ 的两对 $(454,935),(378,1381)$ 若有反例，本原右端至少为 $1045(10^{22}+1)$。[证明及复算](geometry/transposed_sextic_1045.md) · [机器证书](computation/data/transposed_sextic_1045.json)
- **三次商与种子库。** 有符号三次商的本原齐次高度 $36898232742531428991$ 以内无点。右侧混合库扩大到 $K\le72^6$ 和分母 512，取得 106 条真单平方，新增 56 条。394 个固定三项投影全部有两项真六次的局部障碍。完整单立方盒至 1625 仍为九条。[新种子库](computation/data/denominator_mixed_seeds_72.json) · [投影与单立方证书](computation/data/moving_seed_pair_round.json)

## 2026-12-03 · 两种真实种子的交点与五项候选曲线

- 本原单立方完整整数盒扩大至 $F\le1250$，新增 $F=1045,1173$ 两条。另得到 $95:84$、$529:210$ 两个确实共享首末比例的单平方与单立方种子对。保留三个旧底数的 36 个余数全部因惰性素数的奇赋值排除有理单平方。[精确恒等式与共享图](geometry/shared_square_cube_charts.md) · [种子库](computation/data/shared_square_cube_charts.json)
- 以分母单位根生成右侧平方和立方表示。$K\le48^6$、两既约分母各至 256 的非平凡交点有 166 个六次类，29 类有真六次配对，其余 137 类取得全高度排除。另得 50 个实际单平方种子。复算使用 `python computation/denominator_mixed_seeds.py --out mixed.json`。[种子及分配证书](computation/data/denominator_mixed_seeds.json)
- 从实际种子保留一对，在 12,911,220 种搭配中得到一条处处局部可解的正五项曲线。固定首末为 $1045:378$，两对为 $(454,935),(378,1381)$。构造了在 175 处同点可开双立方的正圆锥点。转置后分母 $h\le10^{20}$ 的两张图均已排空，该固定族的本原右端若存在，至少为 $1045(10^{20}+1)$。原五项问题仍未解。[构造、范围与复算命令](geometry/shared_square_cube_charts.md#4-复算) · [有理点与格筛数据](computation/data/retained_pair_shapes.json)

## 2026-12-03 · 双表示同一余数与三百万奇指标

- **同一余数同时生成平方与立方。** 在已知 $P=(a^2,b^3)$ 的 Mordell 曲线上，倍点 $(U,Y)$ 给出 $a^6+Y^2=b^6+U^3$。二倍图在既约比例 $a<b\le10000$ 内的 590889 个正图中有 203361 个余数处处局部可补全。CRT 另生成第 11 倍的 12975 位既约分子、分母。两种直接完整提升均无命中。[推导和反解](geometry/unified_square_cube_seeds.md) · [双表示种子库](computation/data/unified_square_cube_seeds.json)
- **左侧双向匹配。** 679 个真实左余数与双表示池有九个 11 素数键碰撞，全部由模 5 或模 17 的六次类排除。精确有理六次类吻合为零。[匹配证书](computation/data/unified_square_cube_seeds.json)
- **深赋值继续排除 $965:504$ 的旧轨道。** $(6,21)$ 和 $(3,14)$ 获得任意指标排除，九条轨道的 45 种搭配累计排除 44 种。仅余 $(3,42)$，用 $15987\mid j$ 和 13 进赋值联动建稀疏格，将两臂的正奇指标查到 3000000。最后九对由 5、29、101、241 处的具体读数关闭。[形式群、稀疏枚举和证书](geometry/unified_square_cube_seeds.md#4-继续筛-965504-的真六次配对轨道)

## 2026-12-03 · 二同源上的双点恢复与高指标配对

- **两点恢复替代最后开平方。** 同源曲线的两个横坐标满足 $2X_+X_-=d(X_++X_-)$ 时，正图可从纵坐标之比直接恢复有理比例。旧 Mordell 锚点的同源像及其二挠移位在任意高度均无法给出不等配对，因两右点要求非单位正平方类。[公式、逆式及全高度障碍](geometry/cayley_sixth_pairs.md#1-用同源曲线上的两个点代替最后开平方)
- **奇倍点自动产生两项真六次幂。** 固定四次因子的平方类 $c$，九条非挠轨道可用弦截距的有理公式取回比例。最大实算例为 $t_0=42$ 的第 63 倍，两底数各 6443 位，六次和 38657 位。[构造](geometry/cayley_sixth_pairs.md#2-固定非单位类再预先生成两个真六次底数) · [种子库和摘要](computation/data/cayley_sixth_pairs.json)
- **用好坏约化筛高指标。** $529:210$ 在这九条轨道的 45 种搭配全部任意指标排除。$965:504$ 排除 42 种，余 $(3,14),(3,42),(6,21)$。两臂各查正奇指标至 262143，共 1338998 对通过有限筛。第 1、3 倍的 171 种搭配无处处局部可解者，较大指标尚待读完整赋值。[证书、界与复算](geometry/cayley_sixth_pairs.md#3-固定首末比例后的高指标筛)

## 2026-12-03 · 正单立方种子与双 Mordell 拼接

- **生成正单立方种子。** 本原整数右端 $F\le1000$ 的完整盒有七条，最小一条为 $353^6=75^6+119^6+273^6+279^6+101517^3$。把 2、3、7 处最后一项可开平方的单位分支前置后，$F\le7000$ 零命中。102 个历史七项等式的 3570 个三项压缩试验也无立方命中。[构造与范围](geometry/single_cube_mordell_join.md#3-实算所得) · [种子库与证书](computation/data/single_cube_seeds.json)
- **逐项放宽仍保留明确的全高度障碍。** 固定三个旧底数的 28 个余数和固定两个的 42 个余数，均被 2、3、7 内的某个局部条件排除任意有理补全。只保留一项时，只有 $529:210$、$965:504$ 通过完整局部检验，全局未定。结合旧高度证书及分母互素条件，共同分母分别至少为 473 和 263。[放宽结果](geometry/single_cube_mordell_join.md#3-实算所得)
- **将一个立方余数拆成两点的纵坐标类匹配。** 两条 Mordell 曲线独立生成点，左横坐标先开平方，再匹配两纵坐标的立方类。右横坐标成为平方即可完成原式。复算使用两侧前 10 个正倍数及两个有理坐标盒，恢复全部原种子。另证明正单立方模型的非恒定实线性形式恒等式不可能。[双向公式与复算命令](geometry/single_cube_mordell_join.md#4-复算与继续)

## 2026-12-03 · 全群对偶立方类、坏约化切线与第二次三同源筛

- **联合平方筛扩到整个有理群。** 从签名锚点扣除目标点后，对偶三同源的 Eisenstein 类必须满足同一全局矩阵和各处射影读数。好约化至 997 新排除 168 条共享底数和 5 条独立配对。显式切线公式加入 2、3、7 与小支撑素数后，再新增 68 条共享底数和 3 条独立配对全高度排除。[推导与证书](descent/sextic_dual_and_second_cubic_sieve.md)
- **除以 3 再读一次有理立方类。** 对偶类等于第二锚点类的倍数时，将未知点写为显式平移加 $3Q_*$，再筛同一个 $\beta(Q_*)$。共享底数再新增 9 条。三步合计新增 253 条全高度排除，共享底数累计 271 条，独立配对累计 8 条。[第二次筛与范围](descent/sextic_dual_and_second_cubic_sieve.md#3-除以-3-后再次做有理立方下降)
- **两条秩上界三的 493 曲线分流。** 两臂 $(21,17),(29,12)$ 由模 11 的对偶读数排除。两臂 $(17,14),(29,18)$ 的第二次立方类由 27 个减为 6 个，唯一额外方向的 3 种对角覆盖各查到高度 $68,117,095,998$，均无点。[精确范围与剩余目标](descent/sextic_dual_and_second_cubic_sieve.md#4-秩上界三的剩余纤维)

## 2026-12-03 · 转置、独立配对双锚点与三变量立方格

- **转置使共享底数的正点总能进入严格切线图。** 两个乘积因子互为倒数，等号由秩零椭圆曲线排除。完整参数盒至 320 得到 726 条处处局部纤维，独立复得附件的 155 条。至好素数 1657，已知双方向的模 36 陪集全空。26 条严格秩二整曲线全高度排除，另外 700 条仍可寻找新方向。[推导、参数盒和证书](geometry/shared_leg_transpose_and_crossed_cubics.md#2-共享底数的参数盒和群商)
- **不用共享底数直接生成两个签名锚点。** 四底数交叉乘积的三次恒等式在旧 26 条曲线中适用 20 条，实算得到 177 个正有理立方点，无正单平方。20 条在双方向模 36 陪集内全部关闭，整曲线未定。[恒等式与样本](geometry/shared_leg_transpose_and_crossed_cubics.md#3-两组独立底数得到双锚点)
- **把各系数的素数支撑同时放进三变量格。** 最宽立方坐标窗达 $174,375,724,034$，59 个有符号点均在已知锚点子群。$(323,210)$ 专窗到 $10,193,167,205$ 无点。另查三条曲线的 15 个新 Kummer 方向，指定有限窗内无点。7 对同扭曲移植经精确加法发现没有增加方向。[格、下降与后续入口](geometry/shared_leg_transpose_and_crossed_cubics.md#4-三变量支持格与新立方类)

## 2026-12-03 · 平方类反查、百亿尺度比与联合三同源类

- **直接验收精确六次幂。** 在 $X=\lambda a,Y=\lambda b$ 中由 $K$ 的素因子反推 $(a:b)$ 的格，再用已排除无穷点的好素数扩展。26 条曲线的最大既约比例窗达 $98,684,282,654$，无六次幂命中。另作先让两圆锥坐标共享立方类的平方窗，也无命中。[格、有限范围和分母下界](geometry/direct_cube_ratio_descent.md#3-从真实余数直接反推尺度比)
- **验证平方类换臂的边界。** 43 个原配对类至高度 65536 仅找回原配对。73 个真平方种子的 283 类额外按格扩展至最高 $10^9$，仍无法保留一组真六次幂完成换臂。两组一起换基的行列式类在高度 256 的目录内没有额外配对。[反解与失败范围](geometry/direct_cube_ratio_descent.md#2-用平方类反向选择两组底数)
- **建立新的联合三同源入口。** $Y^2=X^3+16(PQK)^2$ 上的目标立方类为 $[PQ^2]$，命中同类点后两个开立方均自动完成。26 条均须实现非挠类。秩上界为 2 的开放例为首末 $(323,210)$、两组 $10:7$ 与 $28:3$。[代数逆式与秩上界](geometry/direct_cube_ratio_descent.md#4-同时修正两个立方类的代数入口) · [证书](computation/data/coupled_cubic_quotient.json)

## 2026-12-03 · 五项联动的乘积和独立配对

- **首末比例与两组底数独立变化。** 交叉乘积恒等式可由切线自动生成一个立方差。切线比例查至 1500，两个完整局部余数均被下降关闭。独立的乘积图查 $F\le1250$、第一臂高度至 64，1077 个完整局部补全全部全高度排除。[恒等式、惰性分块与全局证书](geometry/moving_five_term_parameters.md)
- **两个配对独立后出现 26 条处处局部曲线。** 首末高度至 500、两个配对分别至 32。用素因子最低赋值和字符键产生相容输入，26 条涉及 14 个首末比例，均有精确有理圆锥曲线起点。对共同参数做 CRT，26 条在 2、3、7 处均让两个坐标同时为当地立方。[完整局部检验与实算](geometry/moving_five_term_parameters.md#3-两个独立配对和三个可变比例)
- **开始有理双立方提升。** 全部 26 条第一层曲线的横坐标高度严格小于 500000 的仿射窗无正点。最低 $PQK$ 的 16 条做 Mordell 商探测，其中 1 条秩零关闭。[共同参数和研究入口](geometry/moving_five_term_parameters.md#4-把两次开立方约束到同一个有理参数) · [机器证书](computation/data/moving_sixth_pairs.json)

## 2026-12-02 · 真平方因子对与两个立方商

- **从形状反推首项，产生六个真平方。** 反解 $\ell r=k^6D/4$ 并精确开 $\ell+r$ 的立方，得到 $F=989,1039,1049,1199,1273,2099$。完整同时过 2、3、7 的四张形状图只复现 2173 与 2245。两端平方插值的两种模板合计 2,040,332 个，均无额外有理根。[构造、失败路线和正种子](geometry/square_factor_pair_cubics.md)
- **共同尺度的全部分配结案。** 恒等式把两个立方条件限制在同一对变尺度上。八个种子的 400 个分配由小素数和支撑筛、对角立方商秩零及最后的模 229 矛盾全部排除。独立的差六次幂商证明 73 个形状中有 43 个无任意有理尺度的正补全，包含两个旧的 2、3、7 真平方种子。[联合立方与整个形状的证书](geometry/square_factor_pair_cubics.md#3-让两个立方条件进入同一个变尺度模型)
- **允许相对比例变化后留下十三条新余数。** 六个新种子固定三项时的 23 条两项余数都被局部关闭。固定两项留下 13 条通过完整整局部判据的三项余数。它们的共同分母 $q\le8192$ 已查完，仍无精确命中。[待判定入口与复算](geometry/square_factor_pair_cubics.md#5-放开两项之后的可用入口) · [机器证书](computation/data/square_shape_cubics.json)

## 2026-12-02 · 八条三项余数的分母扩展与联合比例下降

- **用三个单位位置和 GMP 扩大共同分母窗。** 八条余数完整查至 $q=8192$，首选 $F=2245$ 保留 $(1680,2016)$ 的余数查至 $q=32768$，均无精确命中。用独立 128 位整数运行核对 $q\le1024$ 的全部阶段计数。[分母图、精确计数与复算](geometry/ternary_sixth_frontier.md#2-精确分母窗)
- **固定比例和双比例给出全高度结论。** 159,584 个高度至 256 的比例纤维中，159,539 个由完全局部筛排除，再用秩零和完整挠群关闭三个。747 个由两个小比例决定的本原形状全部无法精确缩放，故八条中的任一全局解至多有一个既约比例高度不超过 256。[赋值分组、联合条件和秩证书](geometry/ternary_sixth_frontier.md#3-处处局部的固定比例)
- **首选方向。** 余数 $38408795801266326409$ 在高度 256 内仅保留 $5:39$、$47:87$、$128:177$ 三条局部比例。三条平方曲线的横坐标朴素高度小于 2000000 的仿射窗均无有理点。原五项存在性仍未判定。[全局入口](geometry/ternary_sixth_frontier.md#4-椭圆商全高度排除) · [机器证书](computation/data/ternary_sixth_frontier.json)

## 2026-12-02 · 真平方反解、有符号辅助腿与两级补全

- **反解 65 个精确平方，并提前筛最后一个立方。** 单一辅助平方图查到 $F=900$，最小全异正样本为 $29^6-4^6-5^6-12^6-16^6=23980^2$。放宽为两条符号相反的辅助腿后，2、3、7 的三位单位掩码查到 $F=4000$，得到两个真平方且同时通过三处，首项为 2173 和 2245。[恒等式、范围和种子](geometry/exact_square_frontiers.md)
- **真平方与处处局部能同时成立，固定三项仍可被全局下降关闭。** $F=2245$ 保留 $(1050,1680,2016)$ 时，余数 $37068700160641326409=1400^6+5434994403^2$ 处处可局部补两项。素数支撑的二同源矩阵为 $[1]$，Eisenstein 分配也为空，该固定比例全高度排除。[完全局部与全局证书](geometry/exact_square_frontiers.md#3-保留三项后补两项)
- **放开第二个底数后保留 8 条局部开放三项余数。** 两个种子各枚举六种保留方式。共同分母 $q\le64$ 的 18 个合法分母全部用 $7^6$ 反查，没有精确命中。另在两条秩一双商的偶六次模型中，将朴素横坐标高度查到严格小于 2000000，均只有两个仿射边界点。[范围及复算](geometry/exact_square_frontiers.md#4-放开两项后的三项分支) · [机器证书](computation/data/exact_square_frontiers.json)

## 2026-12-02 · 四项平方矩、两个同坐标商与定向局部种子

- **从同一个余数联合提升。** 令 $F^2=A^2+B^2+C^2+D^2$，将最后一项的平方条件投影到同一个 $X$ 的两个椭圆商。固定球面方向后，$X\pm6$ 同时为有理平方即可逆推原参数，最后只剩一个有理立方条件。所有固定球面方向处处有非零局部点。2 进证书排除等乘积配对。[恒等式、逆式和局部图](geometry/four_square_moment.md)
- **11 个方向全高度排除，7 个未决。** 搜索球面共同分母 $h\le18$。有一个方向的四次坐标商有真非挠点，另一个商仍可用秩零排除。两个秩为 $(1,1)$ 的互反商对已给出普通好素数、椭圆点和素数 $<100$ 的饱和检查。13 个子群盒 $|m_i|\le12$ 合计 37,824 个指标没有双平方。[范围与证书](geometry/four_square_moment.md#4-搜索与证书)
- **定向构造越过普通高度盒的早期瓶颈。** $s\le250$ 的 79,670,109 条本原投影无平方、立方或六次幂。定向 CRT 生成 73 条通过所有 $p\le53$ 的种子。紧凑整数图得到 $F=2646619$ 的四项种子，余数通过 2、3、5、7，在 11 处失败。复算由 C++、Python 和 PARI/GP 三部分组成。[复算命令](geometry/four_square_moment.md#6-复算) · [机器证书](computation/data/four_square_moment.json)
- **用辅助腿释放 5 进深相消。** 增加一个不计入六次和的有理平方，保留双商互反结构。新图在 $s\in\{343,3773,4459\}$ 生成 48,999 个通过 2、3、5、7 的余数，四个通过所有 $p\le29$，无精确平方或立方。可能的自动平方退化 $\gamma=18$ 由模 7 递降排除。[新恒等式分支与实算](geometry/four_square_moment.md#5-保留互反结构的可变方向)

## 2026-12-02 · 联动锚点的全高度群商与首百万倍

- **先限制锚点指标，再筛整个有理群类。** 2 进形式群与 7 进周期强制 $26\mid n$。11、61 的必要投影互斥，关闭所有 $n\equiv2\bmod4$ 的 $H+3E(\mathbb Q)$，其中 $H=\langle P_0,Q_0\rangle$。第 182 倍若仍可提升，其秩必至少为 3。[全高度证明](geometry/linked_anchor_periodic_descent.md#2-1161-处对整个模-3-群商的矛盾)
- **合并群商至第一百万倍。** 惰性素数单位图留 4982 个，模 3 留 2489 个，分开的群商留 49 个，合并模 180 后归零。最后的 $n=465660$ 有 43、331、1201 三素数短证书，适用于该锚点的完整剩余类。此窗排除的是 $H+180E(\mathbb Q)$。[覆盖范围与最后证书](geometry/linked_anchor_periodic_descent.md#3-多个群商筛至第一百万倍)
- **复核两个附件的精确主结果。** 从椭圆点重建第 26、182 倍并回代联动恒等式。第 182 倍的奇赋值惰性支撑查至 $10^8$ 未发现因子。固定六常数的三层相位筛与范数穷举全量复跑，12 个精确有序命中均为旧表示，单平方分母界逐项复核。[输入范围、证明与命令](geometry/linked_anchor_periodic_descent.md#4-大惰性素数的支撑及附件复核)

## 2026-12-02 · 40:189 的全尺度、深 7 进格和秩四提升

- **原式固定 $40:189$ 的八个尺度分支已查完 $F\le2000000$。** $7\mid q$ 侧有 1011377929 条正二项余数。$7\nmid q$ 时由右侧占据唯一的 7 进单位，29556 对 $(F,q)$ 中 7502 对进入三项精确匹配，两侧均零命中。后者的投影及三项模筛由独立程序全量复核。[算法和复算](descent/fixed_40_189_deep_charts.md#1-右侧独占-7-进单位)
- **把深相消转为六个加权二维格。** $7\nmid q$ 且三个左项都被 49 整除时，首项须至少为 $11037137$。更深三层的首项下界也有完整格窗证书。格中保留 $F,q$ 的公因子。[四层下界](descent/fixed_40_189_deep_charts.md#2-深层相消的最小首项)
- **秩四单平方商与有理分母下界。** $Y^2=X^3+D$ 的秩恰为 4，四方向的模 3 独立性另证。四维指标盒至 24 仅保留两条已知表示及负点。双数环把原 $D$ 的两项表示固定到唯一相位，枚举高斯范数至 $10^9$ 后，任何替代的正有理右侧共同分母至少为 $811269216212102704198315678$。[平方商及分母证明](descent/fixed_40_189_deep_charts.md#3-用秩四椭圆商寻找真实平方)

## 2026-12-02 · 57:88 尺度全分支和双立方种子

- **补全固定比例的尺度搜索。** 对 $57:88$ 将 $2\mid q$、$3\mid q$ 时的左侧单位位置嵌入 CRT。四个尺度分支均查完 $F\le2000000$，共 2149638580 条正余数，零命中。互素分支计数复现旧结果，四个短窗另以整数六次幂字典独立核对。[完整分支和复算](descent/fixed_right_scale_branches.md#1-尺度分支和完整枚举)
- **五个新紧凑种子和一条正恒等式。** 枚举 304191 个既约右对及其全部整数立方分解，新增 $40:189$ 等五例。含 $57:88$ 的六例各有两个独立 Mordell 方向。两次切线给出 $0<a/b\le2/3$ 时自动为正的有理立方表示，另从两个方向精确生成了 12 个正混合点。[恒等式与种子表](descent/fixed_right_scale_branches.md#2-一条统一生成正立方对的恒等式)
- **优先级与失败范围。** 在六例的二维指标盒 $|i|,|j|\le500$ 中，有限域筛只留已知 $\pm P$，盒内无新单平方。将 $286:591$ 和 $233:690$ 送回原式，两对的全部分支各查至 $F=1000000$，零命中。[秩下界、指标筛与定点范围](descent/fixed_right_scale_branches.md#3-较小的整数立方对和第二个椭圆方向)

## 2026-12-02 · 射影筛闭合固定相位与分块支撑

- **上一轮的 53 组具体配对全部排除。** 左图奇数倍指标扩到 23 后有 998 个独立左记录、1744 个高斯相位。原 12 个素数留下的 76 组配对，至 1009 剩两组。$4+3i$ 对应的左余数被 13859 的奇赋值排除。$28+i$ 由两条孤立线性块都为 $5\bmod12$ 排除，证明无需对大余数完全分解。[范围与证书](geometry/projective_gaussian_feedback.md#4-搜索结果与构造的边界)
- **将必要条件写进倍点指标。** 交叉固定左种子 $(78919,26124,13776,75978)$ 和右高斯相位 $28+i$，合并 19、43、61 处的完整约化周期，模 360 的 180 个奇数指标类全部排除。[全奇倍周期证书](geometry/projective_gaussian_feedback.md#3-完整周期前置到倍点指标)
- **从同一批局部条件直接构造真右侧。** 射影表保留分裂非单位图及深相消，反解高斯六次根并经 CRT 生成两对精确的本原整数右侧。各自与指定左余数在 12、13 个素数处共用六次类，均未得到精确共同尺度。新的左参数式可预先控制两条线性块的六次类。[构造、对照与复算](geometry/projective_gaussian_feedback.md#5-复算)

## 2026-12-02 · 将双数环下降前置到独立两侧的生成

- **正向生成右侧相位。** 对高斯本原读数反查可用的 Eisenstein 剩余类，合并模 13 和模 16 后才生成参数。分母 5 的高斯相消和分母 13 的 Eisenstein 相消都通过对照，两条已有单平方的旧余数在生成图的模 13 层即排除。[逆表与分母图](geometry/bidirectional_norm_phase_generation.md)
- **左侧反推右侧支撑。** 独立再生 793 个左余数，由已知素数赋值生成坐标盒外的两环相位，并把左侧单位类送回生成表。模 13 的允许类总数从 29756 降为 8320。25 个右参数过完相位和反向条件，去掉平凡类后有 18 个与同一左记录通过 2、3、7，完整键无吻合。[运行范围和阶段计数](geometry/bidirectional_norm_phase_generation.md#3-实跑范围与对照)
- **精确匹配优先。** 只有共同键通过且 $K/(LQ)$ 确为有理六次幂后，才分解右侧并展开有理立方点。脚本接受独立左四元组，局部负结果按首次失败的素数保存。[复算和外接格式](geometry/bidirectional_norm_phase_generation.md#4-复算) · [机器证书](computation/data/joint_norm_frontier.json)
- **左记录接受更深反馈。** 若高斯本原读数的 Eisenstein 范数都是单位，直接得到同一左记录可取的六次类。此前最接近的固定高斯相位由 109 排除全部 Eisenstein 参数。启用该条件后，另有 1233 个高斯相位在生成前排除，只余平凡右类过完相位筛。[反馈证书](computation/data/joint_norm_frontier_feedback.json)

## 2026-12-02 · 同一整数对的双数环下降与勾股立方类

- **从正立方反向找到真实右侧。** $U,V\le17000$ 中的 60416 个完整局部余数，原下降只留下三个。两个余数已各有一个真实平方，新高斯–Eisenstein 联合筛在模 13 完成全高度排除。第三个给出 $7708^3+3441^3=57^6+88^6$。[联合证明和逐项证书](descent/joint_gaussian_eisenstein_cubes.md)
- **固定真实右侧向左匹配。** 比例 $57:88$ 在尺度与 6 互素的图中，先检查 $F$ 的模 32、243 和 $A/F$ 的模 $7^6$。$F\le2000000$ 的 5153532 个余数经两两精确匹配全部排除。[边界和同余](descent/joint_gaussian_eisenstein_cubes.md#3-将已经全局确定的右侧送回原式)
- **勾股乘积需要三个立方支撑素数。** 本原勾股乘积由五个互素因子组成，任意三个无法同时成有理立方。反向生成至 10000 的 15 个本原后三项等式，12 个支撑不足，其余三例分别被五块同余和秩零商独立排除。这个输入盒的勾股三边高度、分母和相对缩放任意。[五块证明与复算](geometry/pythagorean_cube_class_complements.md)

## 2026-12-02 · 正立方种子的直接生成与割线反解

- **从立方余数自动保留一个真实平方。** 若 $F^6-A^6-B^6=r^3$，从 $(r,-C^2)$ 的切线直接给出两个正有理立方底数，$C$ 可在 $2C^6<r^3$ 内有理变化。两个精确对照都遇到局部障碍。小素数必要条件下，$F\le20000$ 的 270288043 组候选无新增立方锚点。[公式、对照与范围](geometry/reverse_square_fibres.md#1-立方余数直接生成正种子)
- **有理定项与勾股支撑下降。** 三个固定比例的 32358888 组正余数中，10231 组处处局部，全部被 Eisenstein 下降排除。三项平方和关系有统一 3 进障碍。两项勾股的赋值把 $42^3$ 分配到两条腿，两个试验窗的 74 个完整局部余数也全部关闭。[有理定项](geometry/reverse_square_fibres.md#2-固定比例后允许有理定项) · [勾股证明与范围](geometry/reverse_square_fibres.md#3-勾股关系给出的统一障碍和参数)
- **把割线反解化成齐次六次式。** 已精确回收一条正割线的两个有理斜率。已有真实平方的两个对照对 60 种置换均有模素数排除。$F\le45$ 的 356 个旧种子在上一轮割线图的 2136 个目标次序中均无有理逆像。[投影证明和证书](geometry/reverse_square_fibres.md#4-从目标点反解两参数割线)

两个新工具的完整命令见[复算](geometry/reverse_square_fibres.md#5-复算)。[参数证书](computation/data/reverse_square_fibres.json) · [割线逆像](computation/data/reverse_secant_inverse.json)

## 2026-12-02 · 双方向反向种子与两参数割线

- **把完整局部条件前移到指标。** 旧轨道的奇数指标至 10000001 只需有理实相位判定。新平方类 $1027513$ 上以模 379 三挠证明两个方向独立，模 31 剔除 $2i+j\equiv5\bmod10$。系数盒至 1500 剩 1013181 个完整局部指标，十位比例 $9902582741:9283041096$ 有精确证书。[判据和复算](geometry/reverse_orbit_secants.md#2-更紧凑的双方向种子)
- **关闭原切线的联合平方。** 固定一项六次幂后得到三个正有理立方底数。三例各检查 78907 个本原方向，未新增一项有理平方。统一模 9 障碍排除了签名点原切平面上任意斜率的三个平方。[全高度证明](geometry/reverse_orbit_secants.md#3-固定一项和原切线的统一障碍)
- **两切平面割线生成同一个正有理点。** 在 $Q-2P$ 上固定 $B=42$，两个斜率独立变化。中国剩余定理合成一个实数正的精确三立方点，其三项在 $p\le449$ 的 87 个素数处同时可开平方。全局三个平方待解。[割线和机器证书](geometry/reverse_orbit_secants.md#4-从两个切平面取点再做割线)
- **关闭小比例的双整数项入口。** $1139:336$ 中有一项为 42 的正整数倍时，任取另一正整数项共覆盖 29042 组正余数。8 组通过全部局部条件，均由 Eisenstein 支撑排除剩余两项的有理补全。[范围与复算](geometry/reverse_orbit_secants.md#5-固定两个整数项的范围和复算)

## 2026-12-02 · 四块下降关闭固定四项的联合平方

- **主种子全高度排除。** $K=89401195$ 的 576 种系数分配用少数素数压到两种。两种都要求两个立方之和或差等于两倍的立方，三次等差方程排除任意正有理提升。$K=67,970331546,1904037915$ 也已关闭。[下降与边界](geometry/four_block_difference.md)
- **检查两套新种子入口。** 四个互异正底数均不超过 43 的 116375 个本原四元组，均排除了任意高度的正有理 $a,f$。在底数不超过 145 的范围先精确匹配得到 38 个整数立方差，这 38 个固定四项和也全部关闭。[计算范围](geometry/four_block_difference.md#3-主种子及匹配结果)
- **新增二次块乘积商。** 43 以内的预筛幸存组全部落在平方类 3 的秩零商，进一步加素数又独立核对。先预置 2、3、7 单位项的 3981 个四元组也全部排除。新程序可对仍有其它分配的参数，以整数因子生成带指定分母界的真实立方种子。[局部证明、平方商和有理构造](geometry/four_block_difference.md)
- **反向生成种子。** 从 $43:42$ 构造非挠点，证明无穷多个奇倍同时保有二次块乘积的平方类 $9792133$，且差值可在实数域与每个 $\mathbb Z_p$ 中补成四个非零六次幂。第 5 倍有精确见证，全局四项匹配待解。[新构造与全部局部证明](geometry/four_block_difference.md#4-反向构造处处可局部匹配的差值)

运行 `python computation/descend_four_block_difference.py --pool 43 --gp gp --json four-block.json` 复算四项输入盒，完整 C++ 匹配命令和预期结果见[复算](geometry/four_block_difference.md#6-复算)及[机器证书](computation/data/four_block_difference.json)。

## 2026-12-02 · 从真右端构造已过六商的紧凑种子

- **真右端与最小分母。** 从一个非挠点的奇倍直接生成 $u^6+v^6$，用高斯范数生成左侧两项，并列出同范数的最小共同分母相位。证明保持初始固定尺度会在 7 处失败，因此进入立方桥前先改变尺度约束。[构造和固定尺度障碍](geometry/gaussian_cubic_bridge.md#1-怎样直接生成右侧有理项)
- **构造正有理立方桥并提前做秩筛。** 得到 $459^3-194^3=7^6+9^6+12^6+21^6=89401195$。六商秩为 $(1,1,1,1,2,2)$。备用 $K=67$ 也通过六商，原高斯相位 $(3,11,20,35)$ 被单平方商严格排除。[六商映射和逐项结果](geometry/gaussian_cubic_bridge.md#2-先匹配立方差再为余下平方筛选种子)
- **同一正点通过 2、3、7。** 主种子的秩 2 群中得到两个待开方坐标同时局部成平方的正有理点，二者全局平方类仍互异。四个单平方商的有限系数筛共 502500 组，无命中。相关证书和可生成无穷多个有限局部兼容点的同余类已保存。[局部构造及单平方范围](geometry/gaussian_cubic_bridge.md#3-同一有理点的局部平方及全局单平方试验)

## 2026-12-02 · 二次与四次因子的平方类下降

- **任意高度都必须有两条大素数支撑。** 两个优先点分裂素数扫至 $2\cdot10^8$。若存在有理补全，$u^2+v^2$ 必有一个区间外奇赋值的 $5\bmod12$ 素数，$u^4-u^2v^2+v^4$ 必有另一个区间外奇赋值的 $1\bmod12$ 素数。第一点的最后一个已知四次因子类同时被模 4801 的剥除单位和秩零排除。第二点还要求后一个大素数在 17 处为非平方。[证明与复核](geometry/gaussian_projective_and_factor_descent.md#2-两个优先点必须各有两个区间外的素数)
- **十一点的已知支撑均不够。** 以原分裂素数界 $5\cdot10^6$ 复算，对十一点的二次、四次因子分别排除了所有完全落在该界内的平方自由类。[十一点证书](computation/data/gaussian_factor_descent_5m.json)
- **射影比例格扩大。** 将五个小素数的单位条件提前编入格，$(9702,3,31)$ 查至 $3\cdot10^9$，$(10206,27,7)$ 查至 $3\cdot10^{11}$，无比例幸存。盒外的有理补全仍待判定。[搜索范围与复算](geometry/gaussian_projective_and_factor_descent.md#3-射影剩余类提前进入比例格)

## 2026-12-02 · 迭代换截面解除 13 进分母相消

- **附件复核。** 32 个候选逐个重算，独立确认 29 个完整局部种子和 3 个 47 进排除。附件的三个优先样本把分裂素数核验从 $10^6$ 扩至 $2\cdot10^7$，仍只发现 61 的非零模 6 赋值，另有 13 的单位缺口。[复核和新增素数范围](geometry/gaussian_iterated_charts.md#1-附件复核)
- **发现一个解除相消的分支。** 第一次倍点取 $k\equiv3\bmod6$，第二次交换时改成 $a=1$。证明最终 $D\equiv1\bmod13$。1188000 组指标产出 11 个互异的正有理种子，全部处处可局部补全。附常数支撑结果式和无穷多新斜率的证明。[13 进证明和新构造](geometry/gaussian_iterated_charts.md#2-第一次取三的倍数第二次切换归一化)
- **联合提升筛。** 十一个比例盒检查 16272970 个本原比例，均无幸存。将三点的分裂素数扩大至 $5\cdot10^7$ 后，$(13734,27,7)$ 新增两个大限制素数。最优先的 $(9702,3,31)$ 的比例盒查至 $16759828$，共同有理补全仍未找到。[筛查范围和复算](geometry/gaussian_iterated_charts.md#4-实际搜索)

## 2026-12-01 · 扩大算力，发现分裂素数赋值并搜索比例格

- **新增两个处处局部可补全的正有理种子。** 交换斜率时改用 $a=1$ 归一化，252000 组指标留下 $(882,21)$ 和 $(16758,3)$，两条新截面均有精确非挠种子。结点多项式经 $Ah^2/M$ 的替换，仍可只用模最大公因子判定额外惰性素数。[归一化变换和完整局部证明](geometry/gaussian_split_valuation_lattices.md#1-换归一化构造新截面)
- **查到单位缺口筛遗漏的分裂素数。** 七个种子分别检查 $5\cdot10^7$ 以下的 1500452 个分裂素数。合数模数计算只留下 149 次精确 $p$ 进读数，发现 41 条非零模 6 赋值，无未决项。$(9702,13)$ 和 $(11466,7)$ 的旧「13 处相消」仅描述单位缺口。[批量模计算与赋值报告](geometry/gaussian_split_valuation_lattices.md#2-用合数模数找非零赋值)
- **并行扩大联合补全范围。** 七个种子共枚举 29481519 个本原比例，无一幸存。$(9702,13)$ 覆盖至 $1831694963923384371$，$(11466,7)$ 覆盖至 $607768142444482$，两条新种子也分别查至约 $1.68\cdot10^{22}$ 和 $1.42\cdot10^{24}$。盒外全局补全仍待求解。[逐项精确边界](geometry/gaussian_split_valuation_lattices.md#3-把非零赋值变成比例同余格)

[分段复算命令与资源](geometry/gaussian_split_valuation_lattices.md#4-复算和资源) · [比例格机器证书](computation/data/gaussian_valuation_lattices.json)

## 2026-12-01 · 交换截面斜率后构造五个局部可补全的正有理种子

- **新增四条有正有理种子的截面。** 交换高斯 K3 的两个坐标参数后沿新椭圆曲线取奇数倍，保住三个平方类。171000 组指标中认证五个新种子。每个余数在实数域和全部 $\mathbb Q_p$ 都可补成两个非零六次幂。固定末次指标 35 还能证明有无穷多个不同斜率。[构造、非挠性与正性](geometry/gaussian_switched_slopes.md#1-从一条截面生成另一条有种子的截面)
- **换斜率后的惰性素数筛。** 用结点乘法群把大坏素数支撑缩到旧斜率及一个模最大公因子。$(882,35)$ 对应的结点多项式分子长 227 位，实际公因子只有 203。[支撑证明](geometry/gaussian_switched_slopes.md#2-用旧斜率控制新斜率的大坏素数)
- **有界两项联合提升。** 五个点均摆脱旧轨道的 109 进强制相消。$(9702,13)$ 和 $(11466,7)$ 只在 13 处强制相消，比例高度至 $3\cdot10^6$ 零幸存。另两点过 $3\cdot10^{11}$ 的格筛仍无匹配，$(18522,19)$ 另有比例高度下界 $266413993356309$。尚无共同有理右侧或五项反例。[范围和模 $p^7$ 格筛](geometry/gaussian_switched_slopes.md#3-右侧分母相消与有界联合检验)

运行 `python computation/search_gaussian_switched_slopes.py` 快速复核五个种子的完整局部性和比例下界。[实跑命令](geometry/gaussian_switched_slopes.md#4-复算) · [机器可读证书](computation/data/gaussian_switched_slopes.json)

## 2026-12-01 · 签名切线全高度排除与对偶独立方向

- **所有后继切线均排除。** 第四倍的共同分母 $D$ 非平方，其奇赋值好的素数在乘以 $-2$ 时保持。故第四倍及以后两个立方底数都不能是平方。新增 54 条纤维的处处局部性及正立方种子均复核。[切线与形式群证明](geometry/kq_signed_tangent_and_dual_direction.md)
- **部分提升实跑。** 71 条纤维的循环指标扩至 $|n|\le10^7$，保留零与极点图的精确平方条件，仍只有两个不同符号的边界点。另在不施加最终 2、3、7 进平方条件时保留全部分母图，142 个格模型无新增正部分提升。[两种搜索证书](computation/data/kq_joint_followup/signed_tangent_round.json)
- **锁定两条覆盖。** $134904/243697$ 的唯一目标类独立复核，搜至齐次高度 $3\times10^{14}$。$706860/731341$ 的新非零对偶覆盖区分秩 1 与秩 2，搜至 $3\times10^{15}$。两个覆盖均未找到点，九商筛无新增全高度排除。[覆盖方程、范围与秩限制](geometry/kq_signed_tangent_and_dual_direction.md#4-两条明确的独立方向)

运行 `python computation/search_kq_dual_direction.py computation/data/kq_joint_followup/signed_tangent_fibres.json --height 3000000000000000 --json covers.json` 重建两条覆盖证书。[全部复算命令](geometry/kq_signed_tangent_and_dual_direction.md#5-复算)

## 2026-12-01 · 奇倍的差平方赋值与第三倍分块下降

- **任意奇倍的指标筛。** 对 $\ell\mid(q^2-p^2)$，原轨道和平移轨道的尺度右端赋值分别为 $v_\ell(q^2-p^2)+v_\ell(n+\varepsilon)$ 和 $v_\ell(q^2-p^2)+v_\ell(n-\varepsilon)$。代入上一轮参数窗，可在计算椭圆点前排除已通过原 2、3 进初筛的 830189 个组合。另证原轨道的固定因子 $K$ 可整除消去。[一般证明和精确对照](geometry/kq_third_and_difference_valuations.md)
- **第三倍实跑。** 勾股生成元至 32767，测试统一方向限制内的 45063383 对参数。有限域预筛后 605 个进入精确复核，最后 16 个都找到明确的坏素数。一个通过旧整块互反检验的参数由新细分三次符号排除。两条第三倍轨道在这个参数窗内没有处处局部可解的新尺度。[逐项证书](computation/data/kq_joint_followup/third_parameters.json)
- **固定坏素数的 Lucas 递推。** 用 $-3+2\sqrt2$ 的整迹在 $\ell\mid UV$ 处复算原轨道及平移轨道，无需局部椭圆加法。10676 项原始射影约化对照一致，含 31 个极点图。[递推与复算](geometry/kq_third_and_difference_valuations.md#5-固定系数坏素数上的-lucas-约化)
- **通用窗口扩大。** 两种初始方向和两轨道在勾股生成元至 500、奇倍至 301 共筛 30459000 个组合，差平方条件提前排除 4623504 个。最后 11 个通过互反的指标仍有明确局部障碍，无一进入有理展开。[通用窗口证书](computation/data/kq_joint_followup/difference_indices.json)

运行 `g++ -std=c++17 -O3 computation/search_kq_third_parameters.cpp -o third_parameters` 构建参数筛。[完整复算命令](geometry/kq_third_and_difference_valuations.md#4-第三倍实跑与复算)

## 2026-12-01 · 可动主项的互反指标筛与二挠点平移

- **互反已前置。** 在椭圆倍点指标上计算三个 Jacobi 条件和两项 Eisenstein 条件，记录可重用的同余类。776 样本与附件的精确互反结果逐项相符。原轨道实扫 410200 个组合，全部在展开前排除，包括曾需展开 70814 位分母的模 661 障碍。[证明、精度与复算](geometry/kq_reciprocal_index_sieve.md)
- **新增可动主项轨道。** 二挠点平移交换 $a$ 和主项比，保留公共基平方。已把该轨道的 2、3 进必要条件写成 $n^2-1$ 的赋值同余，由 1104 个精确有理实例交叉核验。[平移及指标条件](geometry/kq_reciprocal_index_sieve.md#3-平移支及直接的-23-进指标条件)
- **双向双轨道实跑。** 勾股生成元至 300、奇倍至 151，共 5495100 个候选组合，全部在展开有理坐标前排除。固定局部检查后的 2572 个指标均得到同余证书，三次符号对前置二次条件补充排除 570 个。没有获得处处局部可解的非等主项尺度。[阶段计数](computation/data/kq_joint_followup/reciprocal_indices.json)

运行 `python computation/search_kq_reciprocal_indices.py computation/data/kq_joint_followup/equal_leg.json --json indices.json` 可复算小盒。[扩大范围的命令](geometry/kq_reciprocal_index_sieve.md#5-实跑与复算)

## 2026-12-01 · 全群三倍点陪集与 Eisenstein 跨素数排除

- **新增 43 条全高度排除。** 原先的 62 条等主项局部纤维累计排除 45 条，剩 17 条。严格秩 2 的 $420/1189$ 在模 151 的三倍点陪集筛中结案。对偶下降仍有一维上界的两条，用惰性素数上的同一个 Eisenstein 类同时排除。[全群证明和数据](geometry/kq_three_coset_sieve.md)
- **缩小仍未决的独立点范围。** $15036/30277$ 和 $97944/120217$ 的三分点各只剩一个立方类（模三阶挠点），另两条秩上界 2 的纤维各剩两个。六条覆盖已搜至齐次坐标高度 $3\times10^9$，完成 37461887 次精确开立方检验，未得到覆盖点或五项反例。[形式群与格搜索](geometry/kq_three_coset_sieve.md#3-仍未判定纤维的三分点立方类)

运行 `python computation/verify_kq_three_cosets.py computation/data/kq_joint_followup/equal_leg.json --json three_cosets.json` 重建陪集及跨素数证书。[定向格搜索命令](geometry/kq_three_coset_sieve.md#4-六条对角立方的定向格搜索)

## 2026-12-01 · 等主项真实立方种子、3 进子群下降与可动非等主项

- **已复算并构造。** 附件 62 条等主项纤维均处处局部可解。用同一个显式非挠点的倍点，为每条纤维得到正有理立方尺度。严格证明已知点及三挠点生成的整个子群均不能通过 3 进联合平方。九个椭圆商的有界秩筛全高度排除其中两条纤维。[复核、秩证书及形式群证明](geometry/kq_moving_base_and_cubic_seeds.md)
- **已严格定秩并搜索第二方向。** 首个等主项纤维 $(420,1189)$ 的显式种子椭圆曲线秩为 2。三个立方类方向中的两个由已知点与挠点给出。筛选其余立方类得到较小对角立方模型，在六个模型的坐标高度 $10^7$ 内未找到第二个独立点。[类和格搜索](geometry/kq_moving_base_and_cubic_seeds.md#3-双商恢复秩筛与第二自由方向)
- **已构造无限完整非等主项基点。** 把腿比改为椭圆函数后，保留全部基点平方。实算 264 个完整基点，唯一通过全部小素数的样本在 1231 处排除，另有无需分解的 Jacobi 证书。完整五项正整数反例仍未找到。[可动基点、尺度与局部证书](geometry/kq_moving_base_and_cubic_seeds.md#4-从等主项点构造完整非等主项基点)

运行 `python computation/verify_equal_leg_cubic_seeds.py --json equal_leg.json` 可独立重建局部与立方证书。[其余三项复算命令](geometry/kq_moving_base_and_cubic_seeds.md#5-下一步与复算)

## 2026-12-01 · 30 个真实有理种子与三商共同提升

- **已构造并完成全部局部检验。** 在带有理点的高斯多截面上生成 30 个新的精确正有理第一层点。两个余项在每个完备域同时可由非零六次幂补全。保留 30 个全局未判定种子，按右侧比例的格下界排序。比例高度至 $3\cdot10^{11}$ 无共同局部键。[种子、顺序和精确范围](geometry/seeded_joint_elliptic_lifts.md#2-生成并保留-30-个尚未全局判定的真种子)
- **已证明共同参数的双向准则。** 三个椭圆商在同一个正有理参数上相交，当且仅当余数是两个正有理六次幂之和。精确恢复带分母正对照 $(44/5,117/5)$。负对照展示两个商已恢复 $5042=1^6+71^2$，第三商仍排除此参数。[共同参数与逆公式](geometry/seeded_joint_elliptic_lifts.md#1-三个椭圆商的共同参数给出精确提升)
- **已提高全高度下界。** 新盒筛下 209240 个处处局部余数，Eisenstein 全部排除。原额外素数表剩余的 119 个中有 57 个另有秩零证书。任意三个加数现在有 $f/\gcd(f,a_i,a_j,a_k)>2800$。带符号切线的六条亏格 2 试验在指定参数界无有限点。五项正整数反例仍未找到。[范围、失败和复算](geometry/seeded_joint_elliptic_lifts.md#3-普通参数盒与可承受的多商筛)

## 2026-12-01 · 三坐标余数全高度排除与范数曲面的截面限制

- **已证明新的归一化下界。** 独立复跑附件的 $F\le1000$ 局部筛，随后扩至 1600。合计检查 497639222 个正余数记录，25814 个不同余数通过所有完备域检验。Eisenstein 支撑、原额外素数与新增素数分别排除 25500、306、8 个。任意本原反例及任意三项均须满足 $f/\gcd(f,a_i,a_j,a_k)>1600$，其余两项允许任意有理分母。[证明和合并机器证书](geometry/norm_absorption_and_joint_residuals.md#1-对归一化首三项的全高度检验)
- **已严格核验并扩展。** 两个带符号立方种子的原 Mordell 曲线秩均为 2。正号常数的另一商均为秩零、挠群平凡，独立排除两个固定余数的全群提升。独立复得 184 个无扭转范数碰撞证书和两个平方权种子。九个差六次幂商将其中 $N\le10^{14}$ 的 35 个不同固定余数排除，右对及扭转任意。[秩证书和范数复核](geometry/norm_absorption_and_joint_residuals.md)
- **已证明构造边界。** 每个等范数碰撞取 $\kappa=\operatorname{sf}(3M)$ 都有处处局部可解的完整吸收亏格 19 曲线。固定两个实际平方权种子的配对和时，曲面无非边界有理截面，所有非常值有理图的平方覆盖至少亏格 4。五项正整数反例仍未找到。[规范边界扭转及分支域证明](geometry/norm_absorption_and_joint_residuals.md#3-等范数直接吸收和保留局部点的扭转)

## 2026-12-01 · 勾股分支全高度结案与配对椭圆下降

- **已严格证明。** 亏格 41 模型的 $e=b$ 分支只有八个有理边界点。保留共同横坐标后，首项平方要求映入秩零且挠群平凡的 $Y^2=X^3-3974022$。$(c/b)^2$ 给出独立的秩零排除。旧种子的 Mordell 曲线严格秩 3，三点生成的子群对小于 101 的素数已饱和。[全高度证书](geometry/pythagorean_collision_descent.md#1-原亏格-41-模型的两份终止证书)
- **已推广并精确核验。** 证明参数只落在由 $p^2\mid K$ 支撑的有限个平方类，新增四个互易 Mordell 商和六个满二挠配对商。$u\le10$ 的 44 个有序原始勾股分支已全高度排除。基本商排除 35 个，互易商排除 7 个，配对商排除最后 2 个。[赋值证明和配对映射](geometry/pythagorean_collision_descent.md) · [机器证书](computation/data/pythagorean_collision/certificate.json)
- **已构造并有界搜索。** 将 $e=b$ 改为 $e=kb$，$k=2$ 给出亏格 53、处处局部可解且三种配对和均不成比例的样本。160 个改型在 PARI 参数高度界 50000 内均无正的单项 $a$ 或 $b$ 有理平方种子。五项正整数反例仍未找到。[改型恒等式和搜索范围](geometry/pythagorean_collision_descent.md#6-改成非等值的平方比例)

## 2026-12-01 · 非比例立方配对、完整局部提升与全局种子

- **已严格构造。** 在五项无权方程的立方商上，用同一个二次范数变换改变三对坐标，得到三个在实数及所有 $\mathbb Q_p$ 中均有完整非零提升的模型。两个模型中四个待平方底数的三种配对都不成比例。插值模型在同一条曲线上容纳了全正的立方种子，$a,d,e$ 已是有理平方提升，另两项在该参数的 2 进图排除。[恒等式、全局种子与局部证明](geometry/unpaired_cubic_chart.md)
- **已精确核验。** 允许一个平方分支重合并固定 $e=b$ 后，完整覆盖亏格降至 41。Mordell 种子 $(1117,37396)$ 非挠，给出正参数 $q=9/1117$ 及 $b=e=16755/37396$。其第 52 倍在同一个非零有理参数上同时通过实数及 2、3、7 进完整开方，在 11 处失败。亏格 3 比值商的三个椭圆因子都有非挠边界种子，Jacobian 秩至少为 3。[模型、逆映射与平方类证书](geometry/unpaired_cubic_chart.md#4-椭圆种子和可直接使用的低亏格商)
- **已穷举明确范围。** 两个线性模型在 $q$ 高度至 $10^4$ 的正区域分别检验 2993874、1485466 个参数，均未命中首个平方。秩一已知子群的前 60 倍也没有完整有理提升。新增可复用的二次范数恒等式、平方主项插值、Kummer 亏格与椭圆种子验证脚本。五项正整数反例仍未找到。[复算命令](geometry/unpaired_cubic_chart.md#5-有限搜索及复算) · [机器证书](computation/data/unpaired_cubic_chart/certificate.json)

## 2026-12-01 · 归档加权族、部分共享分支与跨素数推广

- **已独立复核并归档。** 附件的 $34/15$ 证书由秩一、2 进形式群及 7 进分量群给出全高度排除。合并已有结论，70 个固定平方类加权族均已结案。复跑附件的 1474 个反互易恒等式，全部在 2 处排除。[附件复核、证明及命令](geometry/weighted_family_closure.md)
- **已构造并严格证明。** 在新 $t^2+1,t$ 图得到无权立方恒等式，四个二次式恰共享一个分支点，联合平方覆盖的亏格为 13。显式例子在 2 处被平方和比值排除。对同一配对和，另一个只含偶次项的图已在实数处排除。[恒等式、局部优先筛和复算](geometry/local_first_partial_branch.md)
- **已精确计算并加强。** 局部优先筛将 12219198 组正参数缩至 84127 组，再求有理平方根和辅助圆锥。两个有理系数组都找到全局圆锥种子，其中一个用二次范数显式构造。176 组四式均在 2、3、7 的齐次图失败，两条圆锥另有统一的全高度 3 进排除。部分共享图的 5222784 组局部预筛通过参数中无有理系数命中。[范围和数据](computation/data/shared_branch_followup/partial_branch.json)
- **已推广到另一条未判定的高斯椭圆曲线。** 独立满二挠下降重新证明秩 1，已知点的自由指数与 2、7 互素。任一潜在提升须满足 $v_2(w)\ge7$ 且 $v_7(w)=3$，另有明确的模 7 自由系数条件。该曲线仍待完成；原五项正整数反例仍未找到。[全群约束和复算](geometry/weighted_family_closure.md#推广到六个旧见证所在的高斯轨道)

## 2026-11-30 · 加权六次幂恒等式与自动平方提升

- **已证明并实际构造。** 四平方的公共分支可把覆盖从亏格 17 降到亏格 1。有限参数盒得到 70 个正有理的加权六次幂族，逐族认证非挠，故每个族都有无穷多个正有理点。给出了小系数例子和整数专门化。[恒等式、秩证书和复算命令](geometry/automatic_sextic_lifts.md)
- **已严格排除指定路线。** 旧两立方多项式截面没有更高次数分支。公共分支退化若同时匹配无权系数，会归约到三次 Fermat 定理的矛盾。对构造出的 70 个加权族，另有 69 个在 2、3 或 7 处排除全部孤立的无权缩放。[全高度论证](geometry/automatic_sextic_lifts.md#从加权族寻找孤立的无权专门化)
- **已精确穷举指定纤维。** 剩余 $z=34/15$ 族在 2、3、7 都有无权局部提升。既约 $t$ 高度至 $10^8$ 的 69262252 对候选均未同时通过右侧两个平方，缩放高度 40 内的 958441 对也均未命中。五项反例仍未找到。[计算边界与数据](computation/data/automatic_sextic_lifts/weighted_sextic_lift.json)
- **新增自动工具。** 给定一元有理函数及 2、3 或 6 次幂要求，输出精确幂根、几何分支次数、亏格和常数幂类障碍，同时保留有理分母图。[接口和对照](computation/RESEARCH_TOOLS.md)

## 2026-11-30 · 射影局部图与逐余数格搜索

- **已严格证明并独立复核。** 对上一轮的 778 个实际余数，找到 69 个由具体惰性素数赋值触发的全高度排除。证书逐项核对素性与完整赋值，69 个都来自新增的 422 个倍点余数。[判据与证书](descent/projective_ratio_cover.md#778-个实际余数的结果)
- **已精确穷举。** 其余 709 个余数在右侧比例高度 $10^4$ 内均排除，其中 653 个覆盖至 $10^5$，597 个覆盖至 $10^6$。三次搜索均无共同局部键，实际检验量和各余数结束高度均有机器可读报告。五项反例仍未找到。[分轮结果与复算命令](descent/projective_ratio_cover.md#复算)
- **新增工具。** 将普通有限斜率、无穷斜率与高次分母相消合并为二维整数格。用约简基估计工作量，按余数选择高度，支持从上一份或多份报告续算。模 5 带分母正对照和混合 CRT 小盒穷举均通过。[工具索引](computation/RESEARCH_TOOLS.md)
- **路线经验。** 先试除并核对完整赋值，再用射影格扩大比例高度。稠密格的 112 个余数仍未覆盖到 $10^6$，可在已有的逐项边界之后使用更强的共同下降。[失败条件与重启入口](failed_attempts/obstructed_routes.md#路线-f19只用强制相消素数或统一放大比例盒-部分受阻)

## 2026-11-30 · 全五分支搜索、右侧比例格与 Hermite 插值

- **已穷举原五项方程。** $1\le f\le250000$ 的全部五分支均零命中，包括重复加数。共处理 71428 个与 42 互素的右端及 421199 对初筛通过的 $(f,a)$。优化前后结果相同，独立程序复核了两个区间的同余筛计数。[覆盖证明、结果和复算命令](descent/crt_five_search.md)
- **已严格证明必要条件并精确计算。** 固定高斯偶数倍轨道的分母相消给出 36 个二维整数格，右侧既约比例的高度至少为 129207257。$71442P$ 新增模 73 条件，高度至少为 86301782088055。全部六个旧种子在比例高度 $4\cdot10^{12}$ 内均无两项有理六次幂补全。[格约简、穷举范围和复算命令](geometry/gaussian_ratio_lattices.md)
- **已严格归约并精确计算。** 两端 C 型的有理六次多截面可用两端二阶 Hermite 条件降为射影铅笔，并用三维范数空间一次检查全部相对缩放。$2:1$ 和 $3:1$ 各 25 个原始元端点，每个比例的 600 个搭配及符号均排除。[证明、搜索边界和复算命令](geometry/cc_hermite_pencil.md)
- **已精确计算。** 匹配档案中的 356 个余数和从第 $17,19,21,23$ 个奇数倍取得的 422 个新余数。高度至 4000 的 4863602 个右侧既约比例均在六次幂类筛排除。[独立生成两侧与带分母正对照](geometry/gaussian_ratio_lattices.md#匹配独立生成的比例与余数)
- **构造方向。** 优先生成新的实际第一层有理点，保留第一层和右侧比例的独立变化，用规范化的六次幂类寻找共同提升。旧六个种子适合作为分母与大倍点证书对照。五项整数反例仍未找到。

## 2026-11-30 · 研究交接与工具复现

- **已精确复算。** 合并命令对 43 个固定联动参数逐条校验证书，可导出 JSON。六次多截面程序支持自定义有理模板和既约比例，分别记录首个模筛见证、精确数域排除、无效输入与超时。[复算命令和输入示例](RESEARCH_HANDOFF.md#从新克隆复算)
- **已整理。** [接手指南](AGENTS.md) 与 [失败路线](failed_attempts/obstructed_routes.md) 记录严格障碍、有限阴性、工具资源限制及重新推进所需条件。五项反例仍未找到。

## 2026-11-30 · 最后三条可变系数纤维与六次多截面

- **已严格证明并精确复算。** $\lambda=7/8,7/2,7$ 的 $t$ 立方类各只留下两个互为倒数的代表。倒数 Mordell 下降进一步压到两个三挠陪集，统一归约到亏格 4 曲线。前两条由秩零扭转排除，后一条由 Eisenstein 六线性因子及有理立方等差数列排除。$2:1$ 上的 43 个既约低高度 $\lambda$ 已全部排除，坐标高度任意。[全高度证书](geometry/lambda_cubic_closure.md)
- **已严格证明。** 对次数六水平曲线，亏格至多 1 时，$z$ 投影次数恰为 $8+2c_0$，其中 $c_0$ 是出现极点首项相消的端点数。两个端点都无相消的有理参数分支由复合域中的立方类矛盾排除。[剩余域与分歧证明](geometry/lambda_degree_six.md)
- **已精确计算。** 将带相消的有理模板化为六次数域因式分解及线性重建。在 $2:1$ 上试了 505 个模板，均被有限域因式分解筛排除。其它六次投影模板与更高投影仍可研究。五项反例尚未找到。[构造程序](computation/search_lambda_degree_six.gp)

## 2026-11-30 · 可变平方和系数的七商与多截面

- **已严格证明。** 固定 $i:j$ 后，可变系数曲面化为 $Z^6+K\mu^6=D(t)$。任意几何整曲线若水平投影到 $t$，次数必须被 3 整除。若边界商 $M_K(\mathbb Q)=\{O\}$，分歧计数和边界首项进一步排除次数 3 的有理或椭圆多截面。在含 $2:1$ 的 9 个比例上已验证秩零且挠群平凡，低亏格搜索可从投影次数 6 起步。[证明与复算](geometry/lambda_multisections.md)
- **已严格排除。** 对 $2:1$ 的 43 个既约低高度 $\lambda$，七商秩及全挠群证书排除 40 条纤维，坐标高度任意。相对附件新增 15 条，余 $7/8,7/2,7$。[七商与参数表复算](geometry/lambda_multisections.md#4-附件复核与实跑范围)
- **已精确计算。** 复跑附件的有界整数搜索，结果为零命中。对三个未决参数的返回点子群，32 组系数经好约化联合筛留下 2 组，两组均未完成精确提升。五项整数反例尚未找到。[构造筛及正对照](computation/search_lambda_lifts.py)

## 2026-11-30 · 六个有理线性因子封闭低高度联动族

- **已严格证明并独立复算。** 在 $7:2$ 和 $10:9$ 上，Eisenstein 有限覆盖均只剩 $K=1-\omega$。归一化后的六线性分配也各只剩一个，强制三个互异的正立方构成等差数列，而其椭圆商严格秩为零。两条亏格 4 曲线的光滑模型各只有一个有理无穷远点。至此 $i\le10$ 的全部 31 个固定联动比例经全高度排除。[完整证明与证书](geometry/gaussian_six_linear_descent.md)
- **已精确核验。** 优化枚举和关闭加速后的直接枚举返回相同结果。PARI/GP 和 Magma 独立复算了终止矛盾的秩零曲线。放开平方和系数后已得到一个保留两组比例的新参数族，并证明其各纤维仍有全非零局部点。五项整数反例尚未找到。[枚举与新联动参数](geometry/gaussian_six_linear_descent.md#5-放开平方和系数后的构造入口)

## 2026-11-30 · 亏格 4 Jacobian 的完全分解与外部构造搜索

- **已严格证明并独立复算。** 亏格 4 曲线 $X^3=W^6-N$ 的 Jacobian 在有理数域上分解为四个椭圆因子的乘积（至同源）。新因子 $y^2=x^3+N^3$ 的二次扭转在 $9:1$ 严格秩零。PARI 和 Magma 均验证了秩上界与挠群，排除该比例的任意坐标高度。累计 31 个比例中排除 29 个。[四个因子及秩证书](geometry/gaussian_genus_four_split.md)
- **已精确计算。** Magma 对 $7:2$ 的七个二覆盖和八个四覆盖作了有界点搜索，只得到映到挠点的四覆盖点。$10:9$ 的二下降平方类由 16 个缩到 8 个，严格秩仍在 $[0,2]$。三同源 Selmer 诊断另用 GRH，未用作排除证书。五项整数反例尚未找到。[覆盖搜索与平方类](geometry/gaussian_genus_four_split.md#3-结合-eisenstein-分解筛二下降类)

## 2026-11-30 · 显式 Mordell 种子与倒数商下降

- **已严格证明并核验。** 第二个 Mordell 商的指定三下降类由显式非挠点 $P_-=(81d^2,dB/2)$ 实现。完整提升等价于同一椭圆点的正平方横坐标与正十二次幂纵坐标差。五条曲线上 $\langle P_-\rangle$ 的 $|n|\le10^6$ 筛至零个非边界候选。[精确逆映射和倍点筛](geometry/gaussian_mordell_anchor.md#1-指定的下降类有显式全局种子)
- **已严格证明并精确计算。** 第一商的倒数模型再排除 $4:1,5:1$，所以 31 个低高度联动比例中累计排除 28 个。剩余 $7:2,9:1,10:9$ 的倒数像均落入两个非零三挠陪集，等价归约到带最终十二次幂提升的亏格 4 曲线。$5:1$ 另有虚单位与三同源的独立证书。五项反例尚未得到。[倒数商、陪集与独立排除](geometry/gaussian_mordell_anchor.md)

## 2026-11-30 · 联动比例的共享横坐标与立方类下降

- **已严格证明并核验。** 共享平方条件给出满二挠商 $J_0$。与两个新的椭圆商合用，证明 $2:1,7:4,7:5,8:1,8:5,10:1$ 对应的亏格 3 商仅有四个边界有理点。累计严格排除 31 个低高度比例中的 26 个，所排除比例的坐标高度任意。[商曲线和秩证书](geometry/gaussian_cube_quotient.md)
- **已严格证明并精确计算。** 剩下 5 个比例分别从 8 个候选立方类缩到共同的 $T=18t^3$。该类在所有完备域都有非零提升。类内得到两个额外 Mordell 商，其中两个模型证实秩为 1，其余模型未判定。精确搜索 $T$ 高度至 $10^5$ 尚未找到非边界点。五项整数反例尚未得到。[立方类和搜索证书](geometry/gaussian_cube_quotient.md#3-五个剩余比例的统一立方类)

## 2026-11-30 · 右侧椭圆构造与亏格 19 联动曲线

- **已严格证明并精确核验。** 独立复算修订包中六个旧见证的 66 个局部读数。固定偶数倍轨道上，13、109 处的完整右侧表示必须由两个有分母的项相消。清分母成六坐标本原解后，13、109 都必须整除第一层四项，且均不整除右侧两项。[附件复核及分母证明](geometry/right_first_linked_norm.md#1-修订包复核)
- **已严格构造。** 对固定的右侧比例，只要对应的右侧椭圆曲线有非挠点，形式群和 CRT 就能找出一个整数倍点同余类，在任何预定有限素数集及实数处均完整提升。比例 $2:1$ 的精确示例覆盖 18 个素数，包括 2、3 和 13 个有限域单位缺口素数。[同余类与证书](geometry/right_first_linked_norm.md#2-右侧形式群给出联合局部证书)
- **已严格证明并精确计算。** 联动 $r:s=(i^3+j^3):(i^3-j^3)$、$u:v=i:j$ 后，在平方和关系内得到亏格 19 曲线的可逆构造。每个比例处处局部可解，四个椭圆商把 31 个低高度比例严格排除 20 个，后两个商贡献 8 个新增排除。其余 11 个比例未决，有限系数筛没有命中。五项反例尚未得到。[四个椭圆商及搜索范围](geometry/right_first_linked_norm.md#3-联动比例得到处处局部可解的亏格-19-曲线)

## 2026-11-29 · 构造实际第一层有理点及第二层逐处局部提升

- **已严格证明。** 经过高斯 K3 分支结点的两族平面给出亏格 1 多截面，椭圆倍点可改变 $q$。对每条截面，本原余数在 $p>3$ 的惰性素因子只可能来自截面斜率的分子。该性质允许完整局部判定跳过对巨大余数的分解。[几何构造与赋值证明](geometry/gaussian_multisections.md)
- **已严格证明并独立核验。** 从一条严格秩 1 的整数椭圆曲线出发，逐级筛选 150000 个偶数倍。六个第一层有理点通过两项六次幂和的全部局部判据。除法多项式的整数模证书独立复核了六点，无需展开大倍点。局部开性使其中任一点延伸为无穷多个不同的有理第一层比例。[显式种子与证书](geometry/gaussian_multisections.md#3-可独立检验的六个倍点)
- **已确认的路线限制。** 这些多截面的固比完整提升始终为亏格 61。直接联动 $u/v=w/h$ 会升至亏格 81。六个余数能否写成两个有理六次幂仍未确定，五项反例尚未得到。下一步应在这一可控支撑族中寻找独立的第二层椭圆商或无需展开大倍点的下降种子。[亏格计算](geometry/gaussian_multisections.md#5-比例固定与直接联动的亏格障碍)

## 2026-11-29 · 高斯范数族的处处局部构造

- **已严格证明并精确计算。** 优先推进 $\mu=3/2$ 的可控支撑族。通过 $2,3,7$ 处的显式 Hensel 构造、其余小素数见证和坏约化素因子认证，得到 40 条完整五项纤维的处处局部全非零点。13 条第一层曲线被秩零及挠点证书排除，给出辅助亏格 1 曲线的 Hasse 原理反例。余 27 条的全局问题未决。[局部构造与秩结果](geometry/adelic_gaussian_pencils.md)
- **已严格证明。** 这族的第一层参数面有 K3 光滑模型。沿 $q$ 的亏格 1 族由于 $q=1$ 的模 5 障碍没有有理截面。二次同源的椭圆面有四个 $I_4$ 和四个 $I_2$ 奇异纤维，几何泛秩至多 2。仍可从不同的多截面构造具体参数。[K3 几何](geometry/adelic_gaussian_pencils.md#第一层的-k3-结构与截面限制)
- **已精确计算。** 使用固定 $r:s$ 的亏格 3 纤维及其椭圆商，把 460 个系数组合筛至 68 个后作精确还原，没有新点。另从第一层二次型直接构造四次曲线，约简后在四个认证参数的高度 $10^5$ 搜索没有命中。两个入口均恢复正对照。尚未得到五项反例。[两种直接搜索](geometry/adelic_gaussian_pencils.md#两个直接搜索第一层的入口)

## 2026-11-29 · 双平方参数曲面与联合构造

- **已严格证明。** 双平方系统的光滑模型是 $K^2=4$ 的一般型曲面。固定正 $S$ 的纤维为亏格 4，Jacobian 有两个椭圆因子和一个亏格 2 因子。另导出 $R=W$、$W=z$ 的两条亏格 2 截面。[几何与椭圆商](geometry/joint_cube_section.md)
- **已精确计算。** $|i|,|j|,n,z_0\le 3200$ 内的 954 个正余数本原立方关系中，7 个通过联合有限筛，精确平方均失败。旧参数是该范围内唯一的精确平方关系，模 5 即排除第一层。严格秩及二饱和的正对照恢复了已知第一层点。尚无同时满足两层的新参数。[联合有限筛与正对照](geometry/joint_cube_section.md#第一层平方类与联合有限筛)
- **已严格证明并实际构造。** 可把四次因子预先分裂，或把它变为高斯范数。已找到两条有真实第一层有理点的高斯范数族，惰性素因子在固定支撑外自动排除。六次局部检验无需分解大整数。两个已知参数在 3 处均受阻。[受控余数构造](geometry/controlled_residual_pencils.md)
- **已精确计算。** 模素数同时筛两个平方并保留无穷远约化。带分母的正对照把 25 个系数向量缩至 2 个并恢复已知解。对 393 个未决余数执行两层 GMP-ECM，新增严格排除 37 个，余 356 个未判定。没有找到五项整数反例。[联合 Mordell–Weil 筛与分层报告](descent/mw_and_ecm_layers.md)

## 2026-11-29 · 完整局部审计、联动比例与第二级立方截面

- **已严格证明并精确计算。** 对上一轮 573 个余数找到了 175 个可指名的惰性素因子障碍。另 5 个经完整素因子认证证实处处局部可解，2 个被二同源排除，3 个被 Eisenstein 下降排除。五条曲线的三同源秩上界为 2、2、2、5、2。余下 393 个因未认证因子支撑而仍未判定。[审计与逐项证书](descent/elliptic_residual_audit.md)
- **已精确计算。** 一个实际两项余数对应严格秩 4 的曲线，从四个独立点枚举 624 个仿射点，得到 210 个正立方表示，零个同时为平方。秩 2 的已知正对照恢复了 $(44/5,117/5)$。对另一个有界输入范围 $f\le300$，24 个处处局部可解的本原整数余数均被下降排除，未发现可启动第二层的新正整数立方种子。[秩、有限搜索与正对照](descent/elliptic_residual_audit.md#2-从独立生成元进入两平方提升)
- **已严格证明。** 联动 $u/v=(t+1)/(t-1)$ 并取 $13\mu^3+3k^2=4$，完整提升的几何亏格降至 41。整个子族均无全非零的 $\mathbb Q_3$ 点。比例 $u/r=v/s$ 的亏格 1 退化也有固定秩零障碍。[比例联动的完整论证](geometry/linked_ratio_and_signed_section.md#1-可证降至亏格-41-的联动)
- **已严格证明并精确计算。** 找到 $(\mu,\lambda)=(7/8,1/2)$ 的带符号多项式立方截面。它给出可倍点的非挠种子，倍点确实产生两个正立方底数。第一层椭圆曲线的二下降像缺少平方类 7，严格排除了这一参数的实际拼接。[符号恒等式与第一层的缺类](geometry/linked_ratio_and_signed_section.md#2-一个能启动第二层的带符号多项式截面)

## 2026-11-29 · 从四坐标生成非相切候选

- **已严格证明。** 固定 $\mu=(f^2-a^2)/(r^2+s^2)$ 和 $\lambda=(r^2-s^2)/(2fa)$ 后，种子椭圆点的奇数倍自动给出四个平方坐标。对非相切情形，再固定 $u/v$，完整提升一律具有几何亏格 61，并支配一个亏格 2 曲线，其 Jacobian 分解为一对互为 $-1$ 扭转的椭圆曲线。两个商的横坐标满足共同的平方比例关系。[可逆构造与亏格证明](geometry/elliptic_quadruple_construction.md)
- **已严格证明并精确计算。** 若 $p\in\{3,7,19,31,223\}$，$v_p(\mu)\ge2v_p(\lambda)>0$ 时，$v_p(\lambda)$ 必为偶数。相切参数的分子在这五处均须有偶赋值。该条件从七项种子中排除 6 条完整椭圆族，其中 5 条在 19 处被排除，另 1 条在 31 处被排除。[共同平方和判据](geometry/elliptic_quadruple_construction.md#2-共享平方和给出整条椭圆族的禁区)
- **已精确计算。** 从七项恒等式出发，在奇数倍 $3$ 到 $15$ 的范围内重建 9888 个不同的四坐标提升。惰性赋值筛后有 573 个余数。对每个余数检查 2182 个右侧比例，未得到五项反例。另把能在整个椭圆族上生成正立方种子的二次多项式恒等式归约为一个立方和与一个平方条件。$z\le700$ 的 89 个本原立方关系均未能通过平方条件。[输入范围与有限结果](geometry/elliptic_quadruple_construction.md#5-可复查的构造搜索)
- **未解决。** 双椭圆商尚未给出全参数排除，也未找到给出两平方底数的第二级构造种子。五项的正整数存在性仍待判定。

## 2026-11-29 · 相切子族的构造与参数排除

- **已严格证明。** 固定相切比例 $h=m/n$ 后，一个全非零提升等价于亏格 1 曲线与亏格 4 曲线上的正有理点具有同一个指定平方类。必有 $4\mid n$，$v_3(m),v_7(m)$ 均为偶数，且 $m^6+n^6$ 的每个素因子都为 $1\bmod8$。右侧椭圆商有显式无限阶截面，任何可提升点都在该截面与已知三挠点生成的子群之外。有解强制该商的秩至少为 2。[构造与拼接证明](geometry/tangent_cover_descent.md) · [秩证明](geometry/tangent_mordell_sections.md)
- **已严格证明并精确计算。** 全部既约相切参数 $\max(m,n)\le1400$ 已排除，六个原始坐标的高度任意。14971 个参数通过初等筛，75 个进入两侧下降，6 个通过二下降与高斯下降。Eisenstein 下降排除其中 5 个。剩下的 $1337/528$ 由 $v_7(1337)=1$ 排除。[平方类、立方类与有限证书](geometry/tangent_cover_descent.md)
- **适用于原方程的统一结论。** 对两项和 $d=x_i^6+x_j^6$，若 $d\bmod31\in28(\mathbb F_{31}^\times)^3$，则 $Y^2=X^3-d^2$ 上两个显式点独立。五项本原解若有 $31\mid f$，恰有五个按位置计的配对满足这一判据。[模 31 定理及证书](geometry/tangent_mordell_sections.md)
- **有限搜索与失败路线。** 在六个候选上以有理比值高度 180 实际试拼接，零个有理点对可拼接。$h=497/12$ 的右侧商严格秩 2，检查已知截面及挠点的 72 个组合也无提升。固定下降类后的额外局部平方类配对从 112 个组合中排除 8 个。高度排除定理使用有限覆盖给出的必要条件。
- **未解决。** 尚未得到五项整数反例。相切子族的全部参数、非相切子族，以及三项和四项的全局存在性仍待判定。下一步构造宜先让右侧 Eisenstein 范数容许分裂素数，再寻找独立于已知截面的有理点，并对同一个 $B$ 做平方类拼接。

## 2026-11-29 · 反例构造的圆锥截面与椭圆倍点

- **已严格证明。** 立方商中的实直线不能经过所有坐标为正的点。一类剩余圆锥截面的完整平方提升在一般情形为亏格 25，有十个亏格 1 的二次商。能进入正实区域的相切情形为亏格 5，有三个亏格 1 和一个亏格 2 的二次商。固定 $f^2-a^2=r^2+s^2$ 的子族另有 3 进赋值矛盾。[构造与同源分解](geometry/constructive_conic_pencil.md)
- **已严格证明并精确核验。** 参数 $t=42/2843143$ 给出一个亏格 25 的具体纤维，实数域及每个 $\mathbb Q_p$ 上都有全非零提升，但两个椭圆商都经严格 2-下降证实秩零，曲线无有理点。小素数逐个核验，所有大素数由好约化和四种退化的点数界覆盖。这是构造族内的 Hasse 原理反例。[证明和证书](geometry/adelic_conic_fibre.md)
- **已精确核验。** 双层椭圆倍点从 356 个整数立方种子生成 3028 个种子和纤维组合，粗筛留下 5 个。对这 5 个组合检查 40 个仿射椭圆点，未得到四项平方提升，清分母的深筛也排除了这 5 个纤维。另给出在实数和 2、3、7 处可提升、在 11 处受阻的纤维，并证明可以改变参数以通过任意预定的有限素数集。[实跑和显式纤维](geometry/constructive_conic_pencil.md#3-显式倍点及有理反例的精确验收)
- **已精确核验。** 验算 102 条已知七项数值恒等式，测试 3570 种保留三项并用两项替换余数的方式。37 种余数处处局部可解，9 种还通过带附加行的二同源矩阵，37 种最终均被 Eisenstein 下降排除。对用于证明的素因子做了严格素性认证。[输入与筛选结果](geometry/constructive_conic_pencil.md#5-七项数值解的保留三项替换)
- **尚未解决。** 仍未找到 $U_5(\mathbb Q)$ 中的点。需要寻找处处局部可提升且椭圆商有非平凡有理像的候选，再计算联合 Mordell–Weil 筛。也未取得可同时做两个坐标零化的七项参数族。

## 2026-11-29 · 配对的素理想条件和跨二次域的闭环

- **已严格证明。** 偶配对的平方自由部分若为 $2\bmod3$，则模 31、67 指定轨道强制对应的镜像素理想类在类群模 3 中非零。四、五项 B1、B2 中含唯一奇数的配对可用模 43 单独限定该素理想的类。[素理想判据](descent/primary_pair_cycles.md)
- **已严格证明。** 2、3、7 赋值分别相同的多个项，可由各对自己的二次类群给出端点符号关系。任何已定号的闭环都必须有正的边符号积。在五项 B1 的四个偶项都满足定号条件、六条边的镜像 3-秩均为 1 且所提取的三次类均非零时，7 上方理想类模 3 非零的边数只能是 $0,3,4$。[闭环定理](descent/primary_pair_cycles.md#3-模-7-的闭环条件)
- **已精确核验。** $D=21287162$ 处处局部可解，带附加行的二同源矩阵保留类 2833，三个 Mordell 商的秩依次为 $2,2,3$，实类群与镜像类群 3-秩也都为 1，仍被指定的 67 上方理想类排除。旧 Eisenstein 筛也排除该参数。另有三条分属不同二次域的边，逐对均有整数表示且在 2、3、7 各处可同时取共同底数，但其闭环符号相乘为负。[Python](computation/verify_primary_pair_cycles.py) · [PARI/GP](computation/verify_primary_pair_cycles.gp) · [Lean](formalization/PrimaryPairCycles.lean)
- **尚未证明。** 闭环需要候选中有共享赋值且可定号的边。原方程是否能强制出现这样的闭环，以及未被闭环筛排除的候选能否统一处理，均待判定。

## 2026-11-29 · 3 处的精确反射与偶 B2 的新约束

- **已严格证明。** 两项六次幂之和的平方自由部分 $d$ 若为偶数，$\mathbb Q(\sqrt d)$ 与 $\mathbb Q(\sqrt{-3d})$ 的类群 3-秩必须相等。若 $d$ 为奇数且镜像 3-秩多一维，互素化后奇底数为 3-单位、偶底数被 3 整除。两条条件均适用于四、五项的配对。[证明](descent/primary_reflection_b2.md#2-两项和强制反射秩相等的情形)
- **已严格证明。** 对偶 $d$ 的三项 B2，记 $b$ 被 7 整除、$c$ 为 7-单位。若 $v_3(c)<v_3(b)$，实类群 3-秩至少为 2。若两赋值相等，模 67 的指定比例也强制 3-秩至少为 2。赋值相等而 3-秩为 1 时，还得到充要于指定三次类关系的整数迹方程及迹的 2、3 赋值。[全局类关系与模 67 条件](descent/primary_reflection_b2.md#3-三项-b2-中偶-d-r_1-的全局类关系)
- **已精确核验。** $D=75896439634$ 处处局部可解，通过带附加行的二同源矩阵，三个 Mordell 商的精确秩为 $2,2,3$，但实类群和镜像类群的 3-秩为 $1,2$，从而被新条件排除。旧 Eisenstein 筛也排除该参数。[类群与秩](computation/verify_primary_reflection_b2.gp) · [局部与模 67 表](computation/verify_primary_reflection_b2.py) · [Lean 模 67 表](formalization/PrimaryReflection67.lean)
- **已确认有限制的路线。** 偶 $d$ 且 $t=1$ 时差式点已迫使 Cassels–Tate 配对为零，故该配对无法排除这支。奇 $d$ 且 $t=1$ 并通过理想类检验时，显式 Selmer 基把计算缩成一个配对条目，条目的取值尚未求出。[显式基与配对](descent/primary_reflection_b2.md#5-对偶-selmer-基与配对的作用范围)

## 2026-11-29 · 2 上方的理想类与精确三同源 Selmer 维数

- **已严格证明。** 在本文适用的 $d$ 上，两个三同源 Selmer 维数恰为 $t,t+\nu$。奇 $d$ 时，$t$ 是实二次类群除去 2 上方素理想类后的 3-秩，$\nu=2$。偶 $d$ 时 $t$ 为原类群 3-秩，$\nu=1$。[局部至整体的证明](descent/dyadic_class_selmer.md)
- **已严格证明。** 任何奇平方自由部分的两项六次幂表示都强制 2 上方理想类在实类群中可被 3 整除，等价于其判别式的所有三次域都在 2 完全分裂。它适用于四、五项中每个含唯一奇数的配对，也加强了三项 B2 的类数整除条件。$t=1$ 的 B2 还要求对偶三同源 Selmer 群上的 Cassels–Tate 配对恒为零。[配对与 B2 应用](descent/dyadic_class_selmer.md)
- **已精确核验。** 处处局部可解的 $D=1002154393$ 通过旧二同源矩阵，三个先前使用的 Mordell 商均恰为秩 2，却被指定三次域中 2 惰性排除。旧 Eisenstein 筛也排除它。处处局部射线 $(741817,734041)$ 得到独立的三次域证书，表明它的实类数已被 3 整除，但 2 的素理想类不被 3 整除。[Python](computation/verify_dyadic_class_selmer.py) · [PARI/GP](computation/verify_dyadic_class_selmer.gp)
- **尚未证明。** 满足新增理想类条件的 B2 射线仍待进一步筛选，三、四、五项全局问题仍未判定。

## 2026-11-29 · 联合二同源、三同源和根数

- **已严格证明。** 同一个六次幂配对的平方类在两条二同源曲线上都有显式有理点。任意不等配对都要求 Mordell 商秩至少为 2。若若干配对共享同一个平方自由部分，$s$ 个独立的配对类给出秩至少 $2s$。[证明与映射](descent/coupled_two_three_rank.md#1-一个配对在两条二同源曲线上给出同一平方类)
- **已严格证明。** 三项 B2 的所有赋值构型都要求秩至少为 3。将二同源秩下界、三同源类群上界和根数奇偶性合并，任意 B2 解都须有 $3\mid h(\mathbb Q(\sqrt{f^6-a^6}))$。任意两个 2-赋值相同的不等底数，也有对应实类群条件。特定模 43 和赋值条件下，三项 B2 进一步要求实二次类群 3-秩至少为 2。[联合证明](descent/coupled_two_three_rank.md)
- **已精确核验。** $(F,A)=(741817,734041)$ 的两项余数处处局部可解，先前五个 Frobenius 探针都未分离，但曲线秩恰为 2，本轮方法排除其所有缩放。旧 Eisenstein 筛也能排除此例。另复算实际配对 $(1,5)$ 和 $(1,6)$ 的秩及无条件类数。[Python](computation/verify_coupled_two_three_rank.py) · [PARI/GP](computation/verify_coupled_two_three_rank.gp)
- **尚未证明。** 实类群有 3 部分的 B2 射线仍待判定，三、四、五项全局问题均未解决。

## 2026-11-29 · 用 7 之外的素数分离差式与和式三次类

- **已严格证明。** 若三项 B2 的归一化比例 $F/A\equiv\pm5,\pm8,\pm13\bmod43$，则差式三次式模 43 完全分裂，而所有两项六次幂的模 43 表示都给出不可约的和式三次式。这个差异使原先留下的赋值方向也要求 $M_{d^3}$ 秩至少为 3，并强制 7 与 43 的两个上方素理想类在镜像类群模 3 中独立。[证明与赋值适用范围](descent/cubic_frobenius_probes.md)
- **已严格证明。** 四项和五项 B1、B2 中，共享平方自由部分的配对可以共用一张 Frobenius 矩阵。模 43 的分裂型由两项和决定。共享二次域的两个配对即使在 7 的行为相同，也可能由 43 的不同行为强制类群 3-秩至少为 2。[跨配对条件](descent/cubic_frobenius_probes.md#4-四项五项配对的共同类群条件)
- **已精确核验。** 处处局部可解的旧候选 $(11577313,11569537)$ 在 127、163、211 各自都有分裂差异。它的 $M_{d^3}$ 恰为秩 2，于是得到整条射线的独立排除证书。此前的另一条曲线和 Eisenstein 筛也排除该候选。[Python](computation/verify_cubic_frobenius_probes.py) · [PARI/GP](computation/verify_cubic_frobenius_probes.gp) · [Lean 有限证书](formalization/CubicFrobenius43.lean)
- **已严格证明。** 当两个全局三次类确实共线时，可用迹方程等价地归约到一个平方等式。辅助整数的 7-赋值只有两种可能，平方自由部分只取自互补配对的四次因子。[共线情形](descent/cubic_frobenius_probes.md#5-两个代数类共线时的精确归约)
- **尚未证明。** 仍需处理平方等式和六次幂原方程的共同点，或找到由差式参数统一保证分离的素数。三、四、五项全局问题仍未判定。

## 2026-11-29 · 三同源秩上界与 B2 的无分歧三次扩张

- **已严格证明。** 对任意无平方因子整数 $d>1$，$Y^2=X^3+d^3$ 的秩至多为 $1+r_++r_-+\mathbf1_{d\equiv1\bmod4}$，$r_\pm$ 为相应实、虚二次类群的 3-秩。若奇数两项和满足 $r_-=0$，该曲线恰为秩 2，两个对偶三同源的 Tate–Shafarevich 核都平凡。[秩上界与证明](descent/scholz_mordell_rank_bound.md#1-适用于所有平方类的秩上界)
- **已严格证明。** 三、四、五项 B2 都能由差式构造无分歧循环三次扩张，其中 7 的 Frobenius 非平凡。三项 B2 因此覆盖全部九种相对赋值构型。在特定赋值方向，和式另给出一个使 7 完全分裂的无分歧三次扩张，强制虚二次类群 3-秩至少为 2。若实二次类群无 3 部分，余项的赋值只剩一个方向。[联合约束](descent/scholz_mordell_rank_bound.md)
- **已严格证明。** 四项和五项的 B1、B2 中，每个含唯一奇数的配对都强制其镜像虚二次类数被 3 整除。7 的分解还区分其归一化偶数底数是否被 7 整除。两组配对若共享同一个二次域且 7 的分解相反，就强制该类群的 3-秩至少为 2。[配对证明](descent/scholz_mordell_rank_bound.md#4-四项与五项的配对类域条件)
- **已精确核验。** PARI/GP 核验样例类群、Mordell 秩与候选 $(5081,2695)$ 的三次域判别式。该候选若有有理两项表示则要求秩至少为 3，但代数下降给出秩至多为 2，排除整条射线。既有 Eisenstein 证书也排除它。Python 穷举证明中用到的有限剩余类。[PARI/GP 证书](computation/verify_scholz_mordell_bound.gp) · [Python 证书](computation/verify_scholz_mordell_bound.py)
- **已确认的局限。** 虚二次类数被 3 整除仅凭 B2 差式条件就成立，单独测试这一条件无法淘汰射线。下一步需要用和式的额外三次类限制 7 的 Frobenius 或比较两类在其它分裂素数处的立方性。三、四、五项全局问题仍未判定。[附件复核](literature/scholz_mordell_audit.md)

## 2026-11-29 · 五项配对的秩与实二次类群条件

- **已严格证明。** 若两项六次幂底数的 2、3 或 7 赋值不同，令其和为 $D$，则 $Y^2=X^3+c$ 在 $c=D,4D,D^3$ 三种情形下均有秩至少 2。五项的 B1、B2–B4、B5 因此分别需要至少 4、7、9 个配对满足该条件。模 13、19 的部分触发情形会增加余项内部的约束。三项情形还有一个依赖差式点迹方程的秩三判据。[三个椭圆商的证明](descent/mordell_pair_rank.md)
- **已严格证明。** 若对应实二次域类数不被 3 整除，基本单位在 3、7 处的立方性可在适用的奇数配对和中区分单位的位置。若条件失败，配对显式构造一个阶恰为 3 的理想类。[理想类构造](descent/pair_quadratic_fields.md)
- **已精确核验。** $D=834492457$ 处处局部可解，并通过旧 2-同源筛和 Eisenstein 配对筛，但 $Y^2=X^3+D$ 与 $Y^2=X^3+4D$ 都恰为秩 1，新条件排除该参数。其它椭圆商已有秩零排除。另核验了 $d=1000729=3^6+10^6$ 对应的 3 阶理想类。[秩与类群证书](computation/verify_mordell_pair_rank.gp) · [旧筛复算](computation/verify_mordell_pair_rank.py)
- **尚未证明。** 五项全局存在性、全部配对条件能否共同成立，以及普遍的同一个分圆素数能否具有与 6 互素的赋值，仍待解决。

## 2026-11-29 · 三项差式点与和式点的秩障碍

- **已严格证明。** 同一曲线 $Y^2=X^3-432(f^6-a^6)^2$ 同时带有差式点和假设的两项和点。若它的秩为 1，则两个剩余底数的 2、3 赋值必须分别相等，在除去 3 幂后平方还须模 9 相等。B2 的秩一情形还强制出现一个模 7 非平方的分裂素数 $q$，使 $v_q(f^6-a^6)\equiv3\bmod6$，且去掉该 $q$ 幂的余数是模 $q$ 立方。[秩障碍](descent/k3_cubic_rank.md)
- **已严格证明并精确核验。** 不用三次互反律，直接以有限域三次特征构造两张同源秩上界矩阵。对 $(F,A)=(11577313,11569537)$，两项六次幂余数处处局部可解，但矩阵证明对应椭圆曲线秩恰为 1，故新秩障碍排除整个有理表示。旧 Eisenstein 筛也排除同一个比例。[秩一证书与复现](descent/cubic_rank_bounds.md)
- **尚未证明。** 仍无法保证同一分圆素数的赋值同时不被 2 和 3 整除。三、四、五项的全局存在性仍未判定。

## 2026-11-28 · 确定 B1 扭转的全部有理点

- **已严格证明。** 亏格 2 曲线 $C_3:Y^2=-27s^6+30s^3-3$ 只有 $(1,0)$ 一个有理点。显式 2-下降把 32 个全局平方类压到 2 个，从而得到 Jacobian 秩零。模 41 的函数空间检验排除了所有 40 个非 Weierstrass 仿射约化点作为有理点的约化。[完整证明与证书](descent/cubic_twist_points.md)
- **已严格证明。** 任意整数 $f>a>0$ 都有一个分圆素因子 $q\equiv1\bmod3$，且 $3\nmid v_q(f^6-a^6)$。B1 原有有限例外集为空，五项的五个分支全部覆盖。三项若有解，这个素数额外满足 $q\equiv1\bmod12$。[普遍三次幂障碍](descent/cyclotomic_cubes.md)
- **尚未证明。** 三、四、五项的全局存在性仍未判定。从两个分圆因子可以分别保证奇赋值和赋值不被 3 整除，尚无法保证同一个素数同时具有两种性质。

## 2026-11-28 · 分圆三次幂障碍与模 13 相消边

- **已严格证明。** 五项分支 B2–B5 的假设解都有一个分圆素因子 $q\equiv1\bmod3$，满足 $3\nmid v_q(f^6-a^6)$，且 $q\ge13$。对 B3–B5，分圆因子之比为立方将产生亏格 2 曲线的有理点，并进一步给出秩零、挠群平凡的椭圆曲线上的仿射有理点。B2 用模 7 直接排除立方。[证明与 PARI/GP 证书](descent/cyclotomic_cubes.md)
- **已严格证明，有限集合未求出。** B1 若有 $F\equiv\pm A\bmod7$，且该符号与模 3 的线性符号相反，也有该素数。剩余例外比例来自 $C_3:Y^2=-27s^6+30s^3-3$。Faltings 定理给出有限性，仍待确定其有理点和例外比例。[亏格 2 扭转](descent/cyclotomic_cubes.md)
- **已严格证明并精确计算。** 模 13 相消边的有序素因子归属可恢复其平方比。当去掉四项的共同 13 幂后余数赋值为 1，六次类还须与 $R/13^{6m+1}\bmod13$ 匹配。对具体 $(f,a)=(4673425,49)$，该首位排除了一组满足上一轮共同斜率检测的类分配。Python 与 Lean 核验了有限计算。[相消边与首位](descent/cancelled_pairs_mod13.md)
- **尚未证明。** 三、四、五项格局的全局存在性仍未判定。五项的关键未解决步骤是从 $f,a$ 限定所有可能的六次类，或给出覆盖这些类的统一排除。本轮的全局结论未使用有限候选模式作证明。

## 2026-11-28 · Eisenstein 六次幂下降

- **已严格证明。** 两项纤维的全部非零有理表示均落在有限组 Eisenstein 六次幂覆盖上。每组中线性因子、分裂素因子的取向和两个平方系数同时受约束。对任一触发素数，五项余数的单位边可以用这些类检验共同坐标。在模 19，三个非零坐标的有序平方比必须满足三角乘法关系。[下降与共同坐标](descent/eisenstein_sixth_lifts.md)
- **已精确计算验证。** 三项的 347 条归一化 B2 候选射线全部被排除。其中 163 条止于小模数和非平方支撑，180 条止于参数素因子，最后四条止于 5、11、17 或 19。对本原解的唯一奇数项 $a$，新界为 $f/\gcd(f,a)>100000$。这比较的是约去首项与右端公因子后的参数。[射线枚举证书](computation/verify_eisenstein_lifts.py)
- **已精确计算验证。** 1262 次真实表示通过新筛，包括分母含 5 的表示。$D=5042,451865$ 处处局部可解，旧二次筛保留非平凡类，新下降将其排空。模 19 有一组保持六个整数两项和及原互补符号的有序类，但不存在共同提升。该模 19 有限检验的单位项数、斜率单射与矛盾计算也已在 Lean 核验。[Lean 证书](formalization/EisensteinLift19.lean)
- **尚未证明。** 五项的全局等式是否强制这些有序六次类出现冲突，三项的 $F>100000$ 以及四项全局存在性均未判定。有限筛选保留的类仍要解二元六次型的双平方条件。本轮结论未使用数值模式作证明。

## 上一轮附件复核与后续研究

2026-11-28 · 第 5–11 轮附件复核与后续研究

## 当前新增成果

- **普遍得到奇赋值的素数。** 对任意整数 $f>a>0$，两个本原二次分圆因子的乘积内一定有 $q\equiv1\bmod3$ 以奇数次整除 $f^6-a^6$。证明通过两个秩零 2-同源下降排除了四次式为平方和三倍平方。对五项假设解，至少一组互补配对能在这个素数处使用三次特征相等律。[证明与证书](descent/odd_cyclotomic_trigger.md)
- **保留真正的三项 B2，并得到新增限制。** B2 中唯一奇数同时是 3-单位，却被 7 整除。该分支要求至少两个 $1\bmod12$ 的素数在余数中以奇指数出现，其中一个由二次分圆因子强制为模 7 非平方。三项方程的 $f\le100000$ 无解已由独立纯整数枚举核实。全部 347 个通过必要筛选的归一化对都属 B2，检查的 375 个实际 $(f,a)$ 均无命中。[分支校正与复算](theory/k3_branch_audit.md)
- **选择性吸收附件中的可验证结果。** 偶数两项余数已有精确 2-同源 2-adic 行，程序可处理原偶偶配对。四项方程的三项余数整局部表也已重证。[偶数余数](descent/even_twist_row.md) · [三项余数](descent/three_sixth_local.md)
- **纠正附件中的反例。** 模 13 的两个消去边可同时具有估值 1；附件有限测试虽通过，原 Selmer 函数仍可误杀 $1^6+8^6$。有界结论已经在完全不调用这个函数的情况下复核。3-同源矩阵等其余未逐项审查的理论保留待复核状态。[附件审计](literature/rounds5_11_audit.md)

五项主方程仍未判定。固定参数 $(4673425,49)$ 虽没有第四轮所需的二次非平方触发素数，但存在本轮普遍定理所给的奇赋值三次触发素数；全局四项余数的可表示性仍须另证。

## 第四轮已严格证明

- **四项余数的整局部条件完全确定。** 对给定 $R$，只需检查 $2,3,7,13,31$；对 $R=f^6-a^6$，模 13 的条件自动成立。特别地 $v_{31}(R)$ 必为 6 的倍数。显式 $(f,a)$ 见证可在其余所有处通过而在 31 处失败。固定任意有限的模 31 精度也能构造这一现象。[局部判据和见证](descent/four_sixth_local.md)
- **本原分解耦合三种互补配对。** 若 $q\equiv3\bmod4$ 且 $6\nmid v_q(f^6-a^6)$，则四个偶数项的三种分割都满足两对平方自由部分的乘积为模 $q$ 非平方。B3、B4、B5 的假设解中，至少有一个这样的 $q\equiv7\bmod12$，且 $q\ge19$。当唯一奇数也是唯一 3-单位、但两个本原线性符号相反时，两个二次因子各强制一个这样的素数。结论与奇偶配对下降类的支撑是否相交无关。[互补对证明](descent/complementary_pair_characters.md)
- **单位项计数和符号形状。** 对所有 $q\equiv3\bmod4,\ q\ge5$ 完整列出了模 $q$ 三单位或四单位零和的例外素数。若 $q=19,43$ 触发互补约束，非平方边为三角；$q=67$ 时即使四项全为单位也只允许三角，$q=79$ 时只允许三条非平方边集中于同一位置。

## 第四轮检验与剩余障碍

- [Python 证书](computation/verify_four_residual.py) 精确核验有限域表、对称多项式恒等式、两个具体参数和测试范围内的因子规则。[Lean 证书](formalization/Round4Local.lean) 形式化并核验了模 31 的单位余数限制，以及三种互补边各有一条被选时的图形结论。
- $(f,a)=(4673425,49)$ 通过全部整局部检测，但没有 $q\equiv3\bmod4$ 且 $6\nmid v_q(R)$ 的素数。这说明目前的因子触发规则有真正的剩余范围。核心问题是如何利用全局四项等式，进一步处理无触发素数的情形，或将触发素数所给的三个非平方条件转化成矛盾。五项方程仍未判定。

## 第三轮已严格证明

- **加入直接来自六次幂原始变量的条件。** 若 $q\equiv5\bmod12$ 且 $v_q(D)\not\equiv0\bmod6$，实际提升类必满足 $(\beta/q)=-1$。若 $q\equiv1\bmod12$ 出现偶数次而未被 6 整除，并满足指定的二次符号条件，也产生一条齐次行。它们可使用从平方自由参数 $d$ 中消失的素数。$D=633025$ 和 $D=6359977$ 都处处局部可解、旧矩阵有非平凡类，却分别被两种新行排除。对每一类新行，还证明了有无穷多个此类参数。[证明和证书](descent/primitive_factor_rows.md)
- **不依赖共同支撑的跨变量对约束。** 所有十个 $\beta_{ij}$ 的模 8 符号由 2-adic 赋值差决定，其模 7 平方符号在每个赋值层内形成至多三部的完全多部图。用二次互反，把每个类中 $\eta_q=1$ 的素数个数奇偶化成两个坐标在 2、3 处的赋值是否相等。原方程的 $f^6-x_{(p)}^6$ 再给出最低层的大小约束。[联合条件](descent/local_sign_patterns.md)

## 第三轮检验与下一步

- [第三轮 Python 证书](computation/verify_primitive_rows.py) 实跑通过，覆盖新旧矩阵的联合消元、两条具体纤维的有限局部检查和模 7 的不相容三角。新增 [Lean 有限证书](formalization/Round3Local.lean) 通过，形式化的是模 8、模 7 的有限余数和三色三角条件。
- 第二轮的支撑互不相交构造本身来自一组实际左侧整数，仍自动通过新的逐对算术和联合图条件。若右端只要求通过有限同余，也仍可用中国剩余定理取得候选。下一步需要对真实全局等式 $f^6=\sum x_i^6$ 给出额外的限制，例如利用 $f^6-x_{(2)}^6$ 的本原因子，建立不能由这些有限条件强制的整除或高度关系。五项方程仍未判定。

## 第二轮已严格证明

- **精确的 2-同源矩阵。** 对含唯一奇数的余数 $D=d h^2$，由 $d$ 的合格素因子构造一张 $\mathbb F_2$ 矩阵。其核精确等于对应支撑的同源 Selmer 子群。满列秩时排除该余数。这个结论适用于五个分支，覆盖四个含奇数的余数。
- **无穷个全局排除的局部可解纤维。** $D=2017,408241$ 均为处处局部可解的具体例子，矩阵都是 $[1]$。另外通过 $T^4-3$ 的二面体分裂域与分圆域的复合，证明有正密度的一族素数参数通过全部六次幂局部检验而被矩阵排除。该族证明的是两变量纤维的非有理解。
- **共同支撑的跨纤维约束。** 若同一素数出现在若干个含唯一奇数的下降类中，则相应其余位置之间的 Legendre 符号由两类标签决定。每个三角的符号乘积恒为 $+1$。若素数进入全部四个下降类的支撑，它还必须使 $-3$ 成为模该素数的六次幂。模 13 的不相容数据证书使用每一对都实际可表示的余数，说明独立逐对检验无法推出三角条件。
- **修正已有记录。** 对奇偶混合对，正确的模 64 式为 $D\equiv x_{(2)}^6\bmod64$。原式 $D\equiv1\bmod64$ 过强，例如 $3^6+2^6\equiv25\bmod64$。普通 2-Selmer 奇偶性与本轮矩阵只需要 $d\equiv1\bmod8$，已重写推导。

## 第二轮检验与剩余障碍

- [新证书脚本](computation/verify_coupled_selmer.py) 独立枚举了测试素数上的二次根和四次式局部余数，对照矩阵与核基。它精确核对两个素数见证在 $5\le p<400$ 时的局部模点，并核对模 13 不相容三角。大素数、无限族与跨纤维结论由证明处理。
- **剩余障碍有显式构造。** 可以构造 B1 候选，使十个余数共享真实的整数坐标，四个奇余数的支撑互不相交，并通过任何预先指定的一组有限同余检验。三角条件对此为空。下一步须把四个矩阵核与 $f^6$ 的全局等式耦合，覆盖这种互不相交的分支。本轮没有排除五项的完整整除性分支，也没有构造反例。

## 第一轮复核归档

### 已严格证明

- 对 $2\le k\le5$，核实本原化、三个唯一单位位置、精确高次同余、五个等价分支、实数和所有 $p$-adic 点。$X_5$ 光滑、维数 4、典范平凡，$U_5(\mathbb Q)$ 等价于正整数问题。二项由三次 Fermat 定理排除。三项新排除 $x_{(2)}\ne x_{(3)}$，并得到两个符号与 $f\bmod4$ 的对应。该证明使用两项余数的全域赋值。
- 对次数 6 的两项纤维完整枚举天然 72 阶群内 50 个 Galois 稳定子群，其中七个商的亏格为 2。给出这些商的模型，验证双椭圆分解、全部 10 个拉回微分和 Newton–Rouse 的全 Jacobian 分解。写出椭圆点与原变量的精确双平方对应，单检验乘积的中间覆盖亏格为 4。
- 不等对的 $D=u^6+v^6$ 至少有一个 $p\equiv1\bmod12$ 的奇指数素因子。构造 $[3]$、$[B_0]$ 两个独立 2-同源下降类，并将分支信息施加到指定类。五项中四个含唯一奇数的对在所有分支都适用。重新证明普通 2-Selmer 维数的奇偶推论，区分有限 Selmer、$2^\infty$-Selmer 与实际秩。
- $U_5$ 的代数 Brauer 群由坐标循环代数生成。全体代数 Brauer 条件和全体坐标 Kummer 下降各自等价于存在有理点，任意有限组同类测试都有 adelic 点通过。射影闭包 $X_5$ 的结论与开簇不同。

### 已精确计算验证

- 新的 Python 脚本核验商群枚举、商和椭圆映射恒等式、Euler 四次式中有限局部计算，以及 $D_\star=28\,566\,721$ 在 $5\le p<400$ 的素数上的模 $p$ 证书。大素数和非有理可解性分别由证明处理。
- 附件三套 Python 脚本均重跑。第三套的小范围检查已改用整数根作边界，覆盖 $1\le a/42<b/42\le25$ 的指定对角子方程。数值界仅适用于这个范围。
- Lean 4.28.0 通过本轮有限模证书和以三次 Fermat 为输入的归约。全局分支、Selmer 和代数几何证明未在 Lean 中形式化。

### 仅有数值证据

未用新增的数值模式支撑任何定理。来稿的对称实曲线数值形变描述仅用作探索线索。目前外部搜索报告未在本仓库重新运行，原始文献的范围见 [文献综述](literature/literature_review.md)。

### 尚未证明

三、四、五项的全局存在性，五项的任何一个完整分支，以及一个在所有剩余纤维统一成立的显式高度界均未定。本轮没有构造出五项反例。指定同源类条件的局限有一个严格例子：$D_\star$ 处处局部有两个非零六次幂的表示，却没有有理表示。它属于单纤维层面的反例。

### 路线排序与核心问题

| 优先级 | 路线 | 当前结论及推进条件 |
|---:|---|---|
| 1 | 相交的 2-同源下降类 | 五项构造出多项同时成立的指定类。下一步研究四个含奇数余数的局部同源像能否统一关联，再将结果与另外六对和共同补余耦合。 |
| 2 | 数域分解与具体低维对角面 | 三项的分支排除验证了该方法在两项余数上的强度。四、五项余数增多，需补充可乘性或可控素因子支持。 |
| 3 | 反例构造 | 保留非对称有理曲线、椭圆曲线和七项族有效特化。对称二次型恒等式的已知模 7 排除有严格范围。一条曲线须真正进入 $U_5$，并产生可核验的有理点。 |
| 4 | 逐纤维曲线方法 | 给定 $D$ 时可用 3-同源、Mordell–Weil 筛及秩满足门槛时的经典 Chabauty。全参数需要额外的统一限制。 |
| 5 | 整体 adelic 障碍 | 射影法无差别，开簇的完整坐标法精确但无限，任意有限组代数测试的交集都有点。 |

四个含奇数的 $D_{0j}$ 各带一个 $\beta_j>1$，它由 $p\equiv1\bmod12$ 的素数支撑且整除 $D_{0j}$ 的无平方因子部分，可进一步施加 $\mathbb Q_2,\mathbb Q_3,\mathbb Q_7$ 的分支条件。它们共享 $x_{(2)}$，并与十个余数满足 $D_{ij}+D_{kl}=D_{ik}+D_{jl}$（四个不同指标）及 $\sum_{i<j}D_{ij}=4f^6$。核心未解问题是如何把共享变量转换成这些同源像之间的非局部关系。研究路径保留寻找有理点这一方向，避免按界扩张检查代替统一结论。
