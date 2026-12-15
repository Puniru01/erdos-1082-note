# 核验范围 · Validation record

[首页](README.md) · [复现步骤](REPRODUCE.md) · [来源与贡献](THIRD_PARTY.md)

本记录区分数学论证的项目内审读、另一算法的独立算术检查、同一程序的重放与发布文件的完整性核对。部分审读由分开的 AI 模型上下文完成。即使采用两套算法，几何归约也可能是共用的。本版没有经过外部同行评审或证明助理形式化。

## 1. 显式线性界

[正文](papers/03_lower/ExplicitBounds.pdf)中的两项严格下界分别依赖投影估计和长距离列估计。几何审读涉及见证权重、对角项、尾部和方差端点。下表只记录算术验证。主程序、系数表均可从英文稿附录直接提取。

| 程序 | 核验对象 | 输出 |
|---|---|---|
| [投影](reproduction/lower/check_column.py) | 有理区间与平方根外逼近 | 24,575 个节点，12,264 个接受箱，最大上界向上取九位小数为 0.496998369，小于 0.497 |
| [投影复算](reproduction/lower/check_column_second.py) | 消元与符号检验 | 23,754 个箱，48 个不可行终端，11,830 个接受箱。验证的上界小于 0.499，足以完成这一归约 |
| [长距离列](reproduction/lower/check_long.py) | 39 行证书及齐次多项式 | 56,329 个三角形，42,276 片接受 |
| [长距离列复算](reproduction/lower/check_long_second.py) | 端点与六个一元二次式 | 312 个端点组合，108,985 个锥，81,768 个叶子接受 |

两个长距离列程序用同一张[系数表](reproduction/lower/long_duals.txt)，都得到向下取九位小数的最小裕量 0.001029403。

## 2. 有限阶与直径伴篇

[主稿](papers/02_finite/Finite.pdf)的第一项定理覆盖 2 至 23 点。[直径伴篇](papers/06_diameters/Diameter.pdf)给出归约以及所需的端点限制。使用正平方距离作颜色，用 $(m,k)$ 表示 $m$ 个点且**至多** $k$ 种距离。偶数阶 $2k+2$ 的排除也能排除 $2k+3$ 点的同一距离预算，只需取一个偶数阶子集。

| 环节 | 本次研究中保留的核查结果 |
|---|---|
| 七点覆盖 | 从两点生成候选。六点共 740,491 张表，筛后 28,633 张。七点共 13,991 张待查，其中 2,134 张见外部目录，另 11,857 张用精确子式排除。目录的 4,667 项提供固定编号。 |
| 代数与扩张 | 坐标、曲线与特化另行检查，包括 45 个需要继续处理的参数模式。主稿定理 1.2 证明含 $(12,7)$ 子集的至多十距离集至多有 16 点。 |
| 18 至 22 点 | 18 点用直径覆盖与上述局部结论。20 点经 $(14,8)$ 归至 $(10,7)$。22 点先归至 $(16,9)$，再经 $(12,8)$ 归至 $(9,7)$。各步另查直径端点例外。 |
| 末层计算 | 正向搜索覆盖 692 组。反向检验涉及其中 682 组，作为交叉检查。剩余四组沿正向搜索继续排除。另一路的 36 个九点字归为一种。 |
| 最后一字 | [短程序](reproduction/last_word.py)从 1,596 行得到秩 77、核维数 7，迫使第一个正平方距离的立方为零。这个计算只处理该字。 |

研究期间订正了四份 C 源文件内的连续赋值，明确各次写入的顺序。九个编译变体在所测编译器和选项下与订正前的汇编一致。涉及这些改动的筛选以有符号溢出陷阱选项另行重算并比对。订正后的短验、部分阶段重放及逐批检查已完成。**未用修订后的 `all` 入口一次连续跑完整个搜索。** 若需要从头重算，请按[完整命令](REPRODUCE.md)另建工作目录。检查器和底层精确运算库仍属于需要信任和检查的部分。

## 3. 富圆与正多边形轨道

[富圆稿](papers/04_circles/AnyRichCircle.pdf)的原筛选覆盖 597 张表、1,108,944 对锚点。公开版短检重放正多边形小阶和存档余项，包括 30 个非恒等分支内的 48 个多项式。恒等分支与低阶实数论证由正文处理。短检没有重新执行原始的大筛。两圆及至多一个额外点的推论使用同一个定理。

[轨道稿](papers/05_orbits/Orbits.pdf)给出可直接阅读的数学证明。内部复核涉及不同半径对的重合数、同一半径对的去重、正目标点数条件和允许额外圆心的例外。正文中的正多边形顶点条件和后续的定量分类有各自的假设。

## 4. 充分大阶

[工作稿](working-paper/large-orders/Asymptotic.pdf)有分段审读、反向检查和修改后的衔接检查。没有数值起始阶。请依[审读指南](working-paper/large-orders/REVIEW.md)分开检查半数下界路线和较强的两圆结构路线。前述五篇的结论均不依赖此长证明。

## 5. Release checks

For version 1 the six PDFs were rebuilt from the published TeX sources. The seven short checks passed in a clean copy with the external file restored at its pinned digest. These cover file identity, one terminal obstruction, two pairs of arithmetic checks and the archived rich-circle residuals. The full finite enumeration was checked in stages during the research. The revised dispatcher has not been run end to end in a single pass. The release checks did not regenerate the main rich-circle screen.

The 692 forward cases provide the relevant coverage. The reverse check treats 682 cases. The two lower-bound implementations share the reductions in the paper. The large-order argument remains a working paper for independent review. No claim of external peer review, formal verification or priority is made.
