# Erdős #1082(i) · 无三点共线平面点集的不同距离数

**Puniru · Version 1 · 2026 年 12 月 16 日**　[English summary](#english-summary) · [复现步骤](REPRODUCE.md) · [核验范围](VALIDATION.md) · [文献与贡献](THIRD_PARTY.md)

[Szemerédi 的问题](https://www.erdosproblems.com/1082)问，平面上 $n\ge 2$ 个互异点，若无三点共线，是否至少确定 $\lfloor n/2\rfloor$ 个不同距离？记点集为 $P$，用 $D=D(P)$ 表示所有无序点对产生的不同正欧氏距离总数。允许内点，也允许任意多个点共圆。正 $n$ 边形在 $n\ge3$ 时达到这一界。

本仓库只讨论第一个问题 (i)。五篇研究笔记给出四组部分结果，另附一篇[充分大阶工作稿](working-paper/large-orders/Asymptotic.pdf)，欢迎[独立核查](working-paper/large-orders/REVIEW.md)。**这里尚未解决全阶问题。**

## 四组结果

| 结论 | 适用范围 | 英文研究笔记 |
|---|---|---|
| **显式下界** | 所有 $n\ge4$ 都有 $D>0.345n$。从 $n=510\,000$ 起有 $D>0.35n$。 | [PDF](papers/03_lower/ExplicitBounds.pdf) · [TeX](papers/03_lower/ExplicitBounds.tex) |
| **至 23 点** | $2\le n\le23$ 时 $D\ge\lfloor n/2\rfloor$。计算机辅助证明，含直径图归约。 | 主稿 [PDF](papers/02_finite/Finite.pdf) · [TeX](papers/02_finite/Finite.tex)　直径伴篇 [PDF](papers/06_diameters/Diameter.pdf) · [TeX](papers/06_diameters/Diameter.tex) |
| **富圆** | 若某个圆上有严格多于 $D$ 个点，则任意阶都有 $D\ge\lfloor n/2\rfloor$。证明用到有限计算。 | [PDF](papers/04_circles/AnyRichCircle.pdf) · [TeX](papers/04_circles/AnyRichCircle.tex) |
| **正多边形顶点** | 若至少 $(5\sqrt{11}/2)\sqrt n$ 个点是同一个正多边形的顶点，则 $D\ge\lfloor n/2\rfloor$。多边形阶数不限，允许缺顶点。这条结论还允许三点共线。 | [PDF](papers/05_orbits/Orbits.pdf) · [TeX](papers/05_orbits/Orbits.tex) |

**显式界的完整形式。** 对 $n\ge4$，两份有理数证书给出

$$
D>\max\left\{\frac{69n}{200},\ \min\left(\frac{7n}{20},\frac{3501n}{10000}-51\right)\right\}.
$$

**有限阶的等价说法。** 对 $1\le k\le10$，无三点共线且至多有 $k$ 种正距离的平面点集，最大点数恰为 $2k+1$。正 $(2k+1)$ 边形给出取等例。这里没有断言取等构型唯一。

**两圆推论。** 若除至多一个点外，其余点都可以由两个圆覆盖，则半数下界成立。两圆可以不同心，也可以相交。若下界失败，就有 $n\ge2D+2$。由富圆稿定理 1.1，每个圆至多含 $D$ 个点，加上额外一点仍至多有 $2D+1$ 点，矛盾。

## 充分大阶工作稿 · 征求独立核查

[Few distances without collinear triples](working-paper/large-orders/Asymptotic.pdf) · [TeX 入口](working-paper/large-orders/Asymptotic.tex) · [英文审读指南](working-paper/large-orders/REVIEW.md)

工作稿提出了对充分大阶的半数下界及取等分类的证明。按推论 1.5，奇数阶取等时只有正 $n$ 边形。偶数阶还有正 $(n+1)$ 边形去掉一个顶点、正 $(n-1)$ 边形加圆心两种可能。定理 1.1 和推论 1.2 进一步研究固定 $0<\rho<1$ 且 $D\le \rho n$ 的大阶结构。

核查半数下界可先读定理 1.3、引理 1.4 与推论 1.5。证明借鉴 [Yifei Wang 的高度方法](https://hexagonmath.org/2612.02041v1)及 [Yi Yu 的圆上论证](https://zenodo.org/records/24730456)。[来源对照](THIRD_PARTY.md)列出哪些步骤需要在本题的假设下重新证明。

**工作稿没有给出数值起始阶。** 24 是本项目尚未覆盖的第一个阶数。上面的 $510\,000$ 只用于显式的 $0.35n$ 界。前四组结果均可脱离工作稿核查。

## 怎样核验

使用启用断言的 Python 3.10 或更高版本，从仓库根目录运行。第一条离线核对发布文件。第二条从固定提交获取外部七点表并校验摘要。第三条执行七项短检查。已有本地表时可按[离线导入说明](REPRODUCE.md)操作。

~~~sh
python -B reproduction/verify.py --files-only
python -B reproduction/prepare.py
python -B reproduction/verify.py
~~~

完整搜索另需编译器和精确算术库。有限阶有分段计算与复查记录，当前调度器未连续重跑全部阶段。短检查不重做完整搜索。[复现说明](REPRODUCE.md)给出分项命令、完整重建和 PDF 编译方法。[核验记录](VALIDATION.md)区分数学审读、不同算法的算术复算和原程序重放。

AI 工具参与数学探索、程序实现、写作和项目内核查。部分检查由不同模型上下文分别完成。本版未经外部同行评审或形式化验证。欢迎指出错误和遗漏的先行工作。

## English summary

For $n$ distinct points in the plane with no three collinear, let $D$ count all distinct positive distances. [Problem 1082(i)](https://www.erdosproblems.com/1082) asks whether $D\ge\lfloor n/2\rfloor$. We prove $D>0.345n$ for $n\ge4$ and $D>0.35n$ for $n\ge510\,000$. Computer-assisted arguments give the half bound through 23 points and whenever a circle contains more than $D$ points. The latter covers any two circles together with at most one further point. The half bound also holds if the set contains at least $(5\sqrt{11}/2)\sqrt n$ vertices of a single regular polygon, even with collinear triples.

A separate [working paper](working-paper/large-orders/Asymptotic.pdf) proposes a proof for all sufficiently large orders, with equality cases and a stronger structure theorem. It gives no numerical cutoff. The all-orders question remains unresolved here. The five notes can be checked independently of the working paper. See the [review guide](working-paper/large-orders/REVIEW.md), [reproduction instructions](REPRODUCE.md), [validation record](VALIDATION.md) and [sources](THIRD_PARTY.md). AI tools assisted this work. The results have not been externally peer reviewed or formally verified.
