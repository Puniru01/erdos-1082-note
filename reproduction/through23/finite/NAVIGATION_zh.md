# 有限阶证明的计算入口

[复现说明](../../../REPRODUCE.md) · [核验范围](../../../VALIDATION.md) · [主稿](../../../papers/02_finite/Finite.pdf) · [直径伴篇](../../../papers/06_diameters/Diameter.pdf)

从仓库根目录运行。第一条补齐固定版本的外部七点表，第二条核对 104 项输入及两份解压表的散列，第三条只核验末个九点字。

~~~sh
python -B reproduction/prepare.py
python -B reproduction/through23/finite/replay.py verify
python -B reproduction/last_word.py
~~~

[清单](SOURCES.sha256)中的路径以 [through23](../) 为起点。请让 [diameters](../diameters/) 与当前目录并列。`upstream7` 生成并检查七点覆盖，`proof18` 包含代数表与扩张程序，`next20` 和 `next22` 负责后两层计算。入口驱动程序为 [replay.py](replay.py)。

完整重算需要 `python-flint==0.9.0` 和支持 `__int128` 的 Clang。先补齐七点表，再指定一个不存在的新目录。使用独立阶段时也要分别建新目录。

~~~sh
python -B reproduction/through23/finite/replay.py all --cc clang --work ../run23
~~~

研究阶段的计算记录来自分段运行。`verify` 不会运行搜索，`inputs` 也不能代替 `fans` 的直径伴篇计算。各阶段的覆盖范围和 Windows 工具链参数见[完整说明](../../../REPRODUCE.md)。
