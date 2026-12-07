# tunnel-gravity

**把巷道线性近似框架推广到重力场（密度异常）的实验性实现。**

思路与同组的电磁版本一致：在受限工作空间下，用线性近似 + 波数域加速，把密度异常的
三维响应快速算出来。

> ⚠️ **这是未完成的工作。** 数值实验基本跑完，但**没有整理成论文**（作者当时精力有限）。
> 代码能反映当时的思路与实现，但**没有经过同行评议**，结论请勿直接引用。

## 与其它仓库的关系

本项目直接建立在巷道电磁线性近似代码之上（`module/moduleTunnel/lineEMI.*` 与
[tunnel-linear-inv](https://github.com/jinTai-GitHub/tunnel-linear-inv) 同源），
并新增重力模块：

```text
module/
  moduleTunnel/     lineEMI —— 电磁线性近似内核（复用）
  halfSpaceEMI/     半空间响应
  tunGrav.pyx/cpp   重力（密度）响应内核
  subModule/        公共子模块
```

## 构建

```bash
cd module
python setup.py build_ext --inplace
```

依赖：Eigen3、FFTW3、Cython、eigency。⚠️ `setup.py` 中为当年本机绝对路径，需自行修改。

## 状态说明

**归档的研究代码，已不再维护。** 写于数年前，作者早已转向其它代码库。

- 数值部分是可信的：它产出过已发表的结果（见上）；
- 但**构建与运行环境已经漂移**——依赖路径、编译器版本、Cython 版本都需要按当前机器重新适配。
  今天想把它跑起来，大概率需要借助 AI 逐条梳理构建错误；
- 没有测试套件，没有 issue 支持，不保证能直接复现论文里的图；
- 保留了当年的 notebook 与脚本（已剥离输出），用于说明当时的实验流程。

如果你的目的是"看清楚怎么算的"，源码够用；如果你的目的是"拿来就能跑"，请预期需要自己动手。

## License

MIT
