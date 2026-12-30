# 贡献指南 (Contributing to OpenExplicit)

感谢你关注并参与 **OpenExplicit**！本项目的核心目标是**让所有人不受特定商业计算软件与特定硬件的束缚，只要有 CPU 或显卡算力就能完成高保真显式有限元计算**。

为了守住代码的可移植性、可维护性与物理可信度，提交代码（Pull Request）前请遵循以下三条工程底线：

---

## 1. 零强制第三方依赖与纯 CPU 兜底保障
- 核心求解库（`src/common/`、`src/cpu/`）必须保持纯标准 **`C++17`**，不引入 Boost、Eigen、MPI 或特定平台私有库，确保任何装有 CMake 与 C++ 编译器的 Linux / macOS / Windows 机器在无显卡（`-DOPENEXPLICIT_ENABLE_CUDA=OFF`）环境下都能一键编译并跑通全部物理单测。
- 任何新增的 GPU 核函数（`src/gpu/`）都必须有行为等价的 CPU 实现，不能出现“只有某款显卡才能算、CPU 算不了”的功能分裂。

## 2. CPU / GPU 同源物理与确定性回归门禁
- 单元几何、应变率、客观应力率、本构返回映射与步进时钟逻辑应尽量放在 `src/common/` 中通过 `FHY_HD`（`__host__ __device__`）共享，避免 CPU 与 GPU 各写一套物理公式导致隐性漂移。
- 新增单元或本构必须同时支持确定性 `Gather` 组装模式与高吞吐 `Atomic` 模式，并在 `tests/` 中补充对应的 CTest 用例：
  - 单单元级理论解析解测试（含刚体平移/大角度刚体旋转客观性、大坐标平移 `--y-offset` 单精度不变性）；
  - 多单元网格上 `CPU ↔ CUDA Gather` 的跨后端一致性测试；
  - 若涉及新的历史状态变量，须同步接入 `src/common/checkpoint.hpp` 并验证中途落盘冷启动续算的 **bit-exact（逐比特零差）** 特性。

## 3. 物理诚实与公开可复现对标
- **严禁调参凑数**：不得为了贴合某个参考数值而在代码里硬编码缺乏力学依据的经验修正系数。若因单元积分方案或沙漏公式差异存在固有偏差，请在文档和注释中如实说明原因并给出网格/步长敏感性检查。
- 物理量在内核、CLI、CSV 与 JSON 输出中统一采用 **国际单位制（SI：`m, kg, s, N, Pa, J`）**；任何结果可视化脚本或导出工具默认必须使用 **`1×` 真实变形比例**。

---

## 本地自检流程

提交 PR 前，请确保在本地通过 `Release` 构建与全部 CTest 测试且无编译器警告：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```
