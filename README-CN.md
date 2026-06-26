# Mini Linear System Theory（迷你线性系统理论）

**从零开始、零依赖的 C 语言实现**，涵盖大学级线性系统理论——由 Kalman（1960）奠定的现代控制工程数学基础。每个模块将状态空间形式化、规范分解和最优设计方法转化为可运行的 C 代码，在教科书方程与计算实践之间架设桥梁。

## 子模块

| 子模块 | 主题 | 参考课程 |
|--------|--------|-------------|
| [mini-state-space-model](mini-state-space-model/) | LTI 状态空间表示（A,B,C,D），稳定性分析，Gramians 矩阵，离散化（零阶保持/Tustin），实现理论 | MIT 6.241J, Stanford EE363 |
| [mini-controllability-observability](mini-controllability-observability/) | Kalman 秩判据，能控/能观 Gramians，PBH 特征值/特征向量检验，规范型，平衡实现 | MIT 6.241J, MIT 2.151 |
| [mini-pole-placement-design](mini-pole-placement-design/) | Ackermann 公式，Bass-Gura 方法，Sylvester 方程，多输入 SVD/QR 极点配置，鲁棒特征结构配置，最小增益设计 | MIT 6.241J, Stanford AA203 |
| [mini-state-observer-estimator](mini-state-observer-estimator/) | Luenberger 观测器，自适应观测器，扰动观测器（DOB），扩展卡尔曼滤波器（EKF），状态与参数联合估计 | MIT 6.241J, MIT 16.30 |
| [mini-lq-optimal-regulator](mini-lq-optimal-regulator/) | 连续/离散 LQR，代数 Riccati 方程（ARE/DARE），有限时域 LQR，Kalman 保证鲁棒裕度（1964） | MIT 6.241J, Stanford AA203 |
| [mini-kalman-decomposition](mini-kalman-decomposition/) | Kalman 四子空间分解（CO/COb/CbO/CbOb），控制器/观测器规范型，模态分解，最小实现提取 | MIT 6.241J, MIT 2.151 |
| [mini-transfer-function-matrix](mini-transfer-function-matrix/) | MIMO 传递函数矩阵，状态空间↔传递函数转换，矩阵分式描述（MFD），Smith-McMillan 标准型，互质分解，传输零点 | MIT 6.241J, Stanford EE363 |
| [mini-linear-matrix-inequality](mini-linear-matrix-inequality/) | LMI 公式化（F₀ + ΣxᵢFᵢ ≻ 0），Lyapunov 稳定性 LMI，半定规划（SDP），可行性分析，衰减率约束 | MIT 6.241J, Stanford EE363 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，与 Kalman（1960）、Chen（1999）、Kailath（1980）对齐
- **从零实现** — 不使用现有控制库；每个算法从线性代数与优化原语构建

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-state-space-model
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-linear-system-theory/
├── mini-state-space-model/          # 状态空间表示、稳定性、离散化、Gramians
├── mini-controllability-observability/ # Kalman 秩判据、Gramians、PBH 检验、规范型
├── mini-pole-placement-design/      # Ackermann、Bass-Gura、多输入配置、特征结构
├── mini-state-observer-estimator/   # Luenberger、自适应、扰动观测器、EKF
├── mini-lq-optimal-regulator/       # LQR、Riccati 方程、保证鲁棒裕度
├── mini-kalman-decomposition/       # 四子空间分解、规范型、最小实现
├── mini-transfer-function-matrix/   # MIMO 传递函数、SS↔TF 转换、MFD、互质分解
└── mini-linear-matrix-inequality/   # LMI 公式化、Lyapunov LMI、SDP 可行性
```

## 许可证

MIT
