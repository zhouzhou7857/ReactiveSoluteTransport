# ReactiveSoluteTransport

## 项目概述

ReactiveSoluteTransport 是一个二维离散裂隙网络（DFN）中的粒子追踪溶质运移与反应-几何耦合程序，当前有效主线代码位于 `Code/src`。

当前主流程是：

1. 读取域、模拟和 DFN 输入文件；
2. 从文件读取或构造函数生成 DFN；
3. 计算裂隙网络流动并提取 backbone；
4. 执行粒子追踪；
5. 按粒子年龄驱动的累计矿物体积变化 `DeltaV` 更新裂隙 aperture；
6. aperture 变化后必要时重建网络并重算流场；
7. 输出突破曲线、粒子快照、DFN 快照和矿物体积时间序列。

## 当前主线特点

- 以粒子追踪方式模拟裂隙内平流与基质扩散。
- 支持无限基质与有限基质两种输运模式。
- 支持均匀注入、局部注入和入口通量加权注入；当前主程序默认使用入口通量加权注入。
- 当前 aperture 更新是 chemistry-driven 的 `DeltaV` 累积律，而不是旧的粒子通过量经验公式。
- 每个粒子在注入时按入口通量获得 `representative_volume`，并在输运中累积 `particle_age`。
- 当前主路径不再从 `Input/Chemistry_files/` 读取活跃 chemistry 参数。
- `Vref`、fracture thickness、`reaction_dt` 和 `simulation_mode` 由 simulation input 读取；反应曲线系数可由运行时环境变量覆盖。
- 支持 `default`、`custom_delta_v`、`gypsum_fast2`、`rational_precipitation` 和 `coscaling_response_surface` chemistry 运行模式。
- 支持 `generation_realistic3` 和 `generation_realistic4` 的构造函数版 DFN 生成路径。
- 运行时会输出 backbone 前的 `Output/DFN_raw.txt`，用于检查原始 DFN。

## 当前适用情况

当前版本最适合用于以下问题：

- 过饱和 Ca-SO4 水在 gypsum fracture 或 DFN 中的 kinetic precipitation；
- 反应可先用 PHREEQC 在参考水体积 `Vref` 上计算累计矿物体积变化 `F_ref(t)`；
- PHREEQC 曲线可用双指数加线性项或 rational precipitation 公式拟合；
- 粒子追踪中每个粒子代表一部分注入流体，使用 `V_particle / Vref` 作为权重；
- 研究沉淀导致的 aperture reduction、流速重分配、停留时间与空间分布之间的反馈。

当前版本不再建议用“每个 particle parcel 在线调用 PHREEQC”解释反应。推荐做法是先离线生成一条参考反应曲线 `F_ref(t)`，再在 PT 中按 `V_particle/Vref` 缩放。参考体系本身由驱动脚本决定：旧脚本可使用总注入体积和整张 DFN 反应面积；历史 single-particle 工作流可使用单个粒子的水体积和单个粒子对应面积；当前 manuscript 工作流使用总注入体积，同时用初始几何比例 `A_ref/V_ref = 2/b_mean_initial` 修正 PHREEQC 反应面积，从而降低粒子数对化学参考曲线的影响。

## Calcite-Gypsum 双矿物 Co-Scaling 模式

V6 增加了由离线 PHREEQC 响应面驱动的 calcite-gypsum co-scaling 模式。该模式不在 PT 中在线调用 PHREEQC，而是读取预先拟合好的响应面：

```text
F_calcite(t,R)
F_gypsum(t,R)
R = alkalinity / sulfate
```

响应面 CSV 表头为：

```text
R,calcite_Pinf,calcite_w,calcite_a10,calcite_a2,gypsum_Pinf,gypsum_w,gypsum_a10,gypsum_a2
```

运行时启用方式：

```bash
export RST_CHEM_MODE=coscaling_response_surface
export RST_COSCALE_TABLE=/absolute/path/to/coscaling_response_surface_params.csv
export RST_INIT_CA_MOL_PER_M3=150
export RST_INIT_SO4_MOL_PER_M3=150
export RST_INIT_ALK_MOL_PER_M3=<R*150>
export RST_CALCITE_MOLAR_VOLUME=3.69e-5
export RST_GYPSUM_MOLAR_VOLUME=7.39e-5
```

粒子注入时携带 Ca、alkalinity、sulfate 摩尔数；输运过程中根据当前粒子 `R` 在响应面上插值，分别计算 calcite 和 gypsum 的体积增量。几何更新仍只使用总矿物体积：

```text
dV_total = dV_calcite + dV_gypsum
delta_b = dV_total / (segment_length * thickness * 2)
```

正式 co-scaling benchmark 位于：

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/
```

其中：

- `coscaling_response_surface_params.csv` 是最终响应面；
- `run_phreeqc_response_surface.sh` 可重跑 PHREEQC 响应面生成；
- `PT_runs/results_PT_coscaling_formal_20260507_183857/` 是正式 PT 结果；
- `paper_figure_set/中文操作手册.md` 是完整中文复现手册。

## 如何只运行以前的单一 Gypsum Scaling

不要设置 `RST_CHEM_MODE=coscaling_response_surface`，也不要设置 `RST_COSCALE_TABLE`。最稳妥做法是：

```bash
unset RST_CHEM_MODE
unset RST_COSCALE_TABLE
unset RST_INIT_CA_MOL_PER_M3
unset RST_INIT_ALK_MOL_PER_M3
unset RST_INIT_SO4_MOL_PER_M3
unset RST_CALCITE_MOLAR_VOLUME
unset RST_GYPSUM_MOLAR_VOLUME
```

此时代码默认进入 `single_mineral`。也可以显式设置：

```bash
export RST_CHEM_MODE=single_mineral
```

如果要复现之前的 gypsum-only PHREEQC 拟合工作流，继续使用：

```bash
python3 scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py
```

该脚本使用旧的单矿物 `custom_delta_v` 模式，把 PHREEQC gypsum 曲线拟合成一条 `F_ref(t)`，再在 PT 中按 `V_particle/Vref` 缩放。

当前 manuscript 总注入体积 + 初始 A/V 参考体系工作流使用：

```bash
RST_RUN_TAG=Manuscript_total_initial_AoverV_seg_n4_rdt100_YYYYMMDD_HHMMSS \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_PRESSURE_DROP_PA=100 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=150 \
RST_S6_MMOL_PER_KGW=150 \
RST_NB_PART=1000000 \
RST_REACTION_DT=100 \
RST_SEGMENTATION_N=4 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

这个脚本与旧 total-injection 脚本的核心区别是：

- 自动生成 `n=4` 的分段 DFN 文件，保存在 `Input/DFN_files/manuscript_generated/<RUN_TAG>/seg_n4/`；
- precheck 后用 `Q_in` 和 `t_injection` 得到总注入体积，同时计算名义单粒子体积 `V_particle = Q_in * t_injection/(nb_part-1)`；
- PHREEQC 水体积使用 `V_ref = V_total = Q_in*t_injection`；
- PHREEQC 反应表面积使用初始局部几何比例：
  `A_ref = V_ref * 2/b_mean_initial`；
- 对复杂 DFN，`b_mean_initial` 使用初始 aperture 的长度加权平均值；
- PT 中仍使用同一个 C++ 算法：
  `dV_particle = [F_ref(t_end)-F_ref(t_start)] * V_particle/Vref`；
- 默认关闭 `RST_USE_VP_WIDTH_CORRECTION` 和 `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR`；
- reactive PT-RTM 完成后，用初始几何和最终几何分别运行 pure-transport BTC，BTC 中反应系数置零。

## 技术栈

- 语言：C++
- 几何：CGAL
- 数值与特殊函数：Boost
- 线性代数/求解：uBLAS 风格结构与 SuiteSparse 相关依赖
- 可视化：OpenGL / GLUT
- 工程方式：Eclipse CDT + GNU Make

## 输入格式

### File list

`Input/File_names.txt` 当前主用为 3 行格式：

1. domain file
2. simulation file
3. DFN file

第 4 行 chemistry file 仍兼容旧格式，但当前主路径不会再读取 chemistry input 文件。

### Domain 文件

位于 `Input/Domain_files/`，当前读取顺序为：

1. `Lx`
2. `Ly`
3. `Dm`
4. `porosity`
5. left boundary head
6. right boundary head

### Simulation 文件

位于 `Input/Simulation_files/`，当前读取顺序为：

1. `nb_part`
2. `proba_transfer`
3. `simu_option`
4. `t_min`
5. `t_max`
6. `Nt`
7. `seed_simu`
8. `t_injection`
9. `output_interval`
10. `reaction_dt`
11. `Vref`
12. `fracture_out_of_plane_thickness`
13. `simulation_mode`

若旧输入文件缺少第 8 行之后的字段，代码会使用默认值或向后兼容逻辑。`simulation_mode=1` 表示 precheck only，会写出初始诊断后退出；`simulation_mode=2` 表示完整 PT-RTM 模拟。

### DFN 文件

位于 `Input/DFN_files/`。当前主程序在 `PERFORM.cpp` 中分两类处理：

- `generation_realistic3` / `generation_realistic4`
  - 走构造函数版：
    `NetworkMeshes(param.density_param, param.exponent_param, param, domain)`
- 其他模式
  - 走原来的文件/模式构造函数：
    `NetworkMeshes(param.code_path, param.file_name_DFN, domain)`

对于 `generation_realistic3/4`，当前读取参数为：

```text
generation_realistic3
density_param exponent_param b_min b_max mean_lnb RSD_lnb r_min [seed_simu]
```

其中 `density_param` 是累计密度停止条件，不是精确裂缝条数；当前长度与 aperture 使用同一个随机数驱动，因此更长裂隙倾向于更大 aperture。

## Chemistry-Driven Aperture 更新

当前几何更新链条为：

1. 粒子注入时获得 `representative_volume`；
2. 粒子输运时累计 `particle_age`；
3. chemistry 模块计算参考曲线增量：
   `DeltaV_ref = F_ref(t_end) - F_ref(t_start)`；
4. 单粒子贡献按 `V_particle / Vref` 缩放；
5. 每个 operator-splitting 时间步内，所有粒子的 `DeltaV` 先按 segment 累计；
6. 累计矿物体积统一换算为 aperture 增量：
   `delta_b = delta_V / (segment_length * thickness * 2)`；
7. 若 aperture 触及零值，则重建网络、提取 backbone 并重算流场。

默认双指数参考律为：

```text
F_ref(t) = A1 * (1 - exp(-k1*t)) + A2 * (1 - exp(-k2*t)) + L*t
```

`rational_precipitation` 模式为：

```text
F_ref(t) = Pinf * [1 - w*(1 + a10*t)^(-1/9) - (1-w)*(1 + a2*t)^(-1)]
```

约定：正 `DeltaV` 表示溶解导致孔隙体积增加，负 `DeltaV` 表示沉淀导致 aperture 减小。

## 运行时 Chemistry 控制

`PERFORM.cpp` 支持以下环境变量：

- `RST_CHEM_MODE`
- `RST_DELTA_V_A1`
- `RST_DELTA_V_K1`
- `RST_DELTA_V_A2`
- `RST_DELTA_V_K2`
- `RST_DELTA_V_L`
- `RST_RATIONAL_PINF`
- `RST_RATIONAL_WEIGHT`
- `RST_RATIONAL_A10`
- `RST_RATIONAL_A2`
- `RST_COSCALE_TABLE`
- `RST_INIT_CA_MOL_PER_M3`
- `RST_INIT_ALK_MOL_PER_M3`
- `RST_INIT_SO4_MOL_PER_M3`
- `RST_CALCITE_MOLAR_VOLUME`
- `RST_GYPSUM_MOLAR_VOLUME`
- `RST_DELTA_V_VREF`
- `RST_FRACTURE_THICKNESS`
- `RST_USE_VP_WIDTH_CORRECTION`
- `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR`
- `RST_EFFECTIVE_DIFFUSION_COEFFICIENT`
- `RST_EFFECTIVE_DIFFUSION_TIME`

当前 `scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py` 使用 `custom_delta_v` 模式，把 PHREEQC 输出拟合为双指数曲线并通过环境变量传给 C++ 程序；旧的 `scripts/run_song_selected_phreeqc_pipeline.py` 也保留了 `custom_delta_v` 工作流。代码层面仍保留 `rational_precipitation`，可用于 rational curve 参数已知的运行。

## Benchmark 和脚本

当前仓库中主要维护的批处理与分析脚本包括：

- `scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py`
  - Song selected 10 cm DFN precipitation 主流程；
  - 生成/校准输入、运行 PHREEQC、拟合 `F_ref(t)`、运行 PT-RTM、运行初始/最终 BTC；
  - 使用旧的 total-injection PHREEQC 参考体系，即 `V_ref = Q_in*t_injection`，反应面积为整张 DFN 的物理两壁面积；
  - 支持 `RST_PRESSURE_DROP_PA`、`RST_T_INJECTION`、`RST_CA_MMOL_PER_KGW`、`RST_S6_MMOL_PER_KGW`、`RST_REACTION_DT`、`RST_NB_PART`、`RST_CASES`、`RST_DFN_OVERRIDE` 等环境变量。
- `scripts/run_manuscript_single_particle_segmentation.py`
  - 当前 manuscript 总注入体积 + 初始 A/V 参考体系主流程；
  - 自动构建 `n=4` segmented DFN；
  - PHREEQC 使用 `V_ref = V_total = Q_in*t_injection`；
  - PHREEQC 反应面积使用 `A_ref = V_ref * 2/b_mean_initial`，复杂 DFN 中 `b_mean_initial` 为长度加权平均初始 aperture；
  - 当前 manuscript case 使用 `reaction_dt=100 s`、`nb_part=1e6`、`dp=100 Pa`、`t_injection=t_total=1e7 s`；
  - 生成 summary、validation、常规 figures 和 paper mechanism figures。
- `scripts/build_dfn2_segmented_geometries.py`
  - 构建 DFN2 segmentation sensitivity 使用的几何。
- `scripts/plot_dfn2_sensitivity_btc.py`
  - 反应时间步和粒子数敏感性 BTC 图。
- `scripts/plot_dfn2_segmentation_sensitivity.py`
  - DFN2 分段敏感性图。
- `scripts/plot_song_selected_paper_mechanism_figures.py`
  - 论文机制图与指标表生成。
- `scripts/plot_btc_pdf_overview_style.py`
  - BTC/PDF overview 风格图。
- `scripts/plot_correct_aperture_difference_maps.py`
  - aperture difference map 后处理。

## 核心文件

- `Code/src/PERFORM.cpp`
  - 主入口，负责参数读取、chemistry 配置、DFN 构建分流、backbone、输运和结果输出。
- `Code/src/Input_Output/Parameters.cpp`
  - 读取 domain、simulation 和 DFN 参数。
- `Code/src/Domain_Definition/NetworkMeshes.cpp`
  - DFN 读取、DFN 生成、交点处理、backbone、流速计算。
- `Code/src/Transport/Transport.cpp`
  - 粒子注入、步进输运、chemistry 耦合 aperture 更新、DFN/粒子快照和矿物体积时间序列。
- `Code/src/Chemistry/Chemistry.cpp`
  - `F_ref(t)`、粒子体积缩放和 aperture 增量换算。
- `Code/src/Input_Output/Results.cpp`
  - 输出 `cdf.txt` 和 `pdf.txt`。

## 输出文件

当前主流程运行后常见输出包括：

- `Output/DFN_raw.txt`
  - backbone 之前的原始 DFN
- `Output/DFN_init.txt`
  - backbone 后、输运更新前的初始 DFN
- `Output/DFN.txt`
  - 当前/最终 DFN
- `Output/DFN_aperture_delta.txt`
  - 相对初始 DFN 的 aperture 变化
- `Output/DFN_step*.txt`
  - 随 `output_interval` 记录的 DFN 快照
- `Output/particle_positions_t*.csv`
  - 粒子位置快照
- `Output/mineral_volume_timeseries.csv`
  - 每个 reaction step 的矿物体积变化、累计矿物体积变化和累计沉淀体积
- `Output/cdf.txt`
  - 到达时间累计分布
- `Output/pdf.txt`
  - 到达时间概率密度

## 当前代码说明

- 当前主线说明以 `Code/src` 为准。
- `Code/Backup0318`、`Code/Backup0318_unmodified` 仅为历史参考。
- `Code/Release` 和 `Code/Debug` 是构建产物目录，不应作为主逻辑说明来源。
