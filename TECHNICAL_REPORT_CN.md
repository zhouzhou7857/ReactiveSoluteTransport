# 基于当前实现的技术报告

## 说明

本报告基于当前有效代码 `Code/src`、当前输入格式 `Input/`、以及当前维护的 PHREEQC-PT-RTM 脚本编写。历史备份目录 `Code/Backup0318*` 不作为主逻辑依据。

## A. 总体目标

该代码用于模拟二维离散裂隙网络（DFN）中的粒子追踪溶质运移，并将输运过程与裂隙 aperture 演化耦合。当前活跃耦合方式是 PHREEQC 标定的累计矿物体积变化律：

- 每个注入粒子携带代表性流体体积 `representative_volume`；
- 每个粒子保存累计反应年龄 `particle_age`；
- chemistry 模块计算参考累计体积曲线 `F_ref(t)`；
- 单个输运时间段上的矿物体积增量为 `F_ref(t_end)-F_ref(t_start)`；
- 该体积增量按 `V_particle/Vref` 缩放；
- 各 segment 上累计的矿物体积变化再换算为平均 aperture 增量；
- aperture 更新后，若网络连通性或流场受影响，则重建网络并重算流动。

旧的浓度衰减路径和 `Nb/Nt` 经验 aperture 公式仍保留在代码中，但不是当前默认执行路径。

C++ 主程序只把 `Vref` 当作缩放参考体积读取和使用，并不规定 PHREEQC 参考体系必须代表总注入体积、单个粒子体积或其他体积。这个选择由外部驱动脚本完成；脚本负责生成 PHREEQC 输入，并通过 simulation 文件和 `RST_DELTA_V_VREF` 把对应 `Vref` 传给 C++。

## B. 主流程

### 入口与主要模块

主入口：

- `Code/src/PERFORM.cpp`

主要模块：

- `Code/src/Input_Output/Parameters.h/.cpp`
- `Code/src/Domain_Definition/NetworkMeshes.h/.cpp`
- `Code/src/Domain_Definition/DFNComputation.h/.cpp`
- `Code/src/Transport/Transport.h/.cpp`
- `Code/src/Chemistry/Chemistry.h/.cpp`
- `Code/src/Input_Output/Results.h/.cpp`

### 当前执行顺序

1. `PERFORM.cpp` 创建 `Parameters param`。
2. `Parameters` 读取 `Input/File_names.txt`，或读取命令行传入的替代 file-list。
3. `Parameters::read_param()` 读取 domain、simulation 和 DFN 参数。
4. `PERFORM.cpp` 调用 `ResetChemistryParametersToDefaults()`。
5. `PERFORM.cpp` 先用 simulation input 中的 `Vref` 和 `fracture_out_of_plane_thickness` 配置 chemistry。
6. `PERFORM.cpp` 再根据运行时环境变量配置 `RST_CHEM_MODE` 和反应曲线参数。
7. 根据 DFN 模式分流：
   - `generation_realistic3/4` 使用构造函数版生成器；
   - 其他模式使用文件/模式构造函数。
8. backbone 前输出 `Output/DFN_raw.txt`。
9. 若 `backbone=true`，调用 `return_backbone()` 提取连通流动骨架。
10. 若 `simulation_mode=1`，只写初始诊断并退出。
11. 若 `simulation_mode=2`，执行 `Transport::Particles_Transport()`。
12. `Results` 输出 `cdf.txt` 与 `pdf.txt`。
13. 程序写出最终 DFN、初始 DFN 和 aperture delta。

## C. 输入格式

### File List

`Input/File_names.txt` 当前主用为 3 行格式：

1. domain file
2. simulation file
3. DFN file

第 4 行 chemistry file 仍然兼容旧格式，但当前主路径不会读取 chemistry input 文件。

### Domain 文件

domain 文件读取顺序为：

1. `Lx`
2. `Ly`
3. `Dm`
4. `porosity`
5. left boundary head
6. right boundary head

边界条件固定为：

- 左边界：Dirichlet head
- 右边界：Dirichlet head
- 上下边界：零通量 Neumann

### Simulation 文件

simulation 文件当前读取顺序为：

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
11. `mineral_volume_reference_water_volume` (`Vref`)
12. `fracture_out_of_plane_thickness`
13. `simulation_mode`

向后兼容规则：

- 缺少 `t_injection` 时使用 `t_max`；
- 缺少 `output_interval` 时使用 `t_injection`；
- 缺少 `reaction_dt` 时，若 `nb_part>1` 则使用 `t_injection/(nb_part-1)`，否则使用 `t_injection`；
- 缺少 `Vref` 或 thickness 时使用 chemistry 默认值；
- 缺少 `simulation_mode` 时使用 `2`。

`simulation_mode=1` 是 precheck only；`simulation_mode=2` 是完整模拟。

当前 manuscript 工作流写入 `Vref = V_total = Q_in * t_injection`，并用初始裂隙几何比例设置 PHREEQC 反应面积：`A_ref/V_ref = 2/b_mean_initial`。旧 total-injection 工作流同样写入 `Vref = Q_in * t_injection`，但直接使用整张 active DFN 的物理两壁面积。历史 single-particle 工作流写入 `Vref = V_particle`。

## D. DFN 构建路径

### 构造函数版 realistic3/4

当前 `PERFORM.cpp` 对以下模式使用构造函数版：

```text
generation_realistic3
generation_realistic4
```

调用方式为：

```cpp
NetworkMeshes(param.density_param, param.exponent_param, param, domain)
```

对应 DFN 文件读取格式为：

```text
generation_realistic3
density_param exponent_param b_min b_max mean_lnb RSD_lnb r_min [seed_simu]
```

当前行为：

- `density_param` 是累计密度停止条件，不是固定裂缝条数；
- 裂隙中心在域内均匀随机；
- 裂隙方向在 `[0, pi]` 上均匀随机；
- 裂隙长度由 `exponent_param` 控制；
- aperture 来自截断对数正态分布；
- 当前长度和 aperture 使用同一个随机数驱动，因此二者正相关。

### 文件驱动路径

其他 DFN 模式继续走：

```cpp
NetworkMeshes(param.code_path, param.file_name_DFN, domain)
```

该路径保留用于历史 DFN 输入、单裂隙 benchmark 和已有几何文件。

## E. 粒子模型

每个粒子保存以下关键状态：

- 当前位置 `M`
- 当前 segment `mesh_index`
- 前一个 segment `prev_mesh_index`
- segment 与交点访问历史
- 当前时间 `t`
- 注入时间 `t_injection`
- 当前裂隙内累计平流距离 `L_in_fract`
- 当前裂隙内停留时间 `t_in_fract`
- 累计反应年龄 `particle_age`
- 粒子代表流体体积 `representative_volume`
- 已弃用但保留的 `reactive_concentration`

粒子注入时，`representative_volume` 由入口流动状态确定：

```text
V_particle = |u_inlet| * aperture_inlet * thickness * dt_particle
```

其中 `dt_particle` 来自 `ParticleInjectionTimeShare()`：

- 若 `t_injection>0` 且 `nb_part>1`，使用 `t_injection/(nb_part-1)`；
- 若近似瞬时注入，则使用 `reaction_dt/nb_part` 作为替代时间份额。

## F. 当前活跃 Chemistry-Driven 几何更新

### 参考累计律

当前 chemistry 模块支持两类累计体积律。

默认/`custom_delta_v` 双指数加线性项：

```text
F_ref(t) = A1 * (1 - exp(-k1*t)) + A2 * (1 - exp(-k2*t)) + L*t
```

`rational_precipitation` 模式：

```text
F_ref(t) = Pinf * [1 - w*(1 + a10*t)^(-1/9) - (1-w)*(1 + a2*t)^(-1)]
```

符号约定：

- `DeltaV > 0` 表示溶解，aperture 增大；
- `DeltaV < 0` 表示沉淀，aperture 减小。

### 单粒子增量

单个粒子在一个 residence-time interval 上的贡献为：

```text
DeltaV_particle = [F_ref(t_end) - F_ref(t_start)] * scale
```

其中：

```text
scale = V_particle / Vref
```

可选缩放项包括：

- effective diffusion-height factor；
- Vp-width correction。

当前主 benchmark 脚本默认关闭这两个额外修正项。

### PHREEQC 参考体系选择

当前单矿物 gypsum 工作流中维护三种 PHREEQC 参考体系：

1. 旧 total-injection 参考体系：
   - PHREEQC 水体积：`V_ref = Q_in * t_injection`；
   - PHREEQC 反应面积：整张 active DFN 的物理两壁面积；
   - PT 缩放：`dV_particle = dF_ref * V_particle/V_ref`。
2. 历史 single-particle 参考体系：
   - PHREEQC 水体积：`V_ref = V_particle`；
   - PHREEQC 反应面积：
     `A_ref = A_particle = 2 * V_particle^(2/3)`；
   - PT 缩放仍为：`dV_particle = dF_ref * V_particle/V_ref`。
3. 当前 manuscript 总注入体积 + 初始 A/V 参考体系：
   - PHREEQC 水体积：`V_ref = V_total = Q_in*t_injection`；
   - 初始几何比例：`A_ref/V_ref = 2/b_mean_initial`；
   - PHREEQC 反应面积：`A_ref = V_ref * 2/b_mean_initial`；
   - 对复杂 DFN，`b_mean_initial` 使用初始 aperture 的长度加权平均；
   - PT 缩放仍为：`dV_particle = dF_ref * V_particle/V_ref`。

这些选择改变的是离线 PHREEQC 参考系统，也就是 `F_ref(t)` 的来源、`Vref` 和 `A_ref` 的取值；C++ 中粒子输运、反应年龄累计、segment 体积累计和 aperture 映射算法不变。当前 manuscript 选择让 PHREEQC 化学参考曲线不再随粒子数改变，同时保留初始局部裂隙 `A/V` 比例。

### Segment 累计与 aperture 映射

`Transport.cpp` 在一个 `reaction_dt` operator-splitting 步内先累计所有粒子对每个 segment 的 `DeltaV`，再统一应用几何变化：

```text
delta_b = delta_V / (segment_length * thickness * 2)
```

`/2` 表示双侧壁面均匀换算。

`ClampApertureToMinimumThreshold()` 会防止负 aperture，并对低于 `MINIMUM_FRACTURE_APERTURE` 的正 aperture 做阈值处理。若 aperture 变为 0，代码会触发网络重建与流场更新。

## G. 运行时 Chemistry 配置

支持的 `RST_CHEM_MODE`：

- `default`
- `gypsum_fast2`
- `custom_delta_v`
- `rational_precipitation`
- `coscaling_response_surface`

支持的环境变量：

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

当前 `scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py` 使用 `custom_delta_v`，将 PHREEQC 输出拟合成双指数曲线后通过 `RST_DELTA_V_*` 传入 C++。`rational_precipitation` 是代码支持的另一种运行模式，适用于已知 rational fit 参数的场景。

## H. 输出

当前运行可能生成：

- `Output/DFN_raw.txt`
- `Output/DFN_init.txt`
- `Output/DFN.txt`
- `Output/DFN_aperture_delta.txt`
- `Output/DFN_step*.txt`
- `Output/particle_positions_t*.csv`
- `Output/mineral_volume_timeseries.csv`
- `Output/cdf.txt`
- `Output/pdf.txt`

其中：

- `DFN_raw.txt` 是 backbone 筛选前的原始 DFN；
- `DFN_init.txt` 是 backbone 后、反应更新前的 DFN；
- `DFN_aperture_delta.txt` 记录相对初始 DFN 的 aperture 变化；
- `mineral_volume_timeseries.csv` 记录每步矿物体积变化、累计矿物体积变化和累计沉淀体积。

## I. 当前脚本工作流

主要维护脚本：

- `scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py`
  - 生成 case 输入；
  - precheck 估算流量、速度和 crossing time；
  - 生成并运行 PHREEQC；
  - 使用旧 total-injection 参考体系：`V_ref = Q_in*t_injection`，反应面积为整张 DFN 的物理两壁面积；
  - 拟合 `F_ref(t)`；
  - 运行 reactive PT-RTM；
  - 根据最终 aperture 运行 initial/final BTC；
  - 写 summary、validation 和 figure。
- `scripts/run_manuscript_single_particle_segmentation.py`
  - 当前 manuscript 总注入体积 + 初始 A/V 参考体系主流程；
  - 自动生成 file-mode segmented DFN，默认 `RST_SEGMENTATION_N=4`；
  - 分段几何写入 `Input/DFN_files/manuscript_generated/<RUN_TAG>/seg_n4/`；
  - precheck 估算 `Q_in`、`V_total = Q_in*t_injection` 和名义 `V_particle`；
  - PHREEQC 使用 `V_ref = V_total`；
  - PHREEQC 反应面积使用 `A_ref = V_ref * 2/b_mean_initial`；
  - 当前 manuscript case 使用 `reaction_dt=100 s`、`nb_part=1e6`、`dp=100 Pa`、`t_injection=t_total=1e7 s`；
  - 运行 reactive PT-RTM 时关闭 `RST_USE_VP_WIDTH_CORRECTION` 和 `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR`；
  - reactive run 结束后，根据初始几何和最终几何分别运行 pure-transport BTC；BTC 中所有 `RST_DELTA_V_*` 反应系数置零，`t_injection=0`，表示 pulse injection；
  - 写 `summary.csv`、`validation/validation_report.md`、常规 figures、paper mechanism figures 和脚本快照。
- `scripts/build_dfn2_segmented_geometries.py`
  - 生成 DFN2 分段敏感性几何。
- `scripts/plot_dfn2_sensitivity_btc.py`
  - reaction_dt 和粒子数敏感性 BTC。
- `scripts/plot_dfn2_segmentation_sensitivity.py`
  - segmentation sensitivity 后处理。
- `scripts/plot_song_selected_paper_mechanism_figures.py`
  - 论文机制图和指标表。

## J. 旧接口状态

以下旧接口仍保留：

- `UpdateReactiveConcentration()`
- `EvaluateReactiveStep()`
- `ComputeAperture()`
- `ComputeDeltaAperture()`
- `NetworkMeshes::ChangeAperture()`
- `NetworkMeshes::ChangeApertureByRatio()`

这些主要用于兼容性和历史参考，不是当前主执行路径的默认机制。

## K. Calcite-Gypsum Co-Scaling 扩展

V6 增加了双矿物 reduced-order chemistry 模式：

```text
RST_CHEM_MODE=coscaling_response_surface
```

该模式读取离线 PHREEQC 生成并拟合好的响应面：

```text
RST_COSCALE_TABLE=/absolute/path/to/coscaling_response_surface_params.csv
```

CSV 每行对应一个控制比值：

```text
R = alkalinity / sulfate
```

表头为：

```text
R,calcite_Pinf,calcite_w,calcite_a10,calcite_a2,gypsum_Pinf,gypsum_w,gypsum_a10,gypsum_a2
```

每个矿物使用 rational cumulative precipitation law：

```text
F_m(t,R) =
    Pinf_m(R) * [
        1
        - w_m(R)*(1+a10_m(R)*t)^(-1/9)
        - (1-w_m(R))*(1+a2_m(R)*t)^(-1)
    ]
```

插值规则：

- 在 `log(R)` 上插值；
- `abs(Pinf)`、`a10`、`a2` 使用 log-linear interpolation；
- `w` 使用普通线性插值并限制到 `[0,1]`；
- 如果粒子当前 `R` 超出表格范围，则 clamp 到最近的 R，并只警告一次。

双矿物模式下，每个粒子额外携带：

- `ca_moles`
- `alkalinity_moles`
- `sulfate_moles`
- `chemistry_R`

粒子经过 segment 时：

```text
dV_calcite =
    [F_calcite(t_end,R)-F_calcite(t_start,R)] * V_particle/Vref

dV_gypsum =
    [F_gypsum(t_end,R)-F_gypsum(t_start,R)] * V_particle/Vref
```

沉淀消耗关系：

```text
Calcite consumes: 1 Ca + 1 alkalinity/carbonate proxy
Gypsum  consumes: 1 Ca + 1 sulfate
```

如果请求沉淀超过粒子可用 Ca、alkalinity 或 sulfate，则 calcite 和 gypsum 的沉淀体积用同一个 limiting factor 成比例缩小，保证粒子化学库存不为负。

aperture 更新公式不变：

```text
dV_total = dV_calcite + dV_gypsum
delta_b = dV_total / (segment_length * thickness * 2)
```

如果未设置 `RST_CHEM_MODE`，代码默认仍为 `single_mineral`，保持旧 gypsum-only benchmark 兼容。如果设置了 `RST_CHEM_MODE=coscaling_response_surface` 但没有提供 `RST_COSCALE_TABLE`，程序会直接报错退出。

## L. 正式 Co-Scaling 数据集和复现

当前正式 calcite-gypsum 数据集位于：

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/
```

主要脚本：

- `scripts/generate_calcite_gypsum_coscaling_surface.py`
  - 生成 10 个 R 的 PHREEQC 输入；
  - 运行 PHREEQC；
  - 解析 selected output；
  - 转换为 signed mineral volume；
  - 拟合响应面参数；
  - 写出 `coscaling_response_surface_params.csv`。
- `scripts/run_calcite_gypsum_coscaling_formal_PT.py`
  - 读取响应面；
  - 对 `R=0.010, 0.129, 0.359, 1.000` 运行 PT-DFN；
  - 写出 mineral-specific segment outputs、time series、particle chemistry diagnostics。
- `scripts/plot_coscaling_sensitivity_analysis.py`
  - 生成 response-surface、dynamic R、2D DFN、comparison plots。

论文图件集合和中文操作手册位于：

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/paper_figure_set/
```

中文复现手册：

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/paper_figure_set/中文操作手册.md
```

## M. 只使用单一 Gypsum Scaling 的方法

不要设置双矿物模式：

```bash
unset RST_CHEM_MODE
unset RST_COSCALE_TABLE
unset RST_INIT_CA_MOL_PER_M3
unset RST_INIT_ALK_MOL_PER_M3
unset RST_INIT_SO4_MOL_PER_M3
unset RST_CALCITE_MOLAR_VOLUME
unset RST_GYPSUM_MOLAR_VOLUME
```

此时程序默认使用 `single_mineral`。也可以显式设置：

```bash
export RST_CHEM_MODE=single_mineral
```

复现旧 gypsum-only benchmark 时，继续使用：

```bash
python3 scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py
```

该脚本会进入 `custom_delta_v` 单矿物模式，用一条 gypsum 参考曲线 `F_ref(t)` 驱动 PT：

```text
dV_particle = [F_ref(t_end)-F_ref(t_start)] * V_particle/Vref
```

因此旧的单矿物 aperture 更新、符号约定和 benchmark 结果仍保持兼容。
