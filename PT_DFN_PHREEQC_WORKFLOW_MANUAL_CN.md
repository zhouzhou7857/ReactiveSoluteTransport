# PT-DFN-PHREEQC 计算操作手册

本文档说明当前仓库中 `Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607` 这类 PT-DFN-PHREEQC 算例的完整手工工作流程。重点对应以下链条：

```text
DFN 分割 -> precheck 计算流量/粒子体积 -> 生成 PHREEQC 参考体系
-> 运行 PHREEQC -> 拟合 F_ref(t) 反应体积函数
-> C++ PT-RTM 计算 aperture 更新 -> 生成最终 DFN
-> 初始/最终几何 pure-transport BTC -> 汇总作图
```

当前有效代码以 `Code/src` 为准，主可执行文件是：

```bash
Code/Release/ReactiveTransportPart
```

主控 Python 脚本是：

```bash
scripts/run_manuscript_single_particle_segmentation.py
```

分割数敏感性批处理包装脚本是：

```bash
scripts/run_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py
```

## 1. 这批 Manuscript2 算例的参数

以输出目录

```text
Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607 （网格分割敏感性测试）
```

为例，参数为：

```text
DFN case              p16_a2p5，即 DFN3
segmentation_n        1, 2, 3, 4, 5
Ca                    25 mmol/kgw
S(6)                  25 mmol/kgw
pressure drop          1500 Pa
t_injection            1e7 s
t_total                1e7 s
reactive particle      1e6
reaction_dt            100 s
PHREEQC mode           total_initial_aoverv
chemistry mode in C++  custom_delta_v
fracture thickness     1.0 m
```

注意：汇总目录本身只存放 `run_index.csv`、汇总指标和图。真正计算输出在各 run root 中：

```text
Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n1
Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n2
Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n3
Output/Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt100s
Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n5
```

其中 `n=4` 复用了反应时间敏感性中的 `rdt100s` 基准 run，而不是单独的 `..._n4` 目录。这个映射记录在：

```text
Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607 （网格分割敏感性测试）/run_index.csv
```

## 2. 软件和路径检查

在仓库根目录执行：

```bash
cd /home/zhouw/Documents/Codes/ReactiveSoluteTransport
```

确认 C++ 可执行文件存在：

```bash
ls -lh Code/Release/ReactiveTransportPart
```

如需重新编译：

```bash
cd Code/Release
make clean
make -j
cd ../..
```

确认 PHREEQC 路径。主脚本中使用：

```text
PHREEQC executable: /usr/local/bin/phreeqc
PHREEQC database:   /home/zhouw/Documents/Codes/phreeqc-3.8.6-17100/database/phreeqc.dat
```

检查命令：

```bash
/usr/local/bin/phreeqc -v
ls /home/zhouw/Documents/Codes/phreeqc-3.8.6-17100/database/phreeqc.dat
```

Python 依赖至少需要 `numpy`、`scipy`、`matplotlib`。

## 3. 推荐的一键批处理复现方式

如果目标是复现整组分割数敏感性，优先用包装脚本。它会循环 `segmentation_n`、调用主控脚本、写 `run_index.csv`。

```bash
cd /home/zhouw/Documents/Codes/ReactiveSoluteTransport

RST_DFN3_SEG_GROUP='Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607 （网格分割敏感性测试）' \
RST_DFN3_SEG_VALUES='1,2,3,4,5' \
RST_DFN3_SEG_BASELINE_N4_RUN='Output/Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt100s' \
RST_CASES=p16_a2p5 \
RST_PRESSURE_DROP_PA=1500 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=25 \
RST_S6_MMOL_PER_KGW=25 \
RST_NB_PART=1000000 \
RST_BTC_NB_PART=100000 \
RST_REACTION_DT=100 \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
python3 scripts/run_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py
```

该包装脚本内部会设置大粒子运行的内存控制开关：

```text
RST_RECORD_PARTICLE_POSITIONS=0
RST_RECORD_INITIAL_PARTICLE_POSITIONS=0
RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0
RST_RECORD_PARTICLE_HISTORIES=0
RST_USE_PROJECTION_CACHE=0
RST_RECORD_SEGMENT_TIMES=0
RST_RTM_STORE_ARRIVAL_TIMES=0
RST_ACTIVE_ONLY_PARTICLES=1
RST_ACTIVE_PARTICLE_COMPACT_INTERVAL=100
RST_SKIP_INITIAL_BTC=1
```

因此这批 `Manuscript2` 分割敏感性默认只生成 final BTC；若需要 initial BTC，应对单个 run 使用主控脚本并取消 `RST_SKIP_INITIAL_BTC=1`。

## 4. 单个分割数 run 的手工运行命令

例如手工跑 `n=2`：

```bash
cd /home/zhouw/Documents/Codes/ReactiveSoluteTransport

RST_RUN_TAG=Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n2 \
RST_CASES=p16_a2p5 \
RST_PRESSURE_DROP_PA=1500 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=25 \
RST_S6_MMOL_PER_KGW=25 \
RST_NB_PART=1000000 \
RST_BTC_NB_PART=100000 \
RST_REACTION_DT=100 \
RST_SEGMENTATION_N=2 \
RST_SKIP_INITIAL_BTC=1 \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_RESUME_EXISTING=1 \
RST_BTC_T_MAX=1e7 \
RST_BTC_REACTION_DT=5000 \
RST_RECORD_PARTICLE_POSITIONS=0 \
RST_RECORD_INITIAL_PARTICLE_POSITIONS=0 \
RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0 \
RST_RECORD_PARTICLE_HISTORIES=0 \
RST_USE_PROJECTION_CACHE=0 \
RST_RECORD_SEGMENT_TIMES=0 \
RST_RTM_STORE_ARRIVAL_TIMES=0 \
RST_ACTIVE_ONLY_PARTICLES=1 \
RST_ACTIVE_PARTICLE_COMPACT_INTERVAL=100 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

其他分割数只需改：

```text
RST_RUN_TAG=..._n1, ..._n3, ..._n5
RST_SEGMENTATION_N=1, 3, 5
```

若要同时生成 initial 和 final BTC，把 `RST_SKIP_INITIAL_BTC=1` 改成：

```bash
RST_SKIP_INITIAL_BTC=0
```

## 5. 主控脚本内部每一步做了什么

主控脚本 `scripts/run_manuscript_single_particle_segmentation.py` 的执行顺序在 `main()` 中：

```text
ensure_dirs()
build_segmented_case_inputs()
copy_context()
calibrate_case()
generate_phreeqc_input()
run_phreeqc()
fit_reference_curve()
run_rtm()
write_final_dfn_from_delta()
run_btc(initial)  可选
run_btc(final)
write_summary()
write_validation()
plot_figures()
write_readme()
```

### 5.1 建立输出目录

每个 run root 中会建立：

```text
copied_original_inputs/   原始 DFN 输入备份
new_inputs/               脚本生成的 domain/simulation/file_names/final geometry
precheck/                 precheck 日志
phreeqc/                  PHREEQC 输入、输出、拟合曲线
pt_cases/                 reactive PT-RTM 输出
btc_cases/                pure-transport BTC 输出
figures/                  本 run 的图
validation/               Vref、Aref、拟合参数等校验报告
scripts_snapshot/         脚本和核心 C++ 文件快照
summary.csv               单 case 汇总
README.md                 本 run 参数说明
```

### 5.2 DFN 分割

原始 DFN3 文件为：

```text
Input/DFN_files/song_selected_10cm/p16_a2p5/p16_a2p5_raw_filemode.txt
```

当 `RST_SEGMENTATION_N > 1` 时，脚本函数 `segment_dfn()` 会把每条裂隙等分成 `n` 段，并写入：

```text
Input/DFN_files/manuscript_generated/<RUN_TAG>/seg_n<n>/p16_a2p5_raw_filemode_seg_n<n>.txt
```

该步骤只改变网格分段，不改变总长度和 aperture 值。`n=1` 时直接使用原始 DFN。

### 5.3 precheck：计算流量、粒子体积和平均 aperture

脚本函数：`calibrate_case()`。

固定压差模式由：

```bash
RST_PRESSURE_DROP_PA=1500
```

控制。脚本会把压差换算为 hydraulic head drop：

```text
head_drop = pressure_drop_pa / (rho_water * g)
```

`1500 Pa` 对应：

```text
head_drop = 1500 / (1000 * 9.81) = 0.1529051988 m
```

precheck 会写一个 `simulation_mode=1` 的 simulation 文件，例如：

```text
Input/Simulation_files/<RUN_TAG>_p16_a2p5_precheck_sim.txt
```

并用 file list 调用 C++：

```bash
Code/Release/ReactiveTransportPart <RUN_ROOT>/new_inputs/file_names/p16_a2p5_precheck.txt
```

precheck 输出会先出现在仓库公共输出区：

```text
Output/initial_transport_diagnostics.txt
```

主脚本随后读取它，并把日志保存在：

```text
<RUN_ROOT>/precheck/p16_a2p5/fixed_pressure_precheck.log
```

关键诊断量包括：

```text
inlet_flux_total                 Q_in, m3/s
particle_volume                  单个粒子代表体积
length_weighted_mean_velocity    长度加权平均速度
estimated_domain_crossing_time   估计穿越时间
```

以 `n=2` 为例：

```text
Q_in = 3.853617907025e-08 m3/s
V_total = Q_in * t_injection = 3.853617907025e-01 m3
particle_volume = 3.853621760646e-07 m3
```

### 5.4 生成注入体积和 PHREEQC 参考面积

当前 manuscript 模式为：

```bash
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv
```

因此：

```text
V_ref = V_total = Q_in * t_injection
A_ref = V_ref * 2 / b_mean_initial
```

其中 `b_mean_initial` 是初始 DFN aperture 的长度加权平均值：

```text
b_mean_initial = sum(length_i * aperture_i) / sum(length_i)
```

`n=2` 的校验报告中：

```text
V_ref = 3.853617907025e-01 m3
b_mean_initial = 1.204748937229e-05 m
A_ref = 6.397379218093e+04 m2
A_ref / V_ref = 1.660096919944e+05 1/m
PHREEQC water = V_ref * 1000 = 3.853617907025e+02 kg
```

对应文件：

```text
<RUN_ROOT>/validation/validation_report.md
<RUN_ROOT>/validation/validation_report.json
<RUN_ROOT>/summary.csv
```

### 5.5 生成 PHREEQC 输入文件

脚本函数：`generate_phreeqc_input()`。

输出位置：

```text
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.pqi
```

PHREEQC 输入中主要包含：

```text
SOLUTION 1
    units mmol/kgw
    Ca   25
    S(6) 25
    -water V_ref*1000

RATES Gypsum
    rate = -kp * A * (SR("Gypsum") - 1)^n

KINETICS 1
    -parms A_ref 1e-7 2

USER_PUNCH
    输出 Time_s, SI_Gypsum, SR_Gypsum, V_Precip_cm3, DV_ref_m3
```

这里 `DV_ref_m3` 的符号约定是：

```text
负值 = 沉淀导致孔隙/裂隙体积减小
正值 = 溶解导致孔隙/裂隙体积增加
```

### 5.6 运行 PHREEQC

脚本函数：`run_phreeqc()`。

手动命令形式为：

```bash
/usr/local/bin/phreeqc \
  <RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.pqi \
  <RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.pqo \
  /home/zhouw/Documents/Codes/phreeqc-3.8.6-17100/database/phreeqc.dat
```

PHREEQC 输出：

```text
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.pqo
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.sel
<RUN_ROOT>/phreeqc/p16_a2p5/phreeqc_run.log
```

### 5.7 拟合反应体积函数 F_ref(t)

脚本函数：`fit_reference_curve()`。

它读取：

```text
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.sel
```

把 PHREEQC 的累计体积变化拟合为双指数函数：

```text
F_ref(t) = A1 * (1 - exp(-k1*t)) + A2 * (1 - exp(-k2*t))
```

沉淀算例中 `A1` 和 `A2` 为负值。

拟合结果写入：

```text
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5_fit_coefficients.json
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5_fit_curve.csv
```

以 `n=2` 为例：

```text
A1 = -1.781227551214e-04 m3
k1 =  1.762867407449e-03 s-1
A2 = -1.036361233161e-04 m3
k2 =  1.854168953959e-04 s-1
```

## 6. PT-RTM 反应输运计算

脚本函数：`run_rtm()`。

C++ 不在线调用 PHREEQC。它只接收拟合参数和 `V_ref`，运行模式为：

```bash
RST_CHEM_MODE=custom_delta_v
```

核心环境变量：

```bash
RST_DELTA_V_A1=<fit A1>
RST_DELTA_V_K1=<fit k1>
RST_DELTA_V_A2=<fit A2>
RST_DELTA_V_K2=<fit k2>
RST_DELTA_V_L=0.0
RST_DELTA_V_VREF=<V_ref>
RST_FRACTURE_THICKNESS=1.0
RST_USE_VP_WIDTH_CORRECTION=0
RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0
```

PT 中每个粒子的体积增量为：

```text
dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)
```

其中 `V_particle` 是该粒子代表的注入水体积。所有粒子的 `dV_particle` 按所在 segment 累积，然后换算为 aperture 变化：

```text
delta_b = delta_V / (segment_length * thickness * 2)
```

手动运行命令形式：

```bash
RST_CHEM_MODE=custom_delta_v \
RST_DELTA_V_A1=-1.781227551214e-04 \
RST_DELTA_V_K1=1.762867407449e-03 \
RST_DELTA_V_A2=-1.036361233161e-04 \
RST_DELTA_V_K2=1.854168953959e-04 \
RST_DELTA_V_L=0.0 \
RST_DELTA_V_VREF=3.853617907025e-01 \
RST_FRACTURE_THICKNESS=1.0 \
RST_USE_VP_WIDTH_CORRECTION=0 \
RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0 \
RST_STORE_ARRIVAL_TIMES=0 \
Code/Release/ReactiveTransportPart \
  Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n2/new_inputs/file_names/p16_a2p5_rtm.txt
```

主脚本运行后会把公共输出区中的文件复制到：

```text
<RUN_ROOT>/pt_cases/p16_a2p5/raw_output/
```

关键输出：

```text
DFN_init.txt                  初始 backbone DFN
DFN.txt                       最终 DFN
DFN_aperture_delta.txt         最终 aperture 与初始 aperture 差值
DFN_step*.txt                  中间几何快照
mineral_volume_timeseries.csv  矿物体积时间序列
initial_transport_diagnostics.txt
```

RTM 日志：

```text
<RUN_ROOT>/pt_cases/p16_a2p5/run.log
```

## 7. 生成最终几何输入

脚本函数：`write_final_dfn_from_delta()`。

它读取：

```text
<RUN_ROOT>/pt_cases/p16_a2p5/raw_output/DFN_aperture_delta.txt
```

并把最终 aperture 写成新的 DFN 输入文件：

```text
Input/DFN_files/<RUN_TAG>_p16_a2p5_final_geometry.txt
<RUN_ROOT>/new_inputs/DFN_files/<RUN_TAG>_p16_a2p5_final_geometry.txt
```

该文件随后用于 final BTC。

## 8. BTC 计算

BTC 是 pure transport，不再更新 aperture，也不再有反应体积变化。脚本函数：`run_btc()`。

### 8.1 BTC 的 simulation 设置

BTC simulation 文件仍是 `simulation_mode=2`，但使用：

```text
t_injection = 0
RST_DELTA_V_A1 = 0
RST_DELTA_V_K1 = 0
RST_DELTA_V_A2 = 0
RST_DELTA_V_K2 = 0
RST_DELTA_V_L  = 0
```

这表示所有粒子在 `t=0` pulse injection，用于计算到达时间 CDF/PDF。

常用 BTC 参数：

```text
RST_BTC_NB_PART       100000 或 1000000
RST_BTC_T_MAX         1e7
RST_BTC_REACTION_DT   5000 或仅作为几何输出步长使用
RST_BTC_NT            250 或 500
```

### 8.2 initial BTC

initial BTC 使用原始/分割后的初始 DFN：

```text
Input/DFN_files/manuscript_generated/<RUN_TAG>/seg_n<n>/p16_a2p5_raw_filemode_seg_n<n>.txt
```

输出位置：

```text
<RUN_ROOT>/btc_cases/p16_a2p5/initial/raw_output/cdf.txt
<RUN_ROOT>/btc_cases/p16_a2p5/initial/raw_output/pdf.txt
```

如果运行时设置了 `RST_SKIP_INITIAL_BTC=1`，则不会生成 initial BTC。

### 8.3 final BTC

final BTC 使用 RTM 后写出的最终几何：

```text
<RUN_ROOT>/new_inputs/DFN_files/<RUN_TAG>_p16_a2p5_final_geometry.txt
```

输出位置：

```text
<RUN_ROOT>/btc_cases/p16_a2p5/final/raw_output/cdf.txt
<RUN_ROOT>/btc_cases/p16_a2p5/final/raw_output/pdf.txt
```

### 8.4 对已有 run 重新计算 BTC

如果 RTM 已经完成，只想重算 BTC，用：

```bash
RST_BTC_CASES=p16_a2p5 \
RST_BTC_LABELS=final \
RST_BTC_NB_PART=100000 \
RST_BTC_T_TOTAL=1e7 \
RST_BTC_NT=250 \
RST_BTC_REACTION_DT=1e7 \
python3 scripts/rerun_existing_btc_cases.py \
  Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n2
```

若要 initial 和 final 都重算：

```bash
RST_BTC_LABELS=initial,final
```

## 9. 汇总分割数敏感性结果和作图

汇总目录中必须有：

```text
run_index.csv
```

格式：

```csv
segmentation_n,run_tag,run_folder
1,Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n1,/abs/path/to/..._n1
2,Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n2,/abs/path/to/..._n2
3,Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n3,/abs/path/to/..._n3
4,Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt100s,/abs/path/to/..._rdt100s
5,Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n5,/abs/path/to/..._n5
```

生成分割数敏感性图和指标：

```bash
RST_DFN3_SEG_GROUP_DIR='Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607 （网格分割敏感性测试）' \
python3 scripts/plot_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py
```

输出：

```text
<GROUP_DIR>/dfn3_segmentation_number_sensitivity_metrics.csv
<GROUP_DIR>/figures/dfn3_segmentation_number_final_btc_cdf_pdf.png
<GROUP_DIR>/figures/dfn3_segmentation_number_sensitivity_metrics.png
<GROUP_DIR>/figures/dfn3_segmentation_number_aperture_reduction_maps.png
```

生成论文 2x3 综合敏感性 BTC 图：

```bash
python3 scripts/plot_manuscript2_sensitivity_btc_2x3.py
```

输出：

```text
local_publish_artifacts/Figure/fig_sensitivity_btc_pdf_cdf_2x3.png
local_publish_artifacts/Figure/fig_sensitivity_btc_pdf_cdf_2x3.pdf
```

## 10. 手工检查清单

每个 run 完成后，至少检查这些文件：

```text
<RUN_ROOT>/README.md
<RUN_ROOT>/summary.csv
<RUN_ROOT>/validation/validation_report.md
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.pqi
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5.sel
<RUN_ROOT>/phreeqc/p16_a2p5/p16_a2p5_fit_coefficients.json
<RUN_ROOT>/pt_cases/p16_a2p5/raw_output/DFN_aperture_delta.txt
<RUN_ROOT>/pt_cases/p16_a2p5/raw_output/mineral_volume_timeseries.csv
<RUN_ROOT>/btc_cases/p16_a2p5/final/raw_output/cdf.txt
<RUN_ROOT>/btc_cases/p16_a2p5/final/raw_output/pdf.txt
```

关键数值应满足：

```text
V_ref = Q_in * t_injection
sum(V_particle) 约等于 V_ref
A_ref / V_ref = 2 / b_mean_initial
fit_r2 接近 1
沉淀算例 A1, A2 为负
DFN_aperture_delta.txt 中 delta_b 多数为负或零
final BTC 的 cdf.txt/pdf.txt 非空
```

## 11. 常见问题

### 11.1 汇总目录没有 pt_cases/phreeqc/btc_cases

这是正常的。带中文括号的 `（网格分割敏感性测试）` 目录是 group 目录，只存放汇总图、指标和日志。单个 run 的完整输出在 `run_index.csv` 指向的各 run folder。

### 11.2 找不到 n=4 的分割数 run

这批 Manuscript2 分割数敏感性中，`n=4` 复用：

```text
Output/Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt100s
```

这是基准 run，不需要重复计算。

### 11.3 PHREEQC 改了但 RTM 没变

RTM 只读取拟合后的环境变量：

```text
RST_DELTA_V_A1, RST_DELTA_V_K1, RST_DELTA_V_A2, RST_DELTA_V_K2, RST_DELTA_V_VREF
```

如果手工改了 `.pqi` 或 `.sel`，必须重新拟合 `p16_a2p5_fit_coefficients.json`，并用新的参数运行 RTM。

### 11.4 BTC 里不应再有反应

BTC 环境变量中所有 `RST_DELTA_V_*` 系数应为 `0`，且 `t_injection=0`。这时输出的 `cdf.txt` 和 `pdf.txt` 是 pure-transport pulse BTC。

### 11.5 大粒子数内存过高

对 `np=1e6` 以上的 RTM，建议保留这些开关：

```bash
RST_RECORD_PARTICLE_POSITIONS=0
RST_RECORD_INITIAL_PARTICLE_POSITIONS=0
RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0
RST_RECORD_PARTICLE_HISTORIES=0
RST_USE_PROJECTION_CACHE=0
RST_RECORD_SEGMENT_TIMES=0
RST_RTM_STORE_ARRIVAL_TIMES=0
RST_ACTIVE_ONLY_PARTICLES=1
RST_ACTIVE_PARTICLE_COMPACT_INTERVAL=100
```

## 12. 最短复现路线

如果只是复现已有 `Manuscript2` 分割数敏感性图：

```bash
cd /home/zhouw/Documents/Codes/ReactiveSoluteTransport

RST_DFN3_SEG_GROUP_DIR='Output/Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607 （网格分割敏感性测试）' \
python3 scripts/plot_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py
```

如果要重新跑一个单独 `n=2`：

```bash
RST_RUN_TAG=Manuscript2_dfn3_segmentation_number_sensitivity_ca25_dp1500_np1e6_rdt100_20260607_n2_rerun \
RST_CASES=p16_a2p5 \
RST_PRESSURE_DROP_PA=1500 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=25 \
RST_S6_MMOL_PER_KGW=25 \
RST_NB_PART=1000000 \
RST_BTC_NB_PART=100000 \
RST_REACTION_DT=100 \
RST_SEGMENTATION_N=2 \
RST_SKIP_INITIAL_BTC=1 \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_RECORD_PARTICLE_POSITIONS=0 \
RST_RECORD_INITIAL_PARTICLE_POSITIONS=0 \
RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0 \
RST_RECORD_PARTICLE_HISTORIES=0 \
RST_USE_PROJECTION_CACHE=0 \
RST_RECORD_SEGMENT_TIMES=0 \
RST_RTM_STORE_ARRIVAL_TIMES=0 \
RST_ACTIVE_ONLY_PARTICLES=1 \
RST_ACTIVE_PARTICLE_COMPACT_INTERVAL=100 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

