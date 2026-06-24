# DFN + PHREEQC 模拟设置提示词模板

这个文件用于以后向 Codex 复现当前 ReactiveSoluteTransport 工作流时直接复制使用。建议每次新模拟都从下面的提示词开始，把方括号中的内容替换成具体 case 参数。

## 推荐提示词

```text
请按照当前 ReactiveSoluteTransport 的 DFN + offline PHREEQC 工作流，为我设置并检查一次新的模拟。请先读取 README.md、README_CN.md、TECHNICAL_REPORT_CN.md，以及相关脚本，不要假设旧记忆是最新的。

我的模拟目标是：
- 研究对象：[gypsum precipitation / gypsum dissolution / calcite-gypsum co-scaling / 其他]
- DFN case：[p9_a1p5 / p12_a2p0 / p16_a2p5 / 自定义 DFN 路径]
- 主要敏感性参数：[particle number / reaction_dt / segmentation_n / pressure drop / Ca-SO4 concentration / 其他]
- 我是否需要运行模拟：[只生成输入并检查 / 运行完整 RTM / 运行 RTM + initial/final BTC]

请使用当前 manuscript 主工作流：
- 主脚本：scripts/run_manuscript_single_particle_segmentation.py
- PHREEQC reference mode：total_initial_aoverv，除非我明确要求 single_particle
- PHREEQC 水体积：V_ref = Q_in * t_injection
- PHREEQC 反应面积：A_ref = V_ref * 2 / b_mean_initial
- PT 中粒子缩放：dV_particle = [F_ref(t_end)-F_ref(t_start)] * V_particle/V_ref
- Segment aperture 更新：db = dV_segment / (segment_length * thickness * 2)
- 默认关闭 RST_USE_VP_WIDTH_CORRECTION 和 RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR

请帮我设置以下参数：
- RST_RUN_TAG：[清晰、可追踪的 run name]
- RST_CASES：[例如 p16_a2p5]
- RST_PRESSURE_DROP_PA：[例如 100]
- RST_T_INJECTION：[例如 1e7]
- RST_T_TOTAL：[例如 1e7]
- RST_CA_MMOL_PER_KGW：[例如 50]
- RST_S6_MMOL_PER_KGW：[例如 50]
- RST_NB_PART：[例如 1000000]
- RST_REACTION_DT：[例如 100]
- RST_SEGMENTATION_N：[例如 4]
- RST_BTC_NB_PART：[例如 100000]
- RST_BTC_T_MAX：[例如 1e7]
- RST_BTC_REACTION_DT：[例如 5000]

请按以下顺序工作：
1. 检查当前 git 状态，明确哪些改动是运行输出，哪些是核心代码或脚本改动。不要误提交 Output、Benchmark、local_publish_artifacts、图片或大量生成的 Input 文件。
2. 检查主脚本中这些环境变量是否仍被支持，并指出默认值。
3. 说明本次参数选择的物理含义，特别是 Q_in、V_ref、A_ref、V_particle、reaction_dt、segmentation_n、nb_part。
4. 如果需要运行，先给出将要执行的命令；如果命令会产生大量输出文件，请提醒我。
5. 运行前确认 PHREEQC 路径、C++ executable 路径、输入 DFN 路径是否存在。
6. 执行 precheck 后，读取 summary 或 validation，确认 Q_in、V_ref、A_ref/V_ref、V_particle/V_ref 是否合理。
7. 如果运行完整 RTM，确认 reactive PT 输出、最终 DFN、initial/final BTC 是否生成。
8. 最后总结：
   - 使用了哪个 run folder；
   - 关键参数表；
   - PHREEQC reference system；
   - 粒子缩放关系；
   - aperture 更新公式；
   - 生成了哪些核心输出；
   - 哪些结果文件适合画图；
   - 是否有失败、缺失依赖或需要我确认的地方。

请不要自动删除或回滚我已有的文件。除非我明确要求，不要提交 git，也不要上传 GitHub。若需要写 README 或说明文档，只改文档文件，不要把运行输出加入提交。
```

## 常用参数组合

### 单个 DFN baseline

```bash
RST_RUN_TAG=Manuscript2_baseline_ca50_dp100_rdt100_n4_np1e6 \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_CASES=p16_a2p5 \
RST_PRESSURE_DROP_PA=100 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=50 \
RST_S6_MMOL_PER_KGW=50 \
RST_NB_PART=1000000 \
RST_REACTION_DT=100 \
RST_SEGMENTATION_N=4 \
RST_BTC_NB_PART=100000 \
RST_BTC_T_MAX=1e7 \
RST_BTC_REACTION_DT=5000 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

### 粒子数敏感性

```text
固定：
- DFN case
- pressure drop
- t_injection / t_total
- chemistry concentration
- reaction_dt
- segmentation_n

变化：
- RST_NB_PART = 1e4, 1e5, 1e6, 5e6, ...
```

### reaction_dt 敏感性

```text
固定：
- DFN case
- pressure drop
- t_injection / t_total
- chemistry concentration
- nb_part
- segmentation_n

变化：
- RST_REACTION_DT = 100, 500, 1000, 2000, ...
```

### segmentation 敏感性

```text
固定：
- DFN case
- pressure drop
- t_injection / t_total
- chemistry concentration
- nb_part
- reaction_dt

变化：
- RST_SEGMENTATION_N = 1, 2, 3, 4, 5, ...
```

## 运行后必须检查的量

每次完整模拟后，至少检查：

- `summary.csv`
- `validation/validation_report.md`
- `phreeqc/` 中的 PHREEQC 输入、输出和 fitted curve
- `pt_cases/<case>/reactive/raw_output/DFN.txt`
- `pt_cases/<case>/reactive/raw_output/DFN_aperture_delta.txt`
- `btc_cases/<case>/initial/raw_output/cdf.txt`
- `btc_cases/<case>/final/raw_output/cdf.txt`

重点确认：

```text
V_ref = Q_in * t_injection
A_ref / V_ref = 2 / b_mean_initial
dV_particle = dF_ref * V_particle / V_ref
db = dV_segment / (segment_length * thickness * 2)
```

## 给 Codex 的注意事项

- 当前主解释是 offline PHREEQC reference curve + particle volume scaling，不是每个 particle 在线调用 PHREEQC。
- `A_ref/V_ref = 2/b_mean_initial` 只定义 PHREEQC 参考体系，不是在每个局部 segment 上动态重算 PHREEQC 面积。
- `reaction_dt` 是 chemistry/geometry operator-splitting 间隔，不是粒子 transport 的唯一时间尺度。
- `nb_part` 改变的是粒子采样和每个粒子的代表水体积；在 total_initial_aoverv 模式下不应改变 PHREEQC 参考曲线本身。
- 不要把 `Output/`、`Benchmark/`、`local_publish_artifacts/`、图片、PDF、编译产物作为核心代码提交。

