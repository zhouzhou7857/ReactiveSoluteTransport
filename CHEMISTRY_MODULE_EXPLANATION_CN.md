# Chemistry 模块说明

## 1. 文件位置与职责

当前 chemistry 主路径的核心实现位于：

- [Chemistry.h](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Chemistry/Chemistry.h)
- [Chemistry.cpp](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Chemistry/Chemistry.cpp)

与其直接耦合的输运实现位于：

- [Particle.h](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Transport/Particle.h)
- [Transport.cpp](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Transport/Transport.cpp)

运行时参数读取与 chemistry 配置位于：

- [Parameters.h](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Input_Output/Parameters.h)
- [Parameters.cpp](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Input_Output/Parameters.cpp)
- [PERFORM.cpp](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/PERFORM.cpp)

## 2. 当前模块的设计目标

当前 chemistry 模块不再把主路径建立在“粒子浓度一阶衰减再换算 aperture”上，而是采用 PHREEQC 标定的累计矿物体积律：

1. 给定参考累计矿物体积变化 `F_ref(t)`；
2. 用粒子的年龄区间 `t_start -> t_end` 计算本时间段的体积增量；
3. 用 `V_particle / Vref` 把参考体积变化缩放到当前粒子；
4. 可选再乘以几何相关修正因子；
5. 把矿物体积变化转换为 segment aperture 变化。

因此，当前模块更准确地说是：

```text
粒子年龄驱动的 F_ref(t) 累积律 + 粒子体积缩放 + aperture 几何反馈
```

## 3. 粒子中的 Chemistry 状态

在 [Particle.h](/home/zhouw/Documents/Codes/ReactiveSoluteTransport/Code/src/Transport/Particle.h) 中，每个粒子包含：

- `representative_volume`
- `particle_age`
- `reactive_concentration`

其中：

- `representative_volume` 是当前活跃路径使用的粒子代表流体体积；
- `particle_age` 是当前活跃路径使用的累计反应时间；
- `reactive_concentration` 是旧浓度衰减路径保留字段，当前主路径不使用。

粒子注入时会重置 `particle_age=0`，并通过入口通量计算 `representative_volume`。

## 4. 参考累计体积律

当前活跃函数为：

- `GetCumulativeMineralVolumeChange(double t_particle)`

该函数返回参考水体积 `Vref` 在反应年龄 `t` 下的累计矿物体积变化 `F_ref(t)`。

### 4.1 默认/Custom DeltaV 公式

默认和 `custom_delta_v` 模式使用：

```text
F_ref(t) = A1 * (1 - exp(-k1*t)) + A2 * (1 - exp(-k2*t)) + L*t
```

对应参数：

- `DELTA_V_FAST1_AMPLITUDE`
- `DELTA_V_FAST1_RATE`
- `DELTA_V_FAST2_AMPLITUDE`
- `DELTA_V_FAST2_RATE`
- `DELTA_V_SLOW_LINEAR_RATE`

当前 `scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py` 会把 PHREEQC 输出拟合为这类双指数曲线，并通过 `RST_DELTA_V_*` 环境变量传入 C++。

### 4.2 Rational Precipitation 公式

`RST_CHEM_MODE=rational_precipitation` 时使用：

```text
F_ref(t) = Pinf * [1 - w*(1 + a10*t)^(-1/9) - (1-w)*(1 + a2*t)^(-1)]
```

对应参数：

- `RATIONAL_PRECIP_PINF`
- `RATIONAL_PRECIP_WEIGHT`
- `RATIONAL_PRECIP_A10_RATE`
- `RATIONAL_PRECIP_A2_RATE`

`Pinf` 是带符号极限矿物体积变化。沉淀问题中通常 `Pinf < 0`。

### 4.3 符号约定

- `F_ref(t)` 或 `DeltaV > 0`：矿物溶解，void volume 增加，aperture 增大；
- `F_ref(t)` 或 `DeltaV < 0`：矿物沉淀，void volume 减少，aperture 减小。

## 5. 单粒子时间段增量

当前主路径不是直接使用 `F_ref(t_end)`，而是使用粒子年龄区间上的差值：

```text
DeltaV_particle[t_start,t_end] =
    (F_ref(t_end) - F_ref(t_start)) * scale
```

对应实现：

- `ComputeParticleSegmentMineralVolumeChange(...)`

这里：

- `t_start = particle_age`
- `t_end = particle_age + residence_time`

每次计算后，`AccumulateParticleMineralVolumeChange(...)` 会把粒子的 `particle_age` 更新到 `t_end`。这样同一个粒子沿路径移动时会沿着同一条累计反应曲线继续前进，而不是每个 segment 都从 `t=0` 重新反应。

## 6. 体积缩放

### 6.1 基本缩放

最基础的缩放是：

```text
scale = V_particle / Vref
```

对应实现：

- `ComputeParticleVolumeScalingFactor(...)`

这表示 PHREEQC 或拟合公式给出的是参考水体积 `Vref` 的累计反应结果，而当前数值粒子只代表其中一部分注入流体。

### 6.2 粒子代表体积

粒子不是固定携带常数体积，而是在注入时根据入口流动状态确定：

```text
V_particle = |u_inlet| * aperture_inlet * thickness * dt_particle
```

实现位于：

- `ComputeParticleRepresentativeVolumeAtInjection(...)`

其中 `dt_particle` 来自：

- `ParticleInjectionTimeShare(...)`

若 `t_injection>0` 且 `nb_part>1`，则：

```text
dt_particle = t_injection / (nb_part - 1)
```

若近似瞬时注入，则代码使用：

```text
dt_particle = reaction_dt / nb_part
```

### 6.3 可选修正项

当前代码支持两个可选修正项：

- effective diffusion-height factor
- Vp-width correction

它们通过 `PERFORM.cpp` 中的环境变量启用。当前主 benchmark 脚本默认关闭：

```text
RST_USE_VP_WIDTH_CORRECTION=0
RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0
```

## 7. 从矿物体积变化到 Aperture 变化

当前 aperture 更新通过体积守恒换算：

```text
delta_b = delta_V / (segment_length * thickness * 2)
```

对应实现：

- `ComputeApertureChangeFromMineralVolume(...)`

其中：

- `segment_length` 是当前 fracture segment 长度；
- `thickness` 是出平面厚度；
- `/2` 对应双侧壁面均匀沉淀或溶解。

随后：

- `ClampApertureToMinimumThreshold(...)` 防止负 aperture；
- 若正 aperture 低于 `MINIMUM_FRACTURE_APERTURE`，会被夹到最小阈值；
- 若 aperture 更新跨过零值，则 aperture 变为 0，并触发网络重建。

## 8. Transport 中的耦合位置

当前活跃逻辑位于 `Transport.cpp`：

1. `particle_displacement_step(...)`
   - 推进粒子；
   - 在粒子经过 segment 时调用 chemistry 增量累计。
2. `AccumulateParticleMineralVolumeChange(...)`
   - 根据粒子年龄、停留时间、代表体积和当前 aperture 计算该 segment 的 `DeltaV`；
   - 把结果累计到 `step_mineral_volume_change[mesh_index]`。
3. 每个 `reaction_dt` operator-splitting 步结束后：
   - 对每个 segment 调用 `ApplyAccumulatedGeometryChange(...)`；
   - 统一把该步累计 `DeltaV` 转成 aperture 变化。
4. 若 aperture 触零：
   - 重建网络；
   - 重新提取 backbone；
   - 重算流场；
   - 尝试把粒子重新映射到新网络中的连通位置。

这种做法避免在同一个时间步内一个粒子刚更新 aperture、另一个粒子立刻看到局部更新后的不一致状态。

## 9. 参数从哪里来

### 9.1 默认值

默认值定义在 `Chemistry.h` 中，包括：

- 双指数律参数；
- `DEFAULT_DELTA_V_REFERENCE_WATER_VOLUME`
- `DEFAULT_FRACTURE_OUT_OF_PLANE_THICKNESS`
- `DEFAULT_MINIMUM_FRACTURE_APERTURE`
- 旧浓度衰减参数。

### 9.2 Simulation Input

当前主路径从 simulation 文件读取：

- `reaction_dt`
- `Vref`
- `fracture_out_of_plane_thickness`
- `simulation_mode`

`Vref` 通过 `ConfigureMineralVolumeScaling(...)` 进入 chemistry 模块。thickness 通过 `ConfigureFractureOutOfPlaneThickness(...)` 进入体积-aperture 映射。

### 9.3 运行时环境变量

`PERFORM.cpp` 支持通过环境变量覆盖：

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
- `RST_DELTA_V_VREF`
- `RST_FRACTURE_THICKNESS`
- `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR`
- `RST_EFFECTIVE_DIFFUSION_COEFFICIENT`
- `RST_EFFECTIVE_DIFFUSION_TIME`
- `RST_USE_VP_WIDTH_CORRECTION`

## 10. 当前物理解释

当前 chemistry 模块应解释为：

> 每个粒子代表一份真实注入流体体积；该流体包在裂隙网络中随 `particle_age` 增长，沿参考 PHREEQC 累计体积曲线产生矿物体积变化；这些体积变化按 segment 累计后反馈到 aperture，并进一步改变流场。

它更接近：

- PHREEQC 标定的等效 reaction parcel 模型；
- 粒子年龄驱动的累计反应模型；
- 体积守恒驱动的几何演化模型。

它不是：

- 当前主路径上的显式多组分化学求解器；
- 当前主路径上的浓度衰减控制模型；
- 每个粒子单独运行 PHREEQC 的模型。

## 11. 输出与诊断

与 chemistry 直接相关的输出包括：

- `Output/DFN_aperture_delta.txt`
  - 每个 segment 相对初始状态的 aperture 变化；
- `Output/DFN_step*.txt`
  - 随 `output_interval` 记录的 DFN aperture 和 velocity 快照；
- `Output/mineral_volume_timeseries.csv`
  - `time_s`
  - `step_mineral_volume_change_m3`
  - `cumulative_mineral_volume_change_m3`
  - `precipitated_volume_m3`

当 `CHEMISTRY_DEBUG_LOGGING` 为 true 时，代码还会在标准输出打印粒子级和 segment 级的 chemistry/geometry 更新细节。

## 12. 保留但非主路径的旧功能

以下内容仍存在，但不是当前默认主路径：

- `UpdateReactiveConcentration()`
- `EvaluateReactiveStep()`
- `ComputeAperture()`
- `ComputeDeltaAperture()`
- 基于 `Nb/Nt` 的经验 aperture 更新
- chemistry input 文件驱动的旧工作流

阅读当前代码时，应优先以以下函数为主线：

- `GetCumulativeMineralVolumeChange()`
- `ComputeParticleVolumeScalingFactor()`
- `ComputeParticleSegmentMineralVolumeChange()`
- `AccumulateParticleMineralVolumeChange()`
- `ApplyAccumulatedGeometryChange()`
