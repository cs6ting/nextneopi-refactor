# nextNEOpi Python 0.2.0

**单线程版本和多线程版本共用同一套分析代码，执行同样的 67 项任务。** 给定相同的输入、参考库和配置，两个版本采用相同的算法、过滤条件和准确性验收标准。切换版本只调整 CPU 并发和资源预留。

| 对比项 | 单线程版本 | 多线程版本 |
|---|---|---|
| 启动参数 | `--profile single-thread` | `--profile multi-thread` |
| 主流程同时运行的任务 | 一次 1 项 | 最多 4 项，受可用 CPU 和任务依赖限制 |
| HLA RNA 比对进程 | 6 | 7 |
| Strelka 分片进程 | 12 | 20 |
| Strelka 调度预留 | 16 个逻辑 CPU | 20 个逻辑 CPU |
| 双端读段修剪 | 按输入格式选择，8 线程 | 同左 |
| MiXCR 读段处理进程 | 正常 DNA 90、肿瘤 DNA 90、肿瘤 RNA 86 | 同左 |
| 适用场景 | 按顺序排查每一步 | 服务器资源充足时并行执行 |

**“单线程”指主流程的调度线程。** 例如三路数据都已准备好时，单线程版本依次修剪三路数据，多线程版本可以同时修剪三路。每一路修剪都能用 8 个线程。需要上游结果的任务仍会等待，Arriba 和 MiXCR 也会错开执行。

## 两个版本的结果核对到哪一步

- 服务器用同一份配置和输入清单分别生成两份计划。67 项任务的依赖关系、算法参数和 234 个计划输出路径逐项对应。两个版本各用独立的输出目录。
- Linux 上 120 项发布测试全部通过。普通 gzip 和 BGZF 两组双端合成小样分别在两个版本运行，解压后的修剪结果和质控报告逐项相同。
- **完整病例的结果一致性和耗时还需同输入实测。** 本次运行了独立模块，整例只生成计划。

[启动脚本](tools/pavilion_run.py) · [两版参数](src/nextneopi/release_profiles.py) · [调度差异测试](tests/test_release_profiles.py) · [修剪结果对照测试](tests/test_trim_bgzf.py)

## DNA 重复标记和排序

两个版本都自动选用同一条路径。输入为按名称分组的 BAM、文件至少 64 MiB、任务内存至少 32 GiB、线程数大于 1 且选择 Python 坐标排序时，可启用以下两项优化。

- C++17 和 HTSlib 扫描重复候选，保留原有同分处理顺序。遇到多个读组、缺少编译器或 Numba 等情况时，沿用 Python 标记。
- 先在内存里压缩排序分区，超出缓存上限的部分写入临时目录。64 GiB 配置下压缩缓存上限为 12 GiB。缺少系统 Zstandard 动态库时，沿用原有排序存储方式。两项优化可独立回退。

同一病例的正常 DNA 和肿瘤 DNA 分别与更新前的发布版比对。重复标记、BAM 和 BAI 均一致，含标签和索引的单模块分别提速 2.14 倍和 2.09 倍。两边都使用 4 线程、64 GiB 配置和同一内存文件系统，主进程峰值内存由约 5 GiB 增至约 10 GiB，临时文件空间另计。未据此推算整例耗时。

[标记逻辑](src/nextneopi/native_duplicates.py) · [排序缓存](src/nextneopi/packed_spill.py) · [回归测试](tests/test_packed_duplicates.py)

## STAR 表达和嵌合比对

两个调度模式自动使用同一套种子窗口优化。在已有的 Numba 路径上批量计算锚点的位置，复用同一读段的投影结果，提前排除两端都无法进入活动窗口的重复命中。保留原来的种子顺序、溢出规则和无 Numba 时的标量实现。

| 同输入全量单模块 | 更新前 | 更新后 | 加速比 |
|---|---:|---:|---:|
| STAR 表达 | 44 分 54.77 秒 | 32 分 26.50 秒 | 1.38× |
| STAR 嵌合 | 42 分 26.92 秒 | 29 分 54.70 秒 | 1.42× |

同一病例的两路各用 16 个工作进程，使用相同的内存文件系统。与优化前的重构版逐项对照，BAM、表达分支的 BAI 和两路剪接表均逐字节一致。两路各 28 个非计时汇总字段一致。嵌合的末次进度快照距结束 53 秒，未满 60 秒写入间隔，因此进度行的严格比较有差异。最终报告均覆盖全部输入，完成标识完整。表中时间含排序或合并，不能与使用其他存储条件的历史耗时直接比较。

[种子窗口](src/nextneopi/_star_seed_window.py) · [比对逻辑](src/nextneopi/star_alignment.py) · [回归测试](tests/test_star_seed_window.py)

## PairHMM 可选 GPU 加速

两种调度模式默认都用 CPU。需要加速时，在原有配置的 `options` 中添加对应项。每一项都能独立启用，与后续的 `nvscore_device` 互不影响。

```yaml
options:
  germline_pairhmm_device: cuda-fp32
  mutect_pairhmm_device: cuda-fp32
```

在运行分片的 Python 3.11 环境中安装 [NVRTC 依赖](requirements-pairhmm-cuda.txt)，确保 Numba 和 NVIDIA 驱动可用。启动时把这个解释器传给 `--remote-python`。检查计划的 `release.tasks.germline` 和 `release.tasks.mutect2` 是否出现所选参数。回到 CPU 时移除对应项或设为 `cpu`。

GPU 仅计算批量的单精度前向递推。小窗口、超过 160 个碱基的读段等仍走 CPU，极小概率沿用 CPU 双精度复算。显式启用后，GPU 编译或计算错误将中止任务。检查调用量时，可将运行端的 `NEXTNEOPI_PAIRHMM_TRACE` 设为独立可写目录，查看各分片的 `gpu_batches` 和 `gpu_pairs`。

| 同一病例的 40 个分片 | CPU | RTX 4090 与 CPU 协作 | 加速比 |
|---|---:|---:|---:|
| Germline 原始调用，不含 NVScore | 25 分 57.08 秒 | 15 分 01.79 秒 | 1.73× |
| Mutect2 整模块，含合并和过滤 | 25 分 37.45 秒 | 18 分 36.49 秒 | 1.38× |

每项固定 12 个分片进程，复用相同的已校准 BAM。Germline 的 80 个文件和 Mutect2 的 132 个非归档文件逐字节一致。Mutect2 的 41 个压缩包封装字节不同，包内 121 个成员的名称、顺序和内容一致。两项并行计时，单次结果无法推算整例时长。

[批量选择](src/nextneopi/pair_hmm_batch.py) · [GPU 内核](src/nextneopi/pair_hmm_kernel.py) · [回归测试](tests/test_pair_hmm_batch.py)

## Germline 可选 GPU 评分

默认保持 CPU。两种调度模式都可以在原配置的 `options` 中设置 `nvscore_device: cuda-fp32`，只影响 Germline。无需切换运行模式。设备不可用时可移除该键或设为 `cpu`。

1. 保留现有 CPU PyTorch 评分环境，另在评分环境安装 [NVIDIA 依赖](requirements-nvscore-cuda.txt)。实测使用 RTX 4090、CUDA 12.2 和 cuDNN 8.9.4。使用容器时，在 `prefixes.nvscore` 的 `exec` 命令中加入 `--nv`，让容器内 Python 能找到三个发行包和元数据，并将其库目录加入动态库搜索路径。
2. 先生成计划，确认 `release.tasks.germline` 同时包含 `nvscore_device=cuda-fp32` 和 `nvscore_reuse_model=true`。两个工作进程各加载一次模型，每个进程使用 16 个 CPU 线程，批大小为 128。四层卷积及池化交给 GPU，CPU 保留其余计算并复算靠近舍入边界的记录。
3. 检查评分工作进程的 `tools.log` 有 `NVScore FP32 convolution enabled`。库或设备初始化不可用时会警告并转用 CPU，不能将回退运行计作 GPU 结果。开始计算后出现 GPU 异常会中止。

一个病例的全量 Germline 从已校准的 BAM 到过滤后 VCF，两组使用同一份预先就绪的输入和相同 CPU 资源。对照用时 **37 分 17 秒**，GPU 加模型复用用时 **30 分 31 秒**，整模块提速 **1.22 倍**。40 份原始分片、40 份评分分片、合并和过滤结果及对应索引共 164 个文件逐字节一致。两次运行中，相同的上游 CPU 阶段耗时相差约 111 秒。单独从相同的原始分片开始计时，评分至过滤从 13 分 05 秒降至 7 分 45 秒，包含模型复用收益。该结论限于本次样本和环境，新的样本或硬件仍需逐文件核对。

[评分入口](src/nextneopi/nvscore.py) · [GPU 实现](src/nextneopi/nvscore_gpu.py) · [回归测试](tests/test_nvscore_resident.py)

## 只读验收工作台

工作台提供任务查询、验收结果、依赖关系、复测计时和 CSV 导出。旧验收页面已移除。服务与运行分析的接口分离，数据由项目工作区独立提供。参见[部署、验证和更新](tools/current_workbench/README.md)。

## 环境与适用范围

- Python 3.11，Linux 计算节点，项目依赖见 [pyproject.toml](pyproject.toml) 和 [uv.lock](uv.lock)。运行端需要兼容的 Rust、C++17 编译器和数值库。BGZF 修剪需要 libdeflate 开发文件。Sequenza 在处理器支持 AVX-512F 且编译成功时启用矢量内核。
- 两个版本都适用于一个配对 WES 病例，`sureSelectV6`，标准 RNA，每路一对 FASTQ。配置基础值为 `threads=16`、`memory=64`、`scatter=40`。按 96 个逻辑 CPU 的环境核对计划。较小机器需要先评估进程和内存预算。
- 配置文件需在运行端提供参考库位置、模型、工具前缀和各模块所需资源。病例清单字段为 `sampleName,reads1,reads2,sampleType,HLAfile,sex`。发布包不提供真实数据、环境配置、授权文件、模型权重或本地工作台验收档案。
- 两端都符合标准 BGZF 文件头且无需自动 poly-G 修剪时，两版都采用 BGZF 实现，要求每条记录 4 行，读长 1–512。普通 gzip、两端格式不同或需要自动 poly-G 修剪时，两版都采用通用实现。
- 历史配置中的全局 `mixcr_read_workers=16` 会被逐路设置取代。两版均使用 Python MiXCR、自研 DNA 校验和相同预设，关闭实验性 CUDA 分支。旧参数冲突、预置比对结果、缺失任务、来源指纹不符会阻止发布运行。

## 核验与运行

进入本文件所在目录，先核对锁定版本。以下命令只安装依赖并执行离线检查。

```bash
uv sync --locked --extra performance
.venv/bin/python -B tools/pavilion_run.py --expected-source current --check-only
.venv/bin/python -B -m unittest discover -s tests -v
```

下例使用已配置的 SSH 别名及运行端绝对路径。先设定 `SSH_HOST`、`REMOTE_PYTHON`、`REMOTE_RUSTC`、`CONFIG`、`MANIFEST` 和 `OUTPUT_ROOT`。每次更换版本、模式、配置或输入，应指定新的空输出目录。

```bash
set -eu
mode=single-thread  # 多线程版本改为 multi-thread
launcher=(.venv/bin/python -B tools/pavilion_run.py --expected-source current
          --host "$SSH_HOST" --remote-python "$REMOTE_PYTHON" --remote-rustc "$REMOTE_RUSTC")
workflow=(--profile "$mode" --config "$CONFIG" --manifest "$MANIFEST"
          --assay wes --capture-kit sureSelectV6 --rna-protocol standard
          --until report --output "$OUTPUT_ROOT/$mode")
"${launcher[@]}" -- "${workflow[@]}" --plan-only > "$mode.plan.json"
```

切换版本后重新生成计划。核对生成的计划包含 67 项、`release.profile` 与目标模式一致、输出目录正确。确认后在同一 Bash 会话执行以下命令才会开始计算。

```bash
"${launcher[@]}" -- "${workflow[@]}"
```

执行记录位于输出目录的 `results/pipeline_info/native-execution.json`。核对源码、配置、清单及模式时请查看 `identity`。两个版本的检查点不可混用。

旧脚本里的 `accuracy` 和 `accelerated` 分别映射到 `single-thread` 和 `multi-thread`，启动时会显示改名提示。新脚本请直接使用表中的名称。
