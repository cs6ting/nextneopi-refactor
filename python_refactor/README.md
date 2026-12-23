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
- Linux 上 95 项发布测试全部通过。普通 gzip 和 BGZF 两组双端合成小样分别在两个版本运行，解压后的修剪结果和质控报告逐项相同。
- **完整病例的结果一致性和耗时还需同输入实测。** 本次运行了独立模块，整例只生成计划。

[启动脚本](tools/pavilion_run.py) · [两版参数](src/nextneopi/release_profiles.py) · [调度差异测试](tests/test_release_profiles.py) · [修剪结果对照测试](tests/test_trim_bgzf.py)

## DNA 重复标记和排序

两个版本都自动选用同一条路径。输入为按名称分组的 BAM、文件至少 64 MiB、任务内存至少 32 GiB、线程数大于 1 且选择 Python 坐标排序时，可启用以下两项优化。

- C++17 和 HTSlib 扫描重复候选，保留原有同分处理顺序。遇到多个读组、缺少编译器或 Numba 等情况时，沿用 Python 标记。
- 先在内存里压缩排序分区，超出缓存上限的部分写入临时目录。64 GiB 配置下压缩缓存上限为 12 GiB。缺少系统 Zstandard 动态库时，沿用原有排序存储方式。两项优化可独立回退。

同一病例的正常 DNA 和肿瘤 DNA 分别与更新前的发布版比对。重复标记、BAM 和 BAI 均一致，含标签和索引的单模块分别提速 2.14 倍和 2.09 倍。两边都使用 4 线程、64 GiB 配置和同一内存文件系统，主进程峰值内存由约 5 GiB 增至约 10 GiB，临时文件空间另计。未据此推算整例耗时。

[标记逻辑](src/nextneopi/native_duplicates.py) · [排序缓存](src/nextneopi/packed_spill.py) · [回归测试](tests/test_packed_duplicates.py)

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
