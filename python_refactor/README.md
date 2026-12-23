# nextNEOpi Python 0.2.0

同一份源码提供两个运行模式。先选择模式，核对计划，再提交任务。Python 发布入口为 [tools/pavilion_run.py](tools/pavilion_run.py)，实际参数定义在 [release_profiles.py](src/nextneopi/release_profiles.py)。

| 设置 | `accuracy` 准确性核验 | `accelerated` 加速执行 |
|---|---|---|
| 适用范围 | 单例逐项对照 | 同一输入和任务图的并发执行 |
| 同时运行的顶层任务上限 | 1 | 4 |
| 双端修剪 | 通用 CPU 路径，8 线程 | BGZF 专用 CPU 路径，8 线程 |
| HLA RNA 比对 | 6 个工作进程 | 7 个工作进程 |
| Strelka 分片 | 12 个进程 | 20 个进程 |
| MiXCR 正常 DNA、肿瘤 DNA、肿瘤 RNA | 分别 90、90、86 个进程 | 分别 90、90、86 个进程 |
| Arriba 与 MiXCR | 串行执行 | 同组互斥，避免争用解释器 |

两种模式共用 MiXCR 的 DNA 修正、RNA 组装和导出逻辑，保留同一套 HLA 结果排序、Manta 图扫描、Sequenza 分块与 VEP 导表实现。两种模式都保留模块内部并行。加速模式的 4 个任务上限不代表 4 个 CPU 核。资源不足时调度器可能让大型任务单独运行。

## 环境与适用范围

- Python 3.11，Linux 计算节点，项目依赖见 [pyproject.toml](pyproject.toml) 和 [uv.lock](uv.lock)。运行端需要兼容的 Rust、C++17 编译器和数值库。加速修剪需要 libdeflate 开发文件。Sequenza 在处理器支持 AVX-512F 且编译成功时启用矢量内核。
- 发布模式对应一个配对 WES 病例，`sureSelectV6`，标准 RNA，每路一对 FASTQ。配置基础值为 `threads=16`、`memory=64`、`scatter=40`。按 96 个逻辑 CPU 的环境核对计划。较小机器需要先评估进程和内存预算。
- 配置文件需在运行端提供参考库位置、模型、工具前缀和各模块所需资源。病例清单字段为 `sampleName,reads1,reads2,sampleType,HLAfile,sex`。发布包不提供真实数据、环境配置、授权文件、模型权重或本地工作台验收档案。
- 加速修剪适用于默认参数的双端 BGZF，每条记录 4 行，读长 1–512，不需自动 poly-G 修剪。普通 gzip 请用 `accuracy`。不支持的格式会报错。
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
mode=accuracy
launcher=(.venv/bin/python -B tools/pavilion_run.py --expected-source current
          --host "$SSH_HOST" --remote-python "$REMOTE_PYTHON" --remote-rustc "$REMOTE_RUSTC")
workflow=(--profile "$mode" --config "$CONFIG" --manifest "$MANIFEST"
          --assay wes --capture-kit sureSelectV6 --rna-protocol standard
          --until report --output "$OUTPUT_ROOT/$mode")
"${launcher[@]}" -- "${workflow[@]}" --plan-only > "$mode.plan.json"
```

切换到加速模式时，将 `mode` 改为 `accelerated`，重新执行上面的 Bash 命令。核对生成的计划包含 67 项、`release.profile` 与目标模式一致、输出目录正确。确认后在同一 Bash 会话执行以下命令才会开始计算。

```bash
"${launcher[@]}" -- "${workflow[@]}"
```

执行记录位于输出目录的 `results/pipeline_info/native-execution.json`。核对源码、配置、清单及模式时请查看 `identity`。不同模式的检查点不可混用。

## 验证范围

本次合并检查覆盖源码与安装包一致性、两个模式的远程计划、调度互斥和合成测试。各项优化来自此前单模块对照。合并发布版本尚未重新运行整例，不能将不同批次的单模块耗时相加作为整例实测，也不能据单一病例推断其他样本的准确率。
