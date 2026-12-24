# 科研工作台与历史结果

[返回发布说明](../../README.md)

[科研工作台](http://127.0.0.1:8765/workbench)是默认入口。支持新建复核、查阅任务、查看证据和保存查证方法。用户明确提交后才启动复核。封存回放读取归档判断，本机 Codex 仅接收原有匿名复核接口构造的资料。复核任务保存在各自执行端的私有目录，服务重启后可继续处理。该入口不会自动启动分析流程。

[历史结果](http://127.0.0.1:8765/workbench?view=history)保留汇报概览、准确性明细、历史耗时、优化复测和甘特图。历史数据只读，复核意见与正式验收分开保存。切换顶部标签时保留当前会话与筛选状态。旧的历史报告书签仍进入对应明细。

## 对照两轮整例

单轮归档仍可直接打开。双轮归档默认展示本轮，切换后保留所选任务，刷新页面也能回到上轮。整例耗时与甘特图只使用同一病例两轮的实际起止时间，独立复测按测试日期另列。默认展示任一轮执行超过 20 分钟的任务。搜索会在全部任务中查找。

私有导出须保留上轮已核验的任务图和判断到 `library.previous`。将本轮验收写入 `current` 及 `library`，保持任务映射不变。两轮计时在 `current.history.runs` 中按任务标识配对，`start_before`、`before` 和 `start`、`after` 分别为上轮、本轮相对于整例开始的偏移和执行秒数，`wait` 是本轮任务就绪后的等待秒数。若执行范围有变化，填入 `note` 说明，页面不计算该项加速比。部署前检查两轮任务图、归档时长与各项起止边界，保留科研工作台原有复核记录。验收表的运行版本取自实验记录，网页版本独立展示。

## 在私有工作区启动

公开仓库仅维护源代码，所需的核验记录、方法库、数据及授权由私有工作区提供。先核对工作区版本和两份计划，再从 Python 项目根目录执行下列命令。

```sh
umask 077
data="$HOME/.local/share/nextneopi-exports/results.json"
mkdir -p "$(dirname "$data")"
.venv/bin/python -B -m tools.current_workbench.serve --project "$PROJECT" --export "$data"
.venv/bin/python -IB tools/current_workbench/desk.py --data "$data" --reviews results/.preview --port 8765
```

默认提供封存回放。使用本机已登录的 Codex 时，可在启动本机服务时显式增加 `--codex`。本机和服务器的 Python 3.11 环境都需安装项目锁定的 LangGraph 依赖。服务启动时检查档案与验收记录的任务映射、版本和逐项判断。可通过 `--check` 只执行启动检查。

## 服务器部署

在服务器账号的 `~/.local/share/nextneopi-workbench/runtime/lg-1.3.5-py311` 准备 Python 3.11 虚拟环境并按项目锁文件安装 LangGraph 1.3.5。发布工具发送已核验的导出、只读查询所需的归档资料、服务模块和单元文件。请在私有服务器上部署，不要提交私有导出或登录文件。

```sh
.venv/bin/python -IB tools/current_workbench/deploy.py --data "$data" --research-data src/nextneopi/research_data --host "$HOST"
ssh "$HOST" 'systemctl --user status nextneopi-workbench.service --no-pager'
sock=$(ssh "$HOST" 'printf %s "$XDG_RUNTIME_DIR/nextneopi-workbench/http.sock"')
ssh -NT -L "127.0.0.1:8765:$sock" "$HOST"
```

已有后台转发时省略最后两行。服务端只监听账号专用套接字，开放封存回放，复核记录在发布目录外保存。发布前检查依赖、文件摘要和资料一致性。切换后验证[服务状态](http://127.0.0.1:8765/healthz)，启动失败则恢复上一版。

## 本机复核服务

在已登录 Codex、具有同一份归档资料的本机工作区运行以下命令，或用本机的后台服务管理器启动。请在后台进程的 PATH 中提供 Codex CLI。

```sh
.venv/bin/python -IB tools/current_workbench/desk.py --reviews results/.preview --companion --port 18767 --codex
```

该服务仅监听本机回环地址。浏览器只允许标准端口 8765 的本机工作台访问，资料指纹匹配后才使用本机记录。没有本机服务时，网站使用服务器自己的封存回放。两端均不提供工作流提交接口。
