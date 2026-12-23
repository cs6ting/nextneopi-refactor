# 历史结果 · 只读报告

[返回发布说明](../../README.md)

页面按病例展示已核对的历史记录。整例耗时保留原运行版本，准确性逐任务列出复核日期和依据。历史耗时按单项和组合对照，修复前计时及仅有空结果的组合不计算耗时比。优化复测只比较重构版优化前后，独立计时不回填整例。

服务器把页面和核验数据压缩到同一次响应中。浏览器在当前页面内完成切换、筛选和导出，刷新可获取新发布。页面和导出均包含私有记录，请勿放入公开目录。

## 数据与版本

GitHub 维护应用代码、测试和服务配置模板。记录、结果和访问凭据单独保存。在带完整私有复核资料的工作区中，先核对单线程和多线程计划以及发布清单，再导出只包含展示所需信息的结果。导出仍属于私有项目资料。只有代码的公开检出目录不提供演示病例或默认结果。

以下命令均从 Python 项目根目录运行。选择工作区外的私有目录保存导出文件。

```sh
umask 077
mkdir -p "$HOME/.local/share/nextneopi-exports"
data="$HOME/.local/share/nextneopi-exports/results.json"
.venv/bin/python -B -m tools.current_workbench.serve --project "${PROJECT:-nextNEOpi}" --export "$data"
```

## 启动与部署

有匹配的导出文件时，Python 3.11 或更高版本仅使用标准库即可运行只读服务。调试时绑定本机回环地址。

```sh
python3 -IB src/nextneopi/web_site.py --data "$data" --port 8765
```

Linux 常驻服务需要用户级 systemd、Python 3、OpenSSH、Bash、tar、curl、flock 和校验工具。在本机将 `HOST` 设为已有 SSH 别名。部署命令校验当前源码指纹和导出版本，只发送读取服务、静态文件、用户单元、私有结果和校验清单。服务端使用私有 Unix 套接字，部署会为当前账号启用退出登录后继续运行。

```sh
python3 -IB tools/current_workbench/deploy.py --host "$HOST" --data "$data"
ssh "$HOST" 'systemctl --user is-active nextneopi-workbench.service'
remote_uid=$(ssh "$HOST" id -u)
ssh -NT -o ExitOnForwardFailure=yes -L "127.0.0.1:8765:/run/user/$remote_uid/nextneopi-workbench/http.sock" "$HOST"
```

打开 [汇报概览](http://127.0.0.1:8765/workbench)。若已使用系统启动项转发此端口，省略手动转发。通过 [健康检查](http://127.0.0.1:8765/healthz) 核对版本和结果摘要。

## 更新和恢复

合入代码后重新核实版本与记录，再执行导出和部署。发布按源码指纹和打包内容分目录保存。切换版本后自动检查服务及导出的 SHA-256，失败时恢复上一份可用发布。仅更新 GitHub 分支不会替换服务器上的结果。

```sh
ssh "$HOST" 'systemctl --user status nextneopi-workbench.service --no-pager'
ssh "$HOST" 'journalctl --user -u nextneopi-workbench.service -n 20 --no-pager'
```

停止常驻服务可执行 `systemctl --user disable --now nextneopi-workbench.service`。该命令保留已部署版本与私有结果。
