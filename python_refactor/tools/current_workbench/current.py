"""Published plan, latest per-task verdicts and independently checked module comparisons.

The web view reads receipts on demand. It never edits the signed release or the research archive.
"""
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path

from nextneopi import workbench
from nextneopi.workflow_catalog import workflow_map

ROOT = Path(__file__).resolve().parents[2]
VALIDATION = ROOT / 'validation'
BENCH = VALIDATION / '20261223-bottlenecks'
REVIEW = VALIDATION / '20261223-star-hmm-optimization' / 'review'


def read(path):
    return json.loads(path.read_bytes())


def require(condition, what):
    if not condition:
        raise ValueError(what)


def task_plan(version):
    # A candidate can finish before publication. Never use its plan until the release matches.
    for path in sorted(VALIDATION.glob('**/multi-thread.plan.json'), reverse=True):
        single = path.with_name('single-thread.plan.json')
        if not single.exists():
            continue
        try:
            multi = read(path)
        except (FileNotFoundError, json.JSONDecodeError):
            # An unrelated run can still be writing its own plan.
            continue
        if multi.get('source_sha256') != version:
            continue
        paired = read(single)
        require(paired['source_sha256'] == version and multi['manifest_sha256'] == paired['manifest_sha256']
                and multi['config_sha256'] == paired['config_sha256']
                and multi['release']['graph_sha256'] == paired['release']['graph_sha256'], '计划来源不同')
        def extract(plan, profile):
            require(plan['release']['profile'] == profile, '调度模式不匹配')
            return {key.split('/')[-1]: {
                'parents': [p.split('/')[-1] for p in value['parents']],
                'outputs': [p.replace('/'+profile+'/', '/profile/', 1) for p in value['outputs']]}
                for key, value in plan['tasks'].items()}
        tasks = extract(multi, 'multi-thread')
        require(tasks == extract(paired, 'single-thread'), '两版任务计划不一致')
        return {key: dict(parents=task['parents'], outputs=len(task['outputs'])) for key, task in tasks.items()}
    raise ValueError('当前发布版本缺少配套计划，请同步本次计划。')


def compare():
    results = []

    def add(task, label, before, after, start_before, start_after, proof, receipt):
        require(before > 0 and after > 0, '无有效计时')
        def stamp(value):
            if not value:
                return ''
            dt = datetime.fromisoformat(value)
            return dt.isoformat() if dt.tzinfo else dt.isoformat()+'+08:00'
        results.append(dict(task=task, label=label, before=before, after=after,
                            start_before=stamp(start_before), start_after=stamp(start_after),
                            speedup=before/after, proof=proof, receipt=str(receipt.relative_to(VALIDATION))))

    dna_file = BENCH / 'review/dna-pairs.json'
    dna = read(dna_file)
    runs = read(BENCH / 'dna/summary.json')['roles']
    for key, label in [('normal','正常 DNA'), ('tumor','肿瘤 DNA')]:
        x, run = dna[key], runs[key]
        require(x['mask_and_bam_bai_identical'], 'DNA 结果未核实')
        add(key+'_DNA.dna', label+' 重复标记至索引', x['before_s'], x['after_s'],
            run['control']['started_at'], run['candidate']['started_at'],
            f"{x['records']:,} 条记录的重复标记一致，BAM 与 BAI 逐字节一致。", dna_file)

    germline_file = BENCH / 'review/germline-pairs.json'
    g = read(germline_file)
    a, b = g['modulecpu'], g['modulegpu']
    require(g['eligible'] and a['final_sha256'] == b['final_sha256']
            and a['bytes_identical'] == b['bytes_identical'], 'Germline 结果未核实')
    add('germline', 'Germline 全模块（含评分）', a['seconds'], b['seconds'],
        a['started'], b['started'], f"{b['bytes_identical']} 个文件逐字节一致，最终 {b['rows']:,} 条记录。", germline_file)

    pair_file = REVIEW / 'pairhmm-pairs.json'
    for task, stats in read(pair_file).items():
        a, b = stats['cpu'], stats['gpu']
        require(a['input_shas'] == b['input_shas'] and a['logical_digest'] == b['logical_digest']
                and b['byte_equal'] + b['archive_equal'] == b['total'], 'PairHMM 核对未完成')
        proof = f"{b['byte_equal']} 个文件逐字节一致"
        if b['archive_equal']:
            proof += f"，另有 {b['archive_equal']} 个压缩包的内部内容一致"
        add(task, {'germline':'Germline 原始调用', 'mutect2':'Mutect2 完整模块'}[task],
            a['wall'], b['wall'], a['started'], b['started'], proof+'。', pair_file)

    star = REVIEW / 'star-pairs.json'
    if star.exists():
        stats = read(star)
        for task, name in [('rna_expression_alignment','STAR 表达比对'), ('rna_chimeric','STAR 嵌合比对')]:
            x = stats.get(task, {})
            if not x.get('eligible'):
                continue
            a,b=x['baseline'], x['candidate']
            require(a['hashes'] and a['hashes'] == b['hashes'], 'STAR 结果未核实')
            require(a['input_count'] == b['input_count'] and a['cpus'] == b['cpus']
                    and a['summary_fields'] == b['summary_fields'] and not a['exceptions']
                    and set(b['exceptions']) <= {'periodic sample'}, 'STAR 复测范围未核实')
            proof = 'BAM、剪接表' if task == 'rna_chimeric' else 'BAM、BAI、剪接表'
            proof += f"和 {b['summary_fields']} 项汇总指标一致。"
            if b['exceptions']:
                proof += "末次进度日志采样点不同。"
            add(task, name, a['wall'], b['wall'], a['started'], b['started'], proof, star)
    return sorted(results, key=lambda item:-item['speedup'])


def snapshot():
    pin = read(ROOT / 'SOURCE_VERSION.json')
    verified = read(REVIEW / 'release-verified.json')
    version = verified['public']
    # The workbench-only release advances the source pin without rerunning the workflow.
    # Check its recorded transition before using the scientific release's paired plans.
    if pin['pipeline_sha256'] != version or pin['source_sha256'] != verified['workspace']:
        update = read(VALIDATION / '20261223-workbench' / 'update.json')
        require(update['before']['pipeline_sha256'] == version
                and update['before']['source_sha256'] == verified['workspace']
                and update['after'] == pin, '工作台更新与发布记录不匹配')
        for name, digest in update['changes'].items():
            require(name.startswith(('src/nextneopi/web_ui/', 'tests/')) or name in {
                'src/nextneopi/web.py', 'src/nextneopi/web_site.py',
                'src/nextneopi/research_data/module_benchmarks.json'
            }, '工作台更新涉及其他模块')
            require('..' not in Path(name).parts, '无效的工作台路径')
            if digest is None:
                require(name.startswith('src/nextneopi/web_ui/') and not (ROOT/name).exists(),
                        '已移除的页面仍存在')
            else:
                require(sha256((ROOT/name).read_bytes()).hexdigest() == digest, '工作台文件与记录不匹配')
    tasks = task_plan(pin['pipeline_sha256'])
    require(tasks == task_plan(version), '工作台计划和已验收的流程任务不一致')
    require(verified['inputs_unchanged'] and verified['graph_tasks'] == len(tasks)
            and verified['outputs_per_plan'] == sum(t['outputs'] for t in tasks.values()),
            '发布记录和任务计划尚未同步')
    labels = {item['id']:item['stage'] for item in workflow_map()['tasks']}
    # Read the current supplemental evidence; never substitute the original blind-review verdict.
    supplement = read(workbench.DATA / 'result_updates.json')
    report = workbench.research()
    checks = workbench.result_index(report, supplement)
    require(set(tasks) == set(checks) == set(labels), '计划与验收任务不匹配')
    times = compare()
    benchmarks = read(workbench.DATA / 'module_benchmarks.json')
    def measured(items):
        return sorted((x['task'], x['before'], x['after']) for x in items)
    require(measured(times) == measured(benchmarks['rows']), '工作台计时与原始回执不匹配')
    records = {}
    for row in sorted(report['tasks'], key=lambda r:r['number']):
        task = row['id']
        check = checks[task]
        current = {k:check.get(k) for k in ('accuracy_verdict','accuracy_note','accuracy','accuracy_gap',
                                            'evidence','detail','downstream','scope','date','ref','execution')}
        records[task] = dict(task=task, number=row['number'],label=row['label'],stage=labels[task],
                             **tasks[task], children=[key for key,t in tasks.items() if task in t['parents']],
                             comparison=current, verified=current['accuracy_verdict']=='通过')
    require({t['task'] for t in times} <= records.keys(), '复测任务不在发布计划内')
    return dict(release=pin['release'], version=pin['pipeline_sha256'][:12], workbench=pin['pipeline_sha256'][:12],
                evidence_version=version[:12],
                rows=records, tests=times, benchmarks=benchmarks,
                date=max([i['comparison']['date'] for i in records.values()] +
                         [x['start_after'][:10] for x in times]),
                edges=sum(len(t['parents']) for t in tasks.values()),
                outputs=sum(t['outputs'] for t in tasks.values()))
