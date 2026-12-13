"""Build a downloadable report from the same published stages as the website."""

from datetime import datetime, timezone
from io import BytesIO
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle


FONT = "nextNEOpi Report"
INK = colors.HexColor("#163b32")
MUTED = colors.HexColor("#526761")
TINT = colors.HexColor("#e8f3ed")
LINE = colors.HexColor("#d5e3dd")
STATES = {"SUCCEEDED": "已完成", "FAILED": "失败", "PARTIAL_SUCCESS": "部分完成"}
COMPLETE = {"SUCCEEDED", "CACHED"}
# Noto Sans SC subset covering the labels in this file and web_trace.py, plus ASCII identifiers.
pdfmetrics.registerFont(TTFont(FONT, str(Path(__file__).with_name("fonts") / "nextNEOpi-Report.ttf")))


def report_table(columns: list, rows: list, width: float, style: ParagraphStyle) -> Table:
    if len(columns) == 3:
        fractions = (0.44, 0.41, 0.15)
    elif len(columns) == 2:
        fractions = (0.65, 0.35)
    else:
        fractions = (1,)
    cells = [[Paragraph(escape(str(value)), style) for value in row] for row in [columns, *rows]]
    table = Table(cells, colWidths=[width * part for part in fractions], repeatRows=1, hAlign="LEFT")
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), TINT), ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("TOPPADDING", (0, 0), (-1, -1), 5), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LINEBELOW", (0, 0), (-1, -1), 0.45, LINE),
    ]))
    return table


def analysis_pdf(run: dict) -> bytes:
    output = BytesIO()
    document = SimpleDocTemplate(
        output, pagesize=A4, leftMargin=44, rightMargin=44, topMargin=45, bottomMargin=45,
        title="nextNEOpi 新抗原分析报告", author="nextNEOpi",
    )
    body = ParagraphStyle("Report body", fontName=FONT, fontSize=11, leading=17, textColor=INK, wordWrap="CJK")
    title = ParagraphStyle("Report title", parent=body, fontSize=25, leading=33, spaceAfter=8)
    meta = ParagraphStyle("Report metadata", parent=body, textColor=MUTED, spaceAfter=3)
    heading = ParagraphStyle("Case heading", parent=body, fontSize=15, leading=20, spaceBefore=16, spaceAfter=4, keepWithNext=True)
    stage_heading = ParagraphStyle("Stage heading", parent=body, fontSize=12, leading=18, spaceBefore=9, spaceAfter=3, keepWithNext=True)
    table_heading = ParagraphStyle("Evidence heading", parent=meta, fontSize=10, leading=15, spaceBefore=5, keepWithNext=True)
    cell = ParagraphStyle("Table cell", parent=body, fontSize=9.5, leading=13)

    def stamp(key: str) -> str:
        return datetime.fromisoformat(run[key]).astimezone(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    story = [
        Paragraph("nextNEOpi  |  演示分析", meta),
        Paragraph("肿瘤新抗原分析报告", title),
        Paragraph(f"运行编号 {escape(run['run_id'])}  |  第 {run['attempt']} 轮  |  {STATES.get(run['state'], '分析结束')}", meta),
        Paragraph(f"开始 {stamp('started_at')}  /  完成 {stamp('finished_at')}", meta),
        Spacer(1, 7),
        Paragraph("本报告由演示流程生成，候选编号为合成数据。", body),
    ]
    layout = {"single": "Single-end WES", "paired": "Paired-end WES"}.get(run.get("input_layout"))
    if layout:
        story.insert(4, Paragraph(layout, meta))
    cases = run["cases"]
    candidate_count = sum(case["result"]["all_count"] for case in cases if case["result"] is not None)
    kept_count = sum(case["result"]["filtered_count"] for case in cases if case["result"] is not None)
    completed_cases = sum(case["state"] == "SUCCEEDED" for case in cases)
    story.extend([
        Paragraph("报告摘要", heading),
        Paragraph(f"完成病例 {completed_cases} / {len(cases)}  |  {candidate_count} 条候选  |  {kept_count} 条通过筛选", body),
    ])
    for case in cases:
        story.append(Paragraph(f"病例 {escape(case['case_id'])}", heading))
        result = case["result"]
        summary = STATES.get(case["state"], "分析结束")
        if result is not None:
            summary += f"  |  {result['all_count']} 条候选  |  {result['filtered_count']} 条通过筛选"
        story.append(Paragraph(summary, body))
        for stage in case.get("stages", []):
            success = sum(task["state"] in COMPLETE for task in stage["tasks"])
            story.append(Paragraph(f"{escape(stage['title'])}  |  {success} / {len(stage['tasks'])} 项任务完成", stage_heading))
            incomplete = [task["label"] for task in stage["tasks"] if task["state"] not in COMPLETE]
            if incomplete:
                story.append(Paragraph(f"未完成任务 {escape('、'.join(incomplete))}", meta))
            views = [(task, view) for task in stage["tasks"] for view in task["tables"]]
            for task, view in views:
                caption = task["label"] if view["title"] in {"变异列表", "模拟注释", "模拟定相"} else view["title"]
                story.append(Paragraph(f"{escape(caption)}  |  {len(view['rows'])} 项", table_heading))
                if view["rows"]:
                    story.append(report_table(view["columns"], view["rows"], document.width, cell))
                else:
                    story.append(Paragraph("无条目。", meta))
        story.append(Paragraph("最终候选结果", stage_heading))
        if result is None:
            story.append(Paragraph("该病例未生成候选表。", body))
            continue
        rows = result["candidates"]
        if not rows:
            story.append(Paragraph("候选表为空。", meta))
            continue
        final = [[row["id"], "通过" if row["passed"] else "未通过"] for row in rows]
        story.append(report_table(["候选编号", "筛选结果"], final, document.width, cell))

    def footer(canvas, _document):
        canvas.setStrokeColor(LINE)
        canvas.line(44, 33, A4[0] - 44, 33)
        canvas.setFillColor(MUTED)
        canvas.setFont(FONT, 9)
        canvas.drawString(44, 20, "nextNEOpi  |  演示报告")
        canvas.drawRightString(A4[0] - 44, 20, f"第 {canvas.getPageNumber()} 页")

    document.build(story, onFirstPage=footer, onLaterPages=footer)
    return output.getvalue()
