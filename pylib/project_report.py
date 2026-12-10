"""Batch existing analyses into a Markdown report without opening plot windows."""
from datetime import datetime, timezone, timedelta
from pathlib import Path
import numpy as np

PROJECTS = {
    'delay': 'GPS 延迟分析（iTOW/PVT）',
    'ephemeris': 'RTCM 星历检测',
    'cno': 'C/N0 载噪比对比',
    'accuracy': '精度评估（动态指标）',
    'relative': 'GPS 相对精度对比',
    'sacc': 'sAcc 一致性评估',
    'sanitize': 'ULog 脱敏',
}


def table(headers, rows):
    def cell(value):
        if isinstance(value, (float, np.floating)):
            value = f'{value:.6g}' if np.isfinite(value) else 'NaN（不可计算）'
        return str(value).replace('|', '\\|').replace('\n', '<br>')
    return '\n'.join('| ' + ' | '.join(map(cell, row)) + ' |'
                     for row in [headers, ['---'] * len(headers), *list(rows)])


def table_figure(headers, rows, title, tags=None):
    """Render a readable table without creating a GUI window."""
    from matplotlib.figure import Figure
    from matplotlib.font_manager import FontProperties
    rows = list(rows)
    font = FontProperties(family=['Microsoft YaHei', 'SimHei', 'DejaVu Sans'])
    cells = [[f'{v:.6g}' if isinstance(v, (float, np.floating)) and np.isfinite(v)
              else ('不可计算' if isinstance(v, (float, np.floating)) else str(v))
              for v in row] for row in rows]
    fig = Figure(figsize=(max(12, len(headers) * 1.55), max(2.4, len(rows) * .38 + 1.5)), dpi=160)
    ax = fig.subplots()
    ax.set_axis_off()
    ax.set_title(title, fontproperties=font, fontsize=15, pad=18)
    grid = ax.table(cellText=cells, colLabels=headers, cellLoc='center', loc='center')
    grid.auto_set_font_size(False)
    grid.set_fontsize(9)
    grid.scale(1, 1.65)
    grid.auto_set_column_width(list(range(len(headers))))
    colors = {'better': '#d9efdf', 'worse': '#fde0dc', 'neutral': '#eef2f6'}
    for (r, c), cell in grid.get_celld().items():
        cell.get_text().set_fontproperties(font)
        cell.get_text().set_fontsize(9)
        cell.set_edgecolor('#ffffff')
        if r == 0:
            cell.set_facecolor('#234766')
            cell.get_text().set_color('white')
            cell.get_text().set_weight('bold')
        else:
            cell.set_facecolor(colors.get(tags[r-1], '#eef2f6') if tags else
                               ('#edf4fa' if r % 2 else '#ffffff'))
    fig.tight_layout()
    return fig


def generate(selected, gps_paths, reference_path='', ephemeris_path='', tolerance=200,
             yaw_diff=None, estimate_yaw=True, compensate=True, window=3.,
             relative_tolerance=60., output=None, progress=lambda message: None, result_sink=None,
             time_range=None, prepared=None):
    from gps_delay_analyzer import read_gps_records, decimate_pvt_10hz, DELAY_CHANNELS, TWO_GPS_DELAY_CHANNELS
    from .fusion_reference import load
    from . import accuracy_analysis as accuracy
    if not selected or any(key not in PROJECTS for key in selected):
        raise ValueError('请至少勾选一个有效分析项目')
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError('对齐容差必须是非负有限值')
    output = Path(output or Path(__file__).resolve().parent.parent / 'output')
    output.mkdir(parents=True, exist_ok=True)
    now = datetime.now(timezone(timedelta(hours=8)))
    destination = output / ('GPS统筹报告_' + now.strftime('%Y%m%d_%H%M%S_%f') + '.md')
    sections = []
    statuses = []
    cache = dict(prepared or {})
    def clip(data):
        if time_range is None:
            return data
        lo, hi = time_range
        return {t:r for t,r in data.items() if (lo is None or t >= lo) and (hi is None or t < hi)}
    captured = []

    def table(headers, rows):
        rows = list(rows)
        captured.append((list(headers), rows))
        return globals()['table'](headers, rows)

    def image(figure, name, caption):
        assets = destination.parent / (destination.stem + '_assets')
        assets.mkdir(exist_ok=True)
        target = assets / (name + '.png')
        try:
            figure.savefig(target, dpi=160, bbox_inches='tight', facecolor='white')
        finally:
            figure.clear()
        return f'![{caption}]({assets.name}/{target.name})'

    def series():
        if 'series' not in cache:
            values = []
            for number, path in enumerate(gps_paths, 1):
                if path.strip():
                    data = clip(decimate_pvt_10hz(read_gps_records(path)))
                    if not data:
                        raise ValueError(f'GPS{number} 没有有效 NAV-PVT')
                    values.append((number, data))
            if not values:
                raise ValueError('请填写 GPS 原始文件路径')
            cache['series'] = values
        return cache['series']

    def truth():
        if 'truth' not in cache:
            if not reference_path or not gps_paths[0].strip():
                raise ValueError('此项目需要 ULog 真值及 GPS1 时间映射锚点')
            cache['truth'] = load(reference_path, gps1=dict(series())[1], require_position=True,
                                  yaw_diff_deg=yaw_diff, estimate_yaw_diff=estimate_yaw)
        return cache['truth']

    def adjusted():
        if 'adjusted' not in cache:
            cache['adjusted'] = accuracy.compensate_delays(truth(), series()) if compensate else (series(), [])
        values, delays = cache['adjusted']
        if time_range is not None:
            values = [(n, clip(data)) for n, data in values]
        note = table(('GPS', 'NE 时延(ms)', '相关系数'), delays) if delays else '未启用时延补偿。'
        return values, note

    for key in selected:
        captured = []
        progress('正在执行：' + PROJECTS[key])
        try:
            body = ''
            if time_range is not None and key in ('delay','accuracy','sacc'):
                if len(truth()) < 2:
                    raise ValueError('该阶段没有足够的有效 ULog 真值（至少需要2点），无法计算相对真值指标')
                if any(len(data)<2 for _,data in series()):
                    raise ValueError('该阶段有效 GPS 样本不足2点')
            if key == 'delay':
                from .gps_timing import estimate_delay, estimate_channel_delay
                comparisons = []
                if reference_path:
                    comparisons.extend((f'GPS{n} 相对真值', truth(), data, False) for n, data in series())
                values = dict(series())
                if 1 in values and 2 in values:
                    comparisons.append(('GPS2 相对 GPS1', values[1], values[2], True))
                if not comparisons:
                    raise ValueError('延迟分析需要真值或 GPS1、GPS2 两路输入')
                rows = []
                for title, ref, data, uniform in comparisons:
                    delay, score = estimate_delay(ref, data, uniform_grid_resample=uniform)
                    if time_range is not None and not np.isfinite(score):
                        delay = np.nan
                    rows.append((title, 'NE', delay, score, '—'))
                    for channel, label in (TWO_GPS_DELAY_CHANNELS if uniform else DELAY_CHANNELS):
                        if channel.startswith('pos_'):
                            continue
                        lag, corr, rmse = estimate_channel_delay(ref, data, channel, uniform_grid_resample=uniform)
                        rows.append((title, label, lag, corr, rmse))
                body = '正时延表示被测 GPS 滞后参考。仅分析速度通道，RMSE 单位 m/s。\n\n' + table(('比较', '通道', '时延(ms)', '相关系数', 'RMSE'), rows)
            elif key == 'accuracy':
                values, note = adjusted()
                result = accuracy.evaluate(values, 'dynamic', reference=truth(), tolerance=tolerance)
                captured.append((list(accuracy.HEADERS), list(result)))
                body = '轨迹去除初始位置偏置及逐轴均值；属于相对轨迹误差，不是绝对定位精度。\n\n' + note
                body += '\n\n' + image(table_figure(accuracy.HEADERS, result, '动态精度统计'), 'accuracy', '动态精度统计表')
                comparisons = accuracy.compare(result) if len(values) > 1 else []
                if comparisons:
                    body += '\n\n' + image(table_figure(accuracy.COMPARISON_HEADERS,
                        [row for row, _ in comparisons], '精度对比（误差越小越好）',
                        [tag for _, tag in comparisons]), 'accuracy_comparison', '精度对比表')
                    body += '\n\n绿色：优于 GPS1；红色：劣于 GPS1；灰色：相同或无有效对比。'
                else:
                    body += '\n\n仅输入一路 GPS，已输出该路相对真值的完整精度统计，不进行接收机间对比。'
            elif key == 'sacc':
                from . import sacc_reliability as sacc
                values, note = adjusted()
                results, _ = sacc.evaluate(truth(), values, tolerance)
                rows = [(n, r['samples'], r['median_sacc'], r['median_residual'], *sacc._values(r)) for n, r in results]
                body = note + '\n\n' + table(sacc.HEADERS, rows)
                body += '\n\nsAcc 与三维速度残差的一致性；覆盖率目标为 68.27% / 95.45% / 99.73%。'
            elif key == 'relative':
                from . import relative_accuracy as relative
                values = [(n, clip(decimate_pvt_10hz(read_gps_records(path, exact_fix=3)))) for n, path in enumerate(gps_paths, 1) if path.strip()]
                if not values:
                    raise ValueError('请填写 GPS 文件路径')
                bodies = []
                for (a, first), (b, second) in zip(values, values[1:]):
                    rows, _, _ = relative.analyze(first, second, window, relative_tolerance)
                    bodies.append(f'GPS{b} 相对 GPS{a}（表内 GPS1/GPS2 对应该两路）：\n\n' + table(relative.HEADERS, [r for r, _ in rows]))
                if len(values) == 1:
                    rows, _, _ = relative.analyze_single(values[0][1], window)
                    bodies.append(table(relative.SINGLE_HEADERS, [r for r, _ in rows]))
                body = '只使用 fixType=3；局部二次去趋势波动不是绝对测量噪声。\n\n' + '\n\n'.join(bodies)
            elif key == 'cno':
                from .cno_analysis import analyze, make_figure
                result = analyze([(n, p) for n, p in enumerate(gps_paths, 1) if p.strip()], time_range=time_range)
                rows = []
                for (n, count, stats), (times, data) in zip(result['summaries'], result['series']):
                    cno = [r['mean_cno'] for r in data if np.isfinite(r['mean_cno'])]
                    rows.append((n, count, len(times), np.mean(cno) if cno else np.nan, np.mean([r.get('satellite_count', r['used_count']) for r in data]), stats['checksum_errors'], stats.get('basis', '参与定位卫星')))
                body = f"公共 iTOW 范围：{result['lower']}～{result['upper']} ms。\n\n" + table(('GPS', '有效卫星历元', '公共范围历元', '平均C/N0(dB-Hz)', '平均统计卫星数', '校验失败帧', '统计口径'), rows)
                from matplotlib import rc_context
                with rc_context({'font.sans-serif': ['Microsoft YaHei', 'SimHei', 'DejaVu Sans'],
                                 'axes.unicode_minus': False}):
                    body += '\n\n' + image(make_figure(result), 'cno', '卫星数与载噪比对比曲线')
            elif key == 'ephemeris':
                from .rtcm_ephemeris import analyze
                if not ephemeris_path:
                    raise ValueError('请填写 RTCM 星历检测文件路径')
                _, _, _, stats = analyze(ephemeris_path)
                body = '仅表示本文件内是否收到对应星历，不代表接收机实际无星历。\n\n' + table(('起始(s)', '结束(s)', '卫星数', '缺失数', '累计缺失(%)', '窗口缺失(%)'), stats['table'])
            elif key == 'sanitize':
                from .ulog_sanitize import sanitize
                target = destination.with_suffix('.ulg')
                result = sanitize(reference_path, target)
                body = f'输出：{target.name}\n\n' + table(('主题', '样本数', '保留字段'), result)
            statuses.append((PROJECTS[key], '成功'))
            sections.append('## ' + PROJECTS[key] + '\n\n' + body)
        except Exception as exc:
            statuses.append((PROJECTS[key], '失败：' + str(exc)))
            sections.append('## ' + PROJECTS[key] + '\n\n执行失败：' + str(exc))
        progress(PROJECTS[key] + '：' + statuses[-1][1])
        if result_sink is not None:
            result_sink[key] = {'status': statuses[-1][1], 'tables': list(captured)}
    inputs = [('ULog 真值', reference_path), *[(f'GPS{i}', p) for i, p in enumerate(gps_paths, 1)], ('RTCM', ephemeris_path)]
    text = '# GPS 统筹分析报告\n\n生成时间：' + now.isoformat(timespec='seconds')
    text += '\n\n## 输入文件\n\n' + table(('用途', '路径'), inputs)
    text += f'\n\n对齐容差：{tolerance:g} ms；固定 yaw_diff：{yaw_diff}；估计 yaw_diff：{estimate_yaw}；NE 时延补偿：{compensate}；相对精度滑窗：{window:g} s；匹配容差：{relative_tolerance:g} ms。\n'
    text += '\n未提供验收阈值，因此不自动判定产品合格；NaN 表示该指标不可计算。\n\n## 执行状态\n\n' + table(('项目', '状态'), statuses)
    text += '\n\n' + '\n\n'.join(sections) + '\n'
    destination.write_text(text, encoding='utf-8-sig')
    return destination
