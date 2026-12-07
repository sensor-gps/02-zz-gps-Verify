"""Resolve nested flight ZIPs and reuse the overview analyses for each flight."""
from datetime import datetime, timezone, timedelta
from pathlib import Path, PurePosixPath
import shutil
import zipfile

from .project_report import PROJECTS, generate, table

def detect_flight_phases(ulog_path):
    """Detect first entry and final exit of FFC inner_state=4."""
    try:
        from pyulog import ULog
        with open(ulog_path, 'rb') as stream:
            topics = {t.name: t.data for t in ULog(stream).data_list}
        # Project-specific FFC state: inner_state == 4 means in-flight.
        t = topics.get('flystate_inner_state')
        if t is not None and 'timestamp' in t and 'inner_state' in t:
            ts, state = list(t['timestamp']), list(t['inner_state'])
            flight = [i for i, value in enumerate(state) if int(value) == 4]
            if flight:
                return {'takeoff_us': int(ts[flight[0]]),
                        'landing_us': int(ts[flight[-1]+1]) if flight[-1]+1 < len(ts) else None,
                        'source': 'flystate_inner_state.inner_state=4'}
            return {'takeoff_us': None, 'landing_us': None, 'source': 'flystate_inner_state.inner_state（未出现4）'}
    except Exception:
        pass
    return {'takeoff_us': None, 'landing_us': None, 'source': 'unavailable'}

def phase_label(timestamp_us, phases):
    takeoff, landing = phases.get('takeoff_us'), phases.get('landing_us')
    if takeoff is None or timestamp_us < takeoff:
        return '起飞前'
    if landing is None or timestamp_us < landing:
        return '起飞后未降落'
    return '降落后'

def _unique(values, description):
    values = list(values)
    if len(values) != 1:
        raise ValueError(f'{description}：要求唯一文件，实际找到 {len(values)} 个：' +
                         '、'.join(str(v.filename if hasattr(v, 'filename') else v) for v in values))
    return values[0]


def extract_flight(archive, destination):
    """Extract only required members, never trusting member paths as output paths."""
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    sources = {}
    with zipfile.ZipFile(archive) as outer:
        members = [m for m in outer.infolist() if not m.is_dir()]
        gps = _unique((m for m in members if PurePosixPath(m.filename.replace('\\', '/')).name.lower() == 'gps_log.ubx.zip'), 'GPS 内层压缩包')
        truth = _unique((m for m in members
                        if PurePosixPath(m.filename.replace('\\', '/')).name.lower() in
                        ('ffc_data_log.ulog.zip', 'ffc_data_log.ulg.zip')
                        and any(p.lower().startswith('ffc') for p in PurePosixPath(m.filename.replace('\\', '/')).parts[:-1])), 'FFC 真值内层压缩包')
        for role, member in [('gps', gps), ('truth', truth)]:
            nested = destination / (role + '.zip')
            with outer.open(member) as src, nested.open('wb') as dst:
                shutil.copyfileobj(src, dst)
            with zipfile.ZipFile(nested) as inner:
                payload = _unique((m for m in inner.infolist() if not m.is_dir()
                                   and '__MACOSX' not in PurePosixPath(m.filename).parts
                                   and not PurePosixPath(m.filename).name.startswith('.')), role + ' 解压内容')
                suffix = '.ubx' if role == 'gps' else '.ulg'
                target = destination / role / (role + suffix)
                target.parent.mkdir(exist_ok=True)
                with inner.open(payload) as src, target.open('wb') as dst:
                    shutil.copyfileobj(src, dst)
                sources[role] = (str(target.resolve()), member.filename + ' / ' + payload.filename)
    with open(sources['truth'][0], 'rb') as stream:
        if stream.read(7) != b'ULog\x01\x12\x35':
            raise ValueError('FFC 唯一文件不是有效 ULog（文件头不匹配）')
    return sources


def grouped_tables(headers, rows, by_metric=False):
    """Keep all flights for one metric together, preserving metric order."""
    if by_metric and '指标' in headers:
        index = headers.index('指标') + 1  # Rows include the leading flight label.
        groups = {}
        for row in rows:
            groups.setdefault(row[index], []).append(row)
        return [part for metric, values in groups.items()
                for part in ('### ' + str(metric), table(('飞行', *headers), values))]
    return [table(('飞行', *headers), rows)]


def cno_batch_figure(flights, destination):
    """Independent flights start at their own first valid satellite epoch."""
    import numpy as np
    from matplotlib import rc_context
    from matplotlib.figure import Figure
    from .cno_analysis import parse
    notes = []
    with rc_context({'font.sans-serif': ['Microsoft YaHei', 'SimHei', 'DejaVu Sans'],
                     'axes.unicode_minus': False}):
        fig = Figure(figsize=(14, 6), dpi=160)
        ax = fig.subplots()
        try:
            for flight in flights:
                if flight['results'].get('cno', {}).get('status') != '成功':
                    continue
                try:
                    data, _ = parse(flight['sources']['gps'][0])
                    times = np.array(list(data), dtype=np.int64)
                    ax.plot((times-times[0])/1000., [r['mean_cno'] for r in data.values()],
                            label=flight['label'], linewidth=1.2)
                except Exception as exc:
                    notes.append(f"{flight['label']} 载噪比曲线不可用：{exc}")
            if not ax.lines:
                return ['未生成载噪比汇总曲线：没有可用数据。', *notes]
            ax.set(title='所有飞行日志载噪比变化曲线',
                   xlabel='相对各次飞行首个有效卫星历元的时间（秒）',
                   ylabel='参与定位卫星平均 C/N0（dB-Hz）')
            ax.grid(True, alpha=.3)
            ax.legend(title='飞行日志', loc='upper left', bbox_to_anchor=(1.01, 1))
            fig.tight_layout()
            fig.savefig(destination, bbox_inches='tight', facecolor='white')
        finally:
            fig.clear()
    return ['各次飞行分别以首个有效卫星历元为 0 秒，保留各自完整时长；不取不同飞行的绝对 iTOW 交集，也不插值。',
            f'![所有飞行日志载噪比变化曲线]({destination.name})', *notes]


def generate_batch(archives, selected, output=None, progress=lambda message: None, **options):
    options = dict(dict(tolerance=200, yaw_diff=None, estimate_yaw=True, compensate=True,
                        window=3., relative_tolerance=60.), **options)
    if not selected or any(key not in PROJECTS for key in selected):
        raise ValueError('请至少勾选一个有效分析项目')
    archives = list(dict.fromkeys(str(Path(p).resolve()) for p in archives))
    if not archives:
        raise ValueError('请添加飞行压缩包')
    root = Path(output or Path(__file__).resolve().parent.parent / 'output')
    root = root / ('GPS批量分析_' + datetime.now(timezone(timedelta(hours=8))).strftime('%Y%m%d_%H%M%S_%f'))
    root.mkdir(parents=True)
    flights = []
    for index, archive in enumerate(archives, 1):
        label = f'{index:03d}_{Path(archive).stem}'
        progress(f'[{index}/{len(archives)}] {archive}')
        flight = dict(label=label, archive=archive, results={})
        flights.append(flight)
        try:
            sources = extract_flight(archive, root / label / 'inputs')
            flight['sources'] = sources
            flight['phases'] = detect_flight_phases(sources['truth'][0])
            # Each flight has one receiver. RTCM scanning uses its original raw stream.
            flight['report'] = generate(selected, [sources['gps'][0]],
                reference_path=sources['truth'][0], ephemeris_path=sources['gps'][0],
                output=root / label, result_sink=flight['results'],
                progress=lambda msg, prefix=label: progress(prefix + '：' + msg), **options)
        except Exception as exc:
            flight['error'] = str(exc)
            progress(label + '：失败：' + str(exc))
    lines = ['# GPS 飞行日志批量分析报告',
             '每个外层压缩包作为一次独立飞行，GPS 原始数据与本次 FFC ULog 真值配对。所有飞行使用相同勾选项和参数。',
             '参数：' + str(options),
             '相对精度使用单路去趋势统计。RTCM 检测直接扫描该次 GPS 原始流；未收到星历不代表接收机实际无星历。',
             '汇总表保留各飞行独立结果，不混合不同飞行样本；失败和不可计算项不作为零值参与比较。',
             '## 飞行清单', table(('飞行', '原始压缩包', '结果'),
                 [(f['label'], f['archive'], ('失败：' + f['error']) if 'error' in f else
                   f"[逐项报告]({f['report'].relative_to(root).as_posix()})") for f in flights])]
    lines += ['## 飞行时段', table(('飞行', '起飞时刻(ULog us)', '降落时刻(ULog us)', '检测来源'),
        [(f['label'], f.get('phases', {}).get('takeoff_us', '未检测'),
          f.get('phases', {}).get('landing_us', '未检测'),
          f.get('phases', {}).get('source', '未检测')) for f in flights])]
    for key in selected:
        lines += ['## ' + PROJECTS[key], table(('飞行', '状态'),
            [(f['label'], f.get('error') or f['results'].get(key, {}).get('status', '未执行')) for f in flights])]
        groups = {}
        for f in flights:
            result = f['results'].get(key, {})
            if result.get('status') != '成功':
                continue
            for headers, rows in result.get('tables', []):
                groups.setdefault(tuple(headers), []).extend((f['label'], *row) for row in rows)
        for headers, rows in groups.items():
            lines.extend(grouped_tables(headers, rows, by_metric=key in ('accuracy', 'relative')))
        if key == 'cno':
            lines.extend(cno_batch_figure(flights, root / '所有飞行载噪比.png'))
    from .flight_phase_report import generate_phases
    phase_report = generate_phases(flights, selected, root, options, progress)
    lines += ['## 按飞行阶段重新计算的指标与对比图',
              f'[起飞前、飞行中、降落后的独立指标及图表]({phase_report.name})']
    lines.append('## 自动配对来源')
    lines.append(table(('飞行', '用途', '包内来源'), [(f['label'], role, source[1])
                 for f in flights for role, source in f.get('sources', {}).items()]))
    target = root / '批量汇总报告.md'
    target.write_text('\n\n'.join(lines) + '\n', encoding='utf-8-sig')
    progress('批量汇总报告已生成：' + str(target))
    return target
