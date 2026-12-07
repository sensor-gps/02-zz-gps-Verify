"""Recompute batch metrics using FFC flight-state boundaries."""
from pathlib import Path
import numpy as np
from .project_report import generate, table, PROJECTS

def generate_phases(flights, selected, root, options, progress):
    from gps_delay_analyzer import parse_ubx, decimate_pvt_10hz
    from .fusion_reference import load
    from .cno_analysis import parse as parse_cno
    from matplotlib.figure import Figure
    from matplotlib import rc_context
    records = []
    notes = []
    metric_keys = [k for k in selected if k not in ('ephemeris', 'sanitize')]
    for f in flights:
        if 'sources' not in f:
            continue
        try:
            gps_path = f['sources']['gps'][0]
            truth_path = f['sources']['truth'][0]
            gps = decimate_pvt_10hz(parse_ubx(gps_path))
            # Establish clock/frame using the full recording, before clipping.
            truth = load(truth_path, gps1=gps, require_position=True,
                         yaw_diff_deg=options['yaw_diff'], estimate_yaw_diff=options['estimate_yaw'])
            offset = float(np.median([t-r['boot_us']/1000 for t,r in truth.items()]))
            phase = f['phases']
            takeoff = phase['takeoff_us']
            landing = phase['landing_us']
            if takeoff is None:
                raise ValueError('未检测到 inner_state=4，不能确定三阶段边界')
            takeoff = takeoff/1000 + offset
            landing = landing/1000 + offset if landing is not None else None
            satellite = {}
            if 'cno' in metric_keys:
                try:
                    satellite = parse_cno(gps_path)[0]
                except Exception as exc:
                    notes.append(f"{f['label']}：C/N0曲线不可用：{exc}")
            for label,lo,hi,origin in (
                ('起飞前',None,takeoff,takeoff),
                ('起飞后未降落',takeoff,landing,takeoff),
                ('降落后',landing,None,landing)):
                if label == '降落后' and landing is None:
                    notes.append(f"{f['label']}：未记录降落，降落后阶段不可用。")
                    continue
                def clip(data):
                    return {t:r for t,r in data.items() if (lo is None or t>=lo) and (hi is None or t<hi)}
                g, ref = clip(gps), clip(truth)
                result = {}
                progress(f"{f['label']} / {label}：GPS {len(g)} 点，真值 {len(ref)} 点")
                target = generate(metric_keys, [gps_path], reference_path=truth_path,
                    output=root/f['label']/label, result_sink=result,
                    time_range=(lo,hi), prepared={'series':[(1,g)],'truth':ref},
                    progress=progress, **options) if metric_keys else None
                records.append(dict(flight=f['label'],phase=label,result=result,report=target,
                                    cno=clip(satellite),origin=origin))
        except Exception as exc:
            notes.append(f"{f['label']}：阶段分析失败：{exc}")
            progress(notes[-1])
    lines=['# 按飞行阶段的跨日志指标对比',
           '使用 flystate_inner_state.inner_state：第一次4之前为起飞前；第一次4至最后一次4之后的首条状态为飞行中；之后为降落后。多个4区间按首末边界合并，避免将中途状态变化误归为降落后。',
           '先用完整日志建立时钟映射与固定航向，再逐阶段截取 GPS 和真值、重新估计阶段时延并统计。各阶段保留自身覆盖时长，不插值到其他飞行。起飞前曲线以起飞为0秒，飞行中以起飞为0秒，降落后以降落为0秒。',
           'RTCM星历和ULog脱敏保留为整文件操作，见主报告。', *notes]
    with rc_context({'font.sans-serif':['Microsoft YaHei','SimHei','DejaVu Sans'],'axes.unicode_minus':False}):
        for phase in ('起飞前','起飞后未降落','降落后'):
            rows=[r for r in records if r['phase']==phase]
            lines += ['## '+phase, table(('日志','阶段详情'),[(r['flight'],f"[详情]({r['report'].relative_to(root).as_posix()})" if r['report'] else '无指标项') for r in rows])]
            for key in metric_keys:
                lines += ['### '+PROJECTS[key],table(('日志','状态'),[(r['flight'],r['result'].get(key,{}).get('status','未执行')) for r in rows])]
                groups={}
                for r in rows:
                    if r['result'].get(key,{}).get('status')!='成功': continue
                    for headers,values in r['result'][key].get('tables',[]):
                        groups.setdefault(tuple(headers),[]).extend((r['flight'],*v) for v in values)
                for gi,(headers,values) in enumerate(groups.items()):
                    lines.append(table(('日志',*headers),values))
                    import csv
                    csv_name=f'阶段_{phase}_{key}_{gi}.csv'
                    with (root/csv_name).open('w',encoding='utf-8-sig',newline='') as stream:
                        writer=csv.writer(stream);writer.writerow(('日志',*headers));writer.writerows(values)
                    lines.append(f'[原始指标 CSV]({csv_name})')
                    # One bar chart per numeric metric, grouped by categorical row identity.
                    for ci,h in enumerate(headers):
                        numeric=[v for v in values if isinstance(v[ci+1],(int,float,np.number)) and np.isfinite(v[ci+1])]
                        if not numeric or h in ('GPS',): continue
                        categories={}
                        for v in numeric:
                            cat=' / '.join(str(v[j+1]) for j in range(len(headers)) if j!=ci and isinstance(v[j+1],str)) or str(h)
                            categories.setdefault(cat,[]).append((v[0],v[ci+1]))
                        fig=Figure(figsize=(12,max(3,len(categories)*2.8)),dpi=130)
                        axes=fig.subplots(len(categories),1,squeeze=False)
                        for ax,(cat,items) in zip(axes[:,0],categories.items()):
                            ax.bar([x[0] for x in items],[x[1] for x in items]); ax.set_title(f'{phase} / {cat} / {h}')
                            ax.grid(axis='y',alpha=.25); ax.tick_params(axis='x',labelrotation=15)
                        fig.tight_layout()
                        name=f'阶段_{phase}_{key}_{gi}_{ci}.png'; fig.savefig(root/name,bbox_inches='tight');fig.clear()
                        lines.append(f'![{phase} {h}]({name})')
                if key=='cno':
                    fig=Figure(figsize=(13,5),dpi=150);ax=fig.subplots()
                    for r in rows:
                        data=r['cno']
                        if data: ax.plot([(t-r['origin'])/1000 for t in data],[v['mean_cno'] for v in data.values()],label=r['flight'])
                    ax.set(title=phase+' C/N0 对比',xlabel='相对阶段边界时间（秒）',ylabel='C/N0 (dB-Hz)');ax.grid(alpha=.3)
                    if ax.lines: ax.legend()
                    name=f'阶段_{phase}_CNO曲线.png';fig.savefig(root/name,bbox_inches='tight');fig.clear();lines.append(f'![{phase} C/N0]({name})')
    target=root/'飞行阶段对比报告.md';target.write_text('\n\n'.join(lines)+'\n',encoding='utf-8-sig')
    return target
