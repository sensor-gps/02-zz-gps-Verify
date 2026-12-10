"""GPS 串口载噪比监视器。运行：python script/gps_cno_live.py"""
from __future__ import annotations

import csv
from datetime import datetime, timezone
import math
from pathlib import Path
import queue
import sys
import threading
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pylib.cno_analysis import SatelliteStream, parse

FIELDS = ('elapsed_s', 'itow_ms', 'received_utc', 'source', 'tracked_count',
          'used_count', 'cno_count', 'mean_cno')
WEEK_MS = 604800000


class Measurements:
    """One point per epoch; NAV-SAT overrides SVINFO, including zero-use epochs."""
    def __init__(self):
        self.rows = []
        self.epochs = {}
        self.session = 0
        self.origin = None
        self.base = 0.

    def new_session(self):
        self.session += 1
        self.epochs = {}
        self.origin = None
        self.base = self.rows[-1]['elapsed_s'] + 1. if self.rows else 0.

    def add(self, tow, values, received=None):
        received = time.monotonic() if received is None else received
        if self.origin is None:
            self.origin = received
        if tow in self.epochs:
            index = self.epochs[tow]
            priority = {'NAV-SAT':3, 'NAV-SIG':2, 'NAV-SVINFO':1}
            if priority[self.rows[index]['source']] > priority[values['source']]:
                return
            row = self.rows[index]
            row.update(values)
            return
        row = dict(elapsed_s=self.base + received - self.origin, itow_ms=tow,
                   received_utc=datetime.now(timezone.utc).isoformat(timespec='milliseconds'), **values)
        self.epochs[tow] = len(self.rows)
        self.rows.append(row)
        # iTOW wraps weekly. Retain only recent duplicate keys during long recordings.
        if len(self.epochs) > 20000:
            self.epochs = dict(list(self.epochs.items())[-10000:])


def export_csv(path, rows):
    with Path(path).open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows({key: row[key] for key in FIELDS} for row in rows)


def import_csv(path):
    rows = []
    with Path(path).open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        if not set(FIELDS).issubset(reader.fieldnames or []):
            raise ValueError('请选择本工具导出的 CSV（列名不匹配）。')
        for line, raw in enumerate(reader, 2):
            try:
                row = {key: raw[key] for key in FIELDS}
                row['elapsed_s'] = float(row['elapsed_s'])
                row['itow_ms'] = int(row['itow_ms'])
                row['mean_cno'] = float(row['mean_cno'])
                for key in ('tracked_count', 'used_count', 'cno_count'):
                    row[key] = int(row[key])
                if (not math.isfinite(row['elapsed_s']) or row['elapsed_s'] < 0
                        or not 0 <= row['itow_ms'] < WEEK_MS
                        or not 0 <= row['cno_count'] <= row['used_count'] <= row['tracked_count'] <= 255
                        or row['source'] not in ('NAV-SAT', 'NAV-SIG', 'NAV-SVINFO')
                        or math.isinf(row['mean_cno'])
                        or (math.isfinite(row['mean_cno']) and not 0 < row['mean_cno'] <= 255)
                        or (row['cno_count'] > 0) != math.isfinite(row['mean_cno'])
                        or (rows and row['elapsed_s'] < rows[-1]['elapsed_s'])):
                    raise ValueError('指标范围或时间顺序错误')
                rows.append(row)
            except (TypeError, ValueError) as exc:
                raise ValueError(f'CSV 第 {line} 行无效：{exc}') from exc
    if not rows:
        raise ValueError('CSV 没有数据。')
    return rows


class Monitor(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title('GPS 实时载噪比与卫星数监视器')
        self.geometry('1280x860')
        self.minsize(900, 650)
        self.data = Measurements()
        self.events = queue.Queue(maxsize=64)
        self.stop_event = threading.Event()
        self.worker = None
        self.connection = None
        self.busy = False
        self.dirty = True
        self.bytes_received = 0
        self.started = None
        self.last_message = None
        self.stats = dict(sat_frames=0, svinfo_frames=0, sig_frames=0, checksum_errors=0)
        self.port = tk.StringVar()
        self.baud = tk.StringVar(value='115200')
        self.window_s = tk.StringVar(value='300')
        self.status = tk.StringVar(value='未连接；请选择串口和波特率。')
        self.summary = tk.StringVar(value='暂无卫星数据')
        self.detail = tk.StringVar()
        self.build_ui()
        self.refresh_ports()
        self.protocol('WM_DELETE_WINDOW', self.close)
        self.after(200, self.poll)

    def build_ui(self):
        from matplotlib import rcParams
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'DejaVu Sans']
        rcParams['axes.unicode_minus'] = False
        controls = ttk.Frame(self, padding=8)
        controls.pack(fill='x')
        ttk.Label(controls, text='串口').pack(side='left')
        self.port_box = ttk.Combobox(controls, textvariable=self.port, width=15, state='readonly')
        self.port_box.pack(side='left', padx=5)
        self.refresh_button = ttk.Button(controls, text='刷新串口', command=self.refresh_ports)
        self.refresh_button.pack(side='left')
        ttk.Label(controls, text='波特率').pack(side='left', padx=(12, 4))
        self.baud_box = ttk.Combobox(controls, textvariable=self.baud, width=10,
            values=('9600', '38400', '57600', '115200', '230400', '460800', '921600'))
        self.baud_box.pack(side='left')
        self.open_button = ttk.Button(controls, text='打开串口', command=self.open_port)
        self.open_button.pack(side='left', padx=8)
        self.close_button = ttk.Button(controls, text='关闭串口', command=self.disconnect, state='disabled')
        self.close_button.pack(side='left')
        tools = ttk.Frame(self, padding=(8, 0, 8, 5))
        tools.pack(fill='x')
        self.import_button = ttk.Button(tools, text='导入 CSV / UBX 日志', command=self.load_file)
        self.import_button.pack(side='left')
        ttk.Button(tools, text='导出全部曲线数据 CSV', command=self.save_csv).pack(side='left', padx=6)
        ttk.Button(tools, text='保存当前曲线 PNG', command=self.save_image).pack(side='left')
        self.clear_button = ttk.Button(tools, text='清空数据', command=self.clear)
        self.clear_button.pack(side='left', padx=6)
        ttk.Label(tools, text='显示最近(s)，0=全部').pack(side='left', padx=(12, 4))
        ttk.Entry(tools, textvariable=self.window_s, width=8).pack(side='left')
        ttk.Button(tools, text='更新显示', command=self.request_draw).pack(side='left', padx=5)
        ttk.Label(self, textvariable=self.summary, padding=8, font=('Microsoft YaHei', 12)).pack(anchor='w')
        ttk.Label(self, textvariable=self.detail, padding=(8, 0)).pack(anchor='w')
        self.figure = Figure(figsize=(12, 6), dpi=100)
        self.axes = self.figure.subplots(2, 1, sharex=True)
        self.cno_line, = self.axes[0].plot([], [], color='#1874b8', marker='.', markersize=3,
                                         label='参与定位卫星平均 C/N0')
        self.count_lines = [self.axes[1].plot([], [], label=label, drawstyle='steps-post')[0]
                            for label in ('参与定位星数', '跟踪星数', '有效 C/N0 星数')]
        self.axes[0].set_ylabel('C/N0 (dB-Hz)')
        self.axes[1].set_ylabel('卫星数')
        self.axes[1].set_xlabel('记录时间 (s)')
        for ax in self.axes:
            ax.grid(True, alpha=.25)
            ax.legend(loc='upper right')
        self.figure.tight_layout()
        self.canvas = FigureCanvasTkAgg(self.figure, self)
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        NavigationToolbar2Tk(self.canvas, self)
        ttk.Label(self, textvariable=self.status, padding=(8, 3)).pack(anchor='w')
        ttk.Label(self, text='8N1，无流控，只读接收。需输出 UBX NAV-SAT 或 NAV-SVINFO；均值只计参与定位且 C/N0 > 0 的卫星。',
                  padding=(8, 3)).pack(anchor='w')
        ttk.Label(self, text='实时保留失锁历元（星数为 0、C/N0 为空）；离线 UBX 导入沿用项目规则过滤无定位历元。',
                  padding=(8, 3)).pack(anchor='w')

    def refresh_ports(self):
        try:
            from serial.tools import list_ports
            self.ports = {p.device: p.description for p in list_ports.comports()}
            self.port_box['values'] = list(self.ports)
            if self.port.get() not in self.ports:
                self.port.set(next(iter(self.ports), ''))
            self.status.set('串口：' + ('；'.join(f'{k}: {v}' for k, v in self.ports.items()) or '未发现串口'))
        except ImportError:
            self.status.set('未安装 pyserial；请运行 pip install -r requirements.txt。离线导入仍可使用。')

    def set_running(self, running):
        self.open_button.configure(state='disabled' if running else 'normal')
        self.close_button.configure(state='normal' if running else 'disabled')
        self.port_box.configure(state='disabled' if running else 'readonly')
        self.baud_box.configure(state='disabled' if running else 'normal')
        self.refresh_button.configure(state='disabled' if running else 'normal')
        self.import_button.configure(state='disabled' if running else 'normal')

    def open_port(self):
        try:
            import serial
            baud = int(self.baud.get())
            if not self.port.get() or baud <= 0:
                raise ValueError('请选择串口，并填写正整数波特率。')
            self.connection = serial.Serial(self.port.get(), baudrate=baud, timeout=.25,
                                            bytesize=8, parity='N', stopbits=1,
                                            xonxoff=False, rtscts=False, dsrdtr=False)
        except Exception as exc:
            messagebox.showerror('串口打开失败', str(exc) + '\n请检查依赖、波特率及串口是否被其他程序占用。')
            return
        self.data.new_session()
        self.stop_event = threading.Event()
        self.bytes_received = 0
        self.stats = dict(sat_frames=0, svinfo_frames=0, sig_frames=0, checksum_errors=0)
        self.started = self.last_message = time.monotonic()
        self.set_running(True)
        self.status.set('已连接，等待有效 NAV-SAT / NAV-SVINFO 数据…')
        self.worker = threading.Thread(target=self.read_serial,
            args=(self.connection, self.stop_event), daemon=True)
        self.worker.start()

    def post(self, event, stop):
        while not stop.is_set():
            try:
                self.events.put(event, timeout=.1)
                return
            except queue.Full:
                pass

    def read_serial(self, connection, stop):
        decoder = SatelliteStream()
        received = 0
        try:
            while not stop.is_set():
                chunk = connection.read(min(max(connection.in_waiting, 1), 65536))
                if chunk:
                    received += len(chunk)
                    rows = decoder.feed(chunk)
                    self.post(('data', rows, time.monotonic(), received, dict(decoder.stats)), stop)
        except Exception as exc:
            if not stop.is_set():
                self.post(('error', str(exc)), stop)
        finally:
            connection.close()

    def disconnect(self):
        self.stop_event.set()
        if self.worker:
            self.worker.join(timeout=1)
        if self.connection and self.connection.is_open:
            self.connection.close()
        self.connection = None
        # Keep decoded samples queued before disconnect; process them on the GUI thread.
        self.drain_events()
        self.set_running(False)
        self.status.set('串口已关闭，数据已保留，可导出或继续记录。')

    def drain_events(self):
        for _ in range(64):
            try:
                event = self.events.get_nowait()
            except queue.Empty:
                break
            if event[0] == 'data':
                _, rows, received_at, self.bytes_received, self.stats = event
                for tow, values in rows:
                    self.data.add(tow, values, received_at)
                if rows:
                    self.last_message = received_at
                    self.dirty = True
            elif event[0] == 'error':
                self.stop_event.set()
                self.connection = None
                self.set_running(False)
                self.status.set('串口读取中断：' + event[1] + '；已接收的数据仍可导出。')
            elif event[0] == 'import':
                self.busy = False
                self.import_button.configure(state='normal')
                self.open_button.configure(state='normal')
                self.clear_button.configure(state='normal')
                if isinstance(event[1], Exception):
                    messagebox.showerror('导入失败', str(event[1]))
                    self.status.set('导入失败；原数据未改变。')
                else:
                    self.data = Measurements()
                    self.data.rows = event[1]
                    self.dirty = True
                    self.status.set(f'已导入 {len(event[1])} 个历元；重新打开串口将追加新记录段。')

    def poll(self):
        self.drain_events()
        if self.connection:
            now = time.monotonic()
            self.detail.set(f"已接收 {self.bytes_received:,} bytes；NAV-SAT {self.stats['sat_frames']} 帧；"
                f"NAV-SIG {self.stats.get('sig_frames',0)} 帧；NAV-SVINFO {self.stats['svinfo_frames']} 帧；校验失败 {self.stats['checksum_errors']} 帧")
            if now - self.last_message > 5:
                self.status.set('5 秒未收到有效卫星消息：检查波特率、接线，并启用 UBX NAV-SAT / NAV-SVINFO 输出。')
            else:
                self.status.set('正在接收；关闭串口后数据保留。曲线自动刷新，CSV 导出保留全部历元。')
        if self.dirty:
            self.draw()
            self.dirty = False
        self.after(250, self.poll)

    def request_draw(self):
        try:
            value = float(self.window_s.get())
            if not math.isfinite(value) or value < 0:
                raise ValueError()
        except ValueError:
            messagebox.showerror('显示范围', '请输入大于等于 0 的有限秒数。')
            return
        self.dirty = True

    def draw(self):
        rows = self.data.rows
        if rows:
            last = rows[-1]
            mean = f"{last['mean_cno']:.2f} dB-Hz" if math.isfinite(last['mean_cno']) else '无有效值'
            self.summary.set(f"平均 C/N0：{mean}    定位：{last['used_count']}    跟踪：{last['tracked_count']}"
                f"    有效 C/N0：{last['cno_count']}    历元：{len(rows):,}    {last['source']}")
        else:
            self.summary.set('暂无卫星数据')
        try:
            window = float(self.window_s.get())
            window = window if math.isfinite(window) and window >= 0 else 300.
        except ValueError:
            window = 300.
        start = rows[-1]['elapsed_s'] - window if rows and window else -1
        visible = [r for r in rows if r['elapsed_s'] >= start]
        # Bound screen work, never decimate stored/exported observations.
        stride = max(1, math.ceil(len(visible) / 5000))
        shown = visible[::stride]
        if visible and (not shown or shown[-1] is not visible[-1]):
            shown.append(visible[-1])
        x = [r['elapsed_s'] for r in shown]
        self.cno_line.set_data(x, [r['mean_cno'] for r in shown])
        for line, key in zip(self.count_lines, ('used_count', 'tracked_count', 'cno_count')):
            line.set_data(x, [r[key] for r in shown])
        for ax in self.axes:
            ax.relim()
            ax.autoscale(enable=True)
            ax.autoscale_view()
        self.axes[1].set_ylim(bottom=0)
        self.canvas.draw_idle()

    def clear(self):
        if self.data.rows and not messagebox.askyesno('清空数据', '清空当前记录？未导出的数据将丢失。'):
            return
        self.data = Measurements()
        self.dirty = True

    def save_csv(self):
        if not self.data.rows:
            messagebox.showinfo('导出', '暂无可导出的数据。')
            return
        path = filedialog.asksaveasfilename(defaultextension='.csv', filetypes=[('CSV', '*.csv')],
            initialfile='gps_cno_' + datetime.now().strftime('%Y%m%d_%H%M%S') + '.csv')
        if path:
            try:
                export_csv(path, self.data.rows)
                self.status.set(f'已导出 {len(self.data.rows)} 个历元：{path}')
            except Exception as exc:
                messagebox.showerror('导出失败', str(exc))

    def save_image(self):
        path = filedialog.asksaveasfilename(defaultextension='.png', filetypes=[('PNG', '*.png')])
        if path:
            try:
                self.draw()
                self.figure.savefig(path, dpi=160, bbox_inches='tight')
                self.status.set('已保存图片：' + path)
            except Exception as exc:
                messagebox.showerror('保存失败', str(exc))

    def load_file(self):
        if self.connection or self.busy:
            return
        path = filedialog.askopenfilename(filetypes=[('曲线数据或 UBX 日志', '*.csv *.ubx *.log *.bin'), ('全部文件', '*.*')])
        if not path:
            return
        if self.data.rows and not messagebox.askyesno('导入数据', '导入会替换当前曲线，请先导出需要保留的数据。继续？'):
            return
        self.busy = True
        for button in (self.import_button, self.open_button, self.clear_button):
            button.configure(state='disabled')
        self.status.set('正在导入数据…')
        def work():
            try:
                if Path(path).suffix.lower() == '.csv':
                    rows = import_csv(path)
                else:
                    records, _ = parse(path)
                    origin = min(records)
                    rows = [dict(elapsed_s=(tow-origin)/1000., itow_ms=tow,
                                 received_utc='', **values) for tow, values in records.items()]
                self.events.put(('import', rows))
            except Exception as exc:
                self.events.put(('import', exc))
        threading.Thread(target=work, daemon=True).start()

    def close(self):
        if self.data.rows and not messagebox.askyesno('退出', '退出前请确认已导出需要的数据。确定退出？'):
            return
        if self.connection:
            self.disconnect()
        self.destroy()


if __name__ == '__main__':
    Monitor().mainloop()
