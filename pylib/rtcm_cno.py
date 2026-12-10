"""RTCM MSM4/5/6/7 observation C/N0, distinct from satellites used in a fix."""
from pathlib import Path
import numpy as np
from .rtcm_ephemeris import bits, crc24, MSM

WEEK = 604800000


def decode(payload):
    if len(payload) * 8 < 169:
        return None
    message = bits(payload, 0, 12)
    family, subtype = divmod(message, 10)
    if family not in MSM or subtype not in (4, 5, 6, 7):
        return None
    # GLONASS requires a leap-second context; only GPS-time and BDT systems
    # are accepted here. Do not align GLO by file order or assume a UTC offset.
    if family in (108, 113):
        return None
    epoch = bits(payload, 24, 30)
    if epoch >= WEEK:
        return None
    tow = (epoch + (14000 if family == 112 else 0)) % WEEK
    satellites = [i + 1 for i in range(64) if bits(payload, 73 + i, 1)]
    signals = [i + 1 for i in range(32) if bits(payload, 137 + i, 1)]
    mask_length = len(satellites) * len(signals)
    if len(payload) * 8 < 169 + mask_length:
        return None
    pairs = ((sat, sig) for sat in satellites for sig in signals)
    cells = [(sat, sig) for i, (sat, sig) in enumerate(pairs)
        if bits(payload, 169 + i, 1)]
    high_resolution = subtype in (6, 7)
    satellite_width = 36 if subtype in (5, 7) else 18
    signal_width = (80 if subtype == 7 else 65) if high_resolution else (63 if subtype == 5 else 48)
    start = 169 + mask_length + satellite_width * len(satellites)
    if len(payload) * 8 < start + signal_width * len(cells):
        return None
    cno_start = start + (55 if high_resolution else 42) * len(cells)
    width, scale = (10, 0.0625) if high_resolution else (6, 1.0)
    values = {(MSM[family], sat, sig): bits(payload, cno_start + width * i, width) * scale
              for i, (sat, sig) in enumerate(cells)}
    return tow, values


def parse(path):
    raw = Path(path).read_bytes()
    epochs = {}
    stats = dict(sat_frames=0, svinfo_frames=0, checksum_errors=0, msm_frames=0,
                 basis='观测卫星（每星取最大有效信号 C/N0；不含 GLONASS/NavIC）')
    offset = 0
    while offset + 6 <= len(raw):
        start = raw.find(b'\xd3', offset)
        if start < 0 or start + 6 > len(raw):
            break
        offset = start + 1
        if raw[start + 1] & 0xfc:
            continue
        length = ((raw[start + 1] & 3) << 8) | raw[start + 2]
        end = start + length + 6
        if end > len(raw):
            continue
        if crc24(raw[start:end - 3]) != int.from_bytes(raw[end - 3:end], 'big'):
            stats['checksum_errors'] += 1
            continue
        offset = end
        decoded = decode(raw[start + 3:end - 3])
        if decoded is not None:
            tow, values = decoded
            epochs.setdefault(tow, {}).update(values)
            stats['msm_frames'] += 1
    records = {}
    for tow, signals in epochs.items():
        satellites = {}
        for (system, sat, _), cno in signals.items():
            if cno > 0:
                key = (system, sat)
                satellites[key] = max(satellites.get(key, 0), cno)
        if satellites:
            records[tow] = dict(source='RTCM-MSM', basis=stats['basis'],
                                tracked_count=len({k[:2] for k in signals}),
                                satellite_count=len(satellites), used_count=np.nan,
                                cno_count=len(satellites), mean_cno=float(np.mean(list(satellites.values()))))
    return dict(sorted(records.items())), stats
