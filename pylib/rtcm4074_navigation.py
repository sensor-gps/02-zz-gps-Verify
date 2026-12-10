"""Read UM760 RTCM 4074 Receiver Information directly as PVT records.

Layout follows UFirebirdII CH R1.4 section 5.2.2.1, as used by
rtcm4074_to_ubx.py. No intermediate UBX file or NMEA heading is needed.
"""
import math
import struct
from pathlib import Path

from .rtcm_ephemeris import crc24


def decode(payload, exact_fix=None):
    if len(payload) < 163 or payload[:3] != b'\xfe\xa0\xff':
        return None
    body = payload[3:]
    tow = struct.unpack_from('>I', body, 3)[0]
    quality = body[56]
    # Match the converter's quality -> NAV-PVT fixType mapping.
    fix_type = 4 if quality == 6 else 3 if quality in (1, 2, 4, 5) else 0
    if not (0 < tow < 604800000 and fix_type >= 3):
        return None
    if exact_fix is not None and fix_type != exact_fix:
        return None
    lon, lat = struct.unpack_from('>qq', body, 8)
    lon, lat = lon / 2**32, lat / 2**32
    if not (-180 <= lon <= 180 and -90 <= lat <= 90):
        return None

    def signed(offset):
        value = struct.unpack_from('>i', body, offset)[0]
        return math.nan if value == -0x80000000 else value / 1000

    def unsigned(offset):
        value = struct.unpack_from('>I', body, offset)[0]
        return math.nan if value == 0xffffffff else value / 1000

    alt = signed(28)
    if not math.isfinite(alt):
        alt = signed(24)  # Same Hmsl -> Hae fallback as the converter.
    heading = struct.unpack_from('>H', body, 73)[0]
    eacc, nacc = unsigned(85), unsigned(89)
    veacc, vnacc, vuacc = unsigned(113), unsigned(117), unsigned(121)
    # Preserve unavailable fields as NaN, rather than inventing zero values.
    row = dict(lat=lat, lon=lon, alt=alt, vel_e=signed(57),
               vel_n=signed(61), vel_d=-signed(65), speed=signed(69),
               heading=math.nan if heading == 0xffff else heading / 100,
               hacc=math.sqrt(eacc**2 + nacc**2), vacc=unsigned(93),
               sacc=math.sqrt(veacc**2 + vnacc**2 + vuacc**2),
               num_sv=body[7])
    return tow, row


def parse(path, exact_fix=None):
    raw = Path(path).read_bytes()
    records = {}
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
            continue
        offset = end
        result = decode(raw[start + 3:end - 3], exact_fix=exact_fix)
        if result is not None:
            tow, row = result
            records[tow] = row
    return dict(sorted(records.items()))
