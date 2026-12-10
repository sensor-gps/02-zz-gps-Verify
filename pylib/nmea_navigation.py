"""Checksum-validated RMC/GGA navigation on GPS time of week."""
import math
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path

# UTC dates on which GPS-UTC increased by one second.
LEAPS = tuple(datetime.strptime(d, '%Y-%m-%d').replace(tzinfo=timezone.utc) for d in (
    '1981-07-01', '1982-07-01', '1983-07-01', '1985-07-01', '1988-01-01',
    '1990-01-01', '1991-01-01', '1992-07-01', '1993-07-01', '1994-07-01',
    '1996-01-01', '1997-07-01', '1999-01-01', '2006-01-01', '2009-01-01',
    '2012-07-01', '2015-07-01', '2017-01-01'))
GPS_EPOCH = datetime(1980, 1, 6, tzinfo=timezone.utc)


def sentences(raw):
    for match in re.finditer(rb'\$([A-Z]{2})(RMC|GGA),([^*\r\n]*)\*([0-9A-Fa-f]{2})', raw):
        checksum = 0
        for byte in match.group(0)[1:-3]:
            checksum ^= byte
        if checksum == int(match[4], 16):
            yield match[2].decode(), match[3].decode('ascii').split(',')


def utc_time(text, date):
    if len(text) < 6:
        raise ValueError('invalid UTC time')
    hour, minute, second = int(text[:2]), int(text[2:4]), float(text[4:])
    if not (0 <= hour < 24 and 0 <= minute < 60 and 0 <= second < 60):
        raise ValueError('invalid UTC time')
    return date + timedelta(hours=hour, minutes=minute, seconds=second)


def coordinate(text, hemisphere, latitude):
    width = 2 if latitude else 3
    if hemisphere not in ('NS' if latitude else 'EW') or len(hemisphere) != 1:
        raise ValueError('invalid hemisphere')
    degrees, minutes = int(text[:width]), float(text[width:])
    value = degrees + minutes / 60
    if not 0 <= minutes < 60 or value > (90 if latitude else 180):
        raise ValueError('invalid coordinate')
    return -value if hemisphere in 'SW' else value


def parse(path):
    messages = list(sentences(Path(path).read_bytes()))
    dated = {}
    records = {}
    for kind, a in messages:
        if kind != 'RMC':
            continue
        try:
            # NMEA two-digit year: 80..99 -> 1980..1999; 00..79 -> 2000..2079.
            year = int(a[8][4:6]); year += 1900 if year >= 80 else 2000
            date = datetime(year, int(a[8][2:4]), int(a[8][:2]), tzinfo=timezone.utc)
            stamp = utc_time(a[0], date)
            tow = int(round(((stamp - GPS_EPOCH).total_seconds() + sum(stamp >= d for d in LEAPS)) * 1000)) % 604800000
            dated[a[0]] = tow
            if a[1] != 'A' or (len(a) > 11 and a[11] in ('N', 'E', 'S')):
                continue
            row = dict.fromkeys(('alt', 'vel_n', 'vel_e', 'vel_d', 'speed', 'heading', 'hacc', 'vacc', 'sacc', 'num_sv'), math.nan)
            row.update(lat=coordinate(a[2], a[3], True), lon=coordinate(a[4], a[5], False))
            if a[6]:
                speed = float(a[6]) * 1852 / 3600
                if not math.isfinite(speed) or speed < 0:
                    continue
                row['speed'] = speed
                if a[7]:
                    heading = float(a[7])
                    if not math.isfinite(heading) or not 0 <= heading <= 360:
                        continue
                    row.update(heading=heading, vel_n=speed * math.cos(math.radians(heading)),
                               vel_e=speed * math.sin(math.radians(heading)))
            records[tow] = row
        except (ValueError, IndexError, OverflowError):
            continue
    for kind, a in messages:
        if kind != 'GGA':
            continue
        try:
            tow = dated[a[0]]
            if tow not in records:
                continue
            if int(a[5]) not in (1, 2, 4, 5):
                records.pop(tow, None)
                continue
            if a[9] == 'M' and math.isfinite(float(a[8])):
                records[tow]['alt'] = float(a[8])
            records[tow]['num_sv'] = int(a[6])
        except (ValueError, IndexError, KeyError):
            continue
    return dict(sorted(records.items()))
