"""Protocol checks independent of the local receiver recordings."""
import math
from pathlib import Path
import tempfile
import unittest

from pylib.nmea_navigation import parse as navigation
from pylib.rtcm_cno import decode, parse as observations
from pylib.rtcm_ephemeris import crc24


def nmea(body):
    checksum = 0
    for value in body.encode():
        checksum ^= value
    return f'${body}*{checksum:02X}\r\n'.encode()


def msm(subtype=7, family=107, tow=1000, cnos=(32, 40)):
    # One satellite, two signals/cells. Both signals refer to the same satellite.
    fields = [(family * 10 + subtype, 12), (0, 12), (tow, 30), (0, 19),
              (1 << 63, 64), (3 << 30, 32), (3, 2)]
    fields += [(0, 36 if subtype in (5, 7) else 18)]
    high = subtype in (6, 7)
    fields += [(0, (55 if high else 42) * 2)]
    fields += [(int(cno * (16 if high else 1)), 10 if high else 6) for cno in cnos]
    if subtype in (5, 7):
        fields += [(0, 30)]
    bits = ''.join(format(value, f'0{width}b') for value, width in fields)
    bits += '0' * (-len(bits) % 8)
    payload = int(bits, 2).to_bytes(len(bits) // 8, 'big')
    header = bytes((211, len(payload) >> 8, len(payload) & 255))
    frame = header + payload
    return payload, frame + crc24(frame).to_bytes(3, 'big')


class MixedGnssTests(unittest.TestCase):
    def test_msm_variants_scale_and_bdt(self):
        for subtype in (4, 5, 6, 7):
            payload, _ = msm(subtype=subtype)
            tow, cells = decode(payload)
            self.assertEqual(tow, 1000)
            self.assertEqual(sorted(cells.values()), [32, 40])
            self.assertIsNone(decode(payload[:10]))
        payload, _ = msm(family=112, tow=604799000)
        self.assertEqual(decode(payload)[0], 13000)

    def test_crc_rejection_and_satellite_deduplication(self):
        _, frame = msm(cnos=(32.5, 40.25))
        bad = frame[:-1] + bytes((frame[-1] ^ 1,))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'mixed.log'
            path.write_bytes(b'noise' + bad + frame)
            data, stats = observations(path)
        self.assertEqual(stats['checksum_errors'], 1)
        self.assertEqual(stats['msm_frames'], 1)
        self.assertEqual(data[1000]['satellite_count'], 1)
        self.assertEqual(data[1000]['mean_cno'], 40.25)
        self.assertTrue(math.isnan(data[1000]['used_count']))

    def test_nmea_week_time_fields_and_missing_velocity(self):
        raw = nmea('GNRMC,100832.40,A,3017.02333,N,12000.85461,E,1.000,,081226,,,A,V')
        raw += nmea('GNGGA,100832.40,3017.02333,N,12000.85461,E,1,07,0.7,3.8,M,,M,,')
        raw += b'$GNRMC,100832.50,A,3017.02333,N,12000.85461,E,1.000,90,081226,,,A,V*00\r\n'
        raw += nmea('GNRMC,100832.60,V,,,,,,,081226,,,N,V')
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'nmea.log'
            path.write_bytes(raw)
            data = navigation(path)
        self.assertEqual(list(data), [209330400])
        row = data[209330400]
        self.assertAlmostEqual(row['lat'], 30 + 17.02333 / 60)
        self.assertAlmostEqual(row['lon'], 120 + .85461 / 60)
        self.assertAlmostEqual(row['speed'], 1852 / 3600)
        self.assertEqual(row['alt'], 3.8)
        self.assertEqual(row['num_sv'], 7)
        self.assertTrue(all(math.isnan(row[k]) for k in ('vel_n', 'vel_e', 'vel_d', 'sacc')))


if __name__ == '__main__':
    unittest.main()
