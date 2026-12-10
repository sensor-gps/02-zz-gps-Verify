"""Regression checks for mixed UM760 logs with missing RMC course."""
import math
import struct
import tempfile
import unittest
from pathlib import Path

from gps_delay_analyzer import read_gps_records
from pylib.rtcm4074_navigation import decode, parse
from pylib.rtcm_ephemeris import crc24
from script.test_mixed_gnss import nmea


def receiver(tow=209330400, quality=1):
    body = bytearray(160)
    struct.pack_into('>HI', body, 1, 2448, tow)
    body[7] = 12
    struct.pack_into('>qqii', body, 8, 120 * 2**32, 30 * 2**32, 3800, -0x80000000)
    body[56] = quality
    struct.pack_into('>iiiiH', body, 57, -51, 118, -157, 129, 0xffff)
    struct.pack_into('>III', body, 85, 300, 400, 600)
    struct.pack_into('>III', body, 113, 30, 40, 120)
    return bytes.fromhex('fea0ff') + body


def frame(payload):
    raw = bytes((211, len(payload) >> 8, len(payload) & 255)) + payload
    return raw + crc24(raw).to_bytes(3, 'big')


class Rtcm4074Tests(unittest.TestCase):
    def test_velocity_survives_missing_course_and_up_becomes_down(self):
        rmc = nmea('GNRMC,100832.40,A,3017.02333,N,12000.85461,E,1.000,,081226,,,A,V')
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'mixed.log'
            path.write_bytes(rmc + frame(receiver()))
            row = read_gps_records(path)[209330400]
        self.assertEqual((row['vel_e'], row['vel_n'], row['vel_d']), (-.051, .118, .157))
        self.assertTrue(math.isnan(row['heading']))
        self.assertEqual((row['lat'], row['lon'], row['alt']), (30, 120, 3.8))
        self.assertAlmostEqual(row['hacc'], .5)
        self.assertAlmostEqual(row['sacc'], .13)

    def test_invalid_fields_remain_missing_without_losing_other_fields(self):
        payload = bytearray(receiver())
        struct.pack_into('>i', payload, 3 + 57, -0x80000000)
        struct.pack_into('>I', payload, 3 + 113, 0xffffffff)
        _, row = decode(payload)
        self.assertTrue(math.isnan(row['vel_e']))
        self.assertTrue(math.isnan(row['sacc']))
        self.assertEqual(row['vel_n'], .118)

    def test_crc_corruption_truncation_and_resynchronization(self):
        bad = bytearray(frame(receiver(1000)))
        bad[-1] ^= 1
        raw = b'$unfinished NMEA' + bytes(bad) + b'\xd3\x03\xff' + frame(receiver(1100))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'mixed.log'
            path.write_bytes(raw)
            self.assertEqual(list(parse(path)), [1100])

    def test_quality_time_coordinates_and_fix_filter(self):
        self.assertIsNone(decode(receiver(quality=0)))
        self.assertIsNone(decode(receiver(quality=3)))
        self.assertIsNone(decode(receiver(tow=604800000)))
        self.assertIsNone(decode(receiver()[:100]))
        self.assertIsNone(decode(receiver(quality=6), exact_fix=3))
        self.assertIsNotNone(decode(receiver(quality=6), exact_fix=4))
        payload = bytearray(receiver())
        struct.pack_into('>q', payload, 3 + 8, -0x8000000000000000)
        self.assertIsNone(decode(payload))

    def test_plain_nmea_still_works(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'nmea.log'
            path.write_bytes(nmea('GNRMC,100832.40,A,3017.02333,N,12000.85461,E,1.000,90,081226,,,A,V'))
            row = read_gps_records(path)[209330400]
            self.assertAlmostEqual(row['vel_e'], 1852 / 3600)


if __name__ == '__main__':
    unittest.main()
