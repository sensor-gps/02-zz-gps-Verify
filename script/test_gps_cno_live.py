"""Run with: python -m unittest discover -s script -p test_*.py"""
import math
from pathlib import Path
import struct
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gps_cno_live import Measurements, export_csv, import_csv
from pylib.cno_analysis import SatelliteStream, parse, decode_satellites


def frame(tow=1000, mid=0x35, used=True, cnos=(30, 40, 0)):
    payload = bytearray(8 + 12 * len(cnos))
    struct.pack_into('<I', payload, 0, tow)
    payload[4 if mid == 0x30 else 5] = len(cnos)
    if mid == 0x35:
        payload[4] = 1
    for i, cno in enumerate(cnos):
        b = 8 + i * 12
        if mid == 0x35:
            payload[b:b+3] = bytes((0, i+1, cno))
            struct.pack_into('<I', payload, b+8, 8 if used else 0)
        else:
            payload[b:b+3] = bytes((i, i+1, 1 if used else 0))
            payload[b+4] = cno
    body = struct.pack('<BBH', 1, mid, len(payload)) + payload
    a = b = 0
    for value in body:
        a = (a + value) & 255
        b = (b + a) & 255
    return b'\xb5\x62' + body + bytes((a, b))


class CnoLiveTests(unittest.TestCase):
    def test_nav_sig_offsets_used_flags_and_satellite_deduplication(self):
        payload = bytearray(8 + 16 * 5)
        struct.pack_into('<I', payload, 0, 2000)
        payload[5] = 5
        # Same SV in two constellations remains distinct; unused signals excluded.
        for i, (gnss, sv, cno, flags) in enumerate(((0,1,30,8),(0,1,42,16),
                (0,1,55,0),(3,1,20,32),(0,2,0,8))):
            pos = 8 + i * 16
            payload[pos:pos+4] = bytes((gnss, sv, i, 0))
            struct.pack_into('<h', payload, pos+4, -123)
            payload[pos+6] = cno
            struct.pack_into('<H', payload, pos+10, flags)
        tow, row = decode_satellites(0x43, payload)
        self.assertEqual(tow, 2000)
        self.assertEqual((row['tracked_count'], row['used_count'], row['cno_count']), (3,3,2))
        self.assertEqual(row['mean_cno'], 31)
        self.assertIsNone(decode_satellites(0x43, payload[:-1]))
        payload[4] = 1
        self.assertIsNone(decode_satellites(0x43, payload))
        payload[4] = 0
        body = struct.pack('<BBH',1,0x43,len(payload)) + payload
        a = b = 0
        for v in body:
            a = (a+v) & 255; b = (b+a) & 255
        sig = bytes((181,98)) + body + bytes((a,b))
        bad = sig[:-1] + bytes((sig[-1]^1,))
        decoder = SatelliteStream()
        decoded = []
        for byte in bad + sig:
            decoded.extend(decoder.feed(bytes((byte,))))
        self.assertEqual(decoded, [(tow,row)])
        self.assertEqual(decoder.stats['sig_frames'],1)
        self.assertEqual(decoder.stats['checksum_errors'],1)
        store = Measurements()
        store.add(tow,row,received=1.)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'sig.csv'
            export_csv(path,store.rows)
            self.assertEqual(import_csv(path),store.rows)
            path = Path(folder)/'mixed.ubx'
            path.write_bytes(sig + frame(tow=2000,cnos=(50,)) + sig)
            data, stats = parse(path)
        self.assertEqual(data[2000]['source'],'NAV-SAT')
        self.assertEqual(data[2000]['mean_cno'],50)
        self.assertEqual(stats['sig_frames'],2)

    def test_fragmentation_checksum_and_mean(self):
        bad = bytearray(frame())
        bad[-1] ^= 1
        raw = b'$GPGGA,noise\r\n' + bytes(bad) + frame()
        decoder = SatelliteStream()
        rows = []
        for value in raw:
            rows.extend(decoder.feed(bytes((value,))))
        self.assertEqual(len(rows), 1)
        row = rows[0][1]
        self.assertEqual((row['tracked_count'], row['used_count'], row['cno_count']), (3, 3, 2))
        self.assertEqual(row['mean_cno'], 35.)
        self.assertEqual(decoder.stats['checksum_errors'], 1)

    def test_source_precedence_and_no_fix(self):
        store = Measurements()
        decoder = SatelliteStream()
        for tow, row in decoder.feed(frame(mid=0x30) + frame(used=False) + frame(mid=0x30)):
            store.add(tow, row, received=10.)
        self.assertEqual(len(store.rows), 1)
        self.assertEqual(store.rows[0]['source'], 'NAV-SAT')
        self.assertEqual(store.rows[0]['used_count'], 0)
        self.assertTrue(math.isnan(store.rows[0]['mean_cno']))
        store.new_session()
        tow, row = SatelliteStream().feed(frame())[0]
        store.add(tow, row, received=20.)
        self.assertEqual(len(store.rows), 2)
        self.assertGreater(store.rows[-1]['elapsed_s'], store.rows[0]['elapsed_s'])

    def test_csv_roundtrip_and_validation(self):
        store = Measurements()
        for tow, row in SatelliteStream().feed(frame() + frame(tow=2000, used=False)):
            store.add(tow, row, received=tow / 1000)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'data.csv'
            export_csv(path, store.rows)
            rows = import_csv(path)
            self.assertEqual(rows[0], store.rows[0])
            self.assertTrue(math.isnan(rows[1]['mean_cno']))
            self.assertEqual(rows[1]['used_count'], 0)
            invalid = dict(store.rows[0], used_count=1000)
            export_csv(path, [invalid])
            with self.assertRaisesRegex(ValueError, '2'):
                import_csv(path)

    def test_stream_and_file_equivalence(self):
        raw = frame(mid=0x30, cnos=(5,)) + frame(cnos=(45,)) + frame(mid=0x30)
        raw += frame(tow=2000, used=False) + frame(tow=3000, cnos=(0,))
        store = Measurements()
        for tow, row in SatelliteStream().feed(raw):
            store.add(tow, row, received=1.)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'data.ubx'
            path.write_bytes(raw)
            records, _ = parse(path)
        live = {r['itow_ms']: r for r in store.rows if r['used_count'] > 0}
        self.assertEqual(set(live), set(records))
        for tow, row in records.items():
            for key, value in row.items():
                if isinstance(value, float) and math.isnan(value):
                    self.assertTrue(math.isnan(live[tow][key]))
                else:
                    self.assertEqual(live[tow][key], value)


if __name__ == '__main__':
    unittest.main()
