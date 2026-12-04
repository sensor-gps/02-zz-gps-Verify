"""Nested ZIP pairing and failure isolation regression checks."""
import io
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pylib.batch_report import extract_flight, generate_batch, grouped_tables


def nested(files):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w') as z:
        for name, content in files:
            z.writestr(name, content)
    return buffer.getvalue()


class BatchTests(unittest.TestCase):
    def test_accuracy_groups_collect_same_metric_across_flights(self):
        sections = grouped_tables(('GPS', '指标', 'RMSE'), [
            ('flight1', 'GPS1', '北向', 1), ('flight1', 'GPS1', '东向', 2),
            ('flight2', 'GPS1', '北向', 3), ('flight2', 'GPS1', '东向', 4)], True)
        self.assertEqual(sections[0], '### 北向')
        self.assertIn('| flight1 | GPS1 | 北向 | 1 |', sections[1])
        self.assertIn('| flight2 | GPS1 | 北向 | 3 |', sections[1])
        self.assertNotIn('东向', sections[1])
        self.assertEqual(sections[2], '### 东向')

    def make_flight(self, folder, truth='ffc_data_log.ulg.zip', gps_files=None):
        target = Path(folder) / 'flight.zip'
        with zipfile.ZipFile(target, 'w') as z:
            z.writestr('wrapped/gps_log.ubx.zip', nested(gps_files or [('nested/raw.ubox', b'ubx')]))
            z.writestr('wrapped/ffc_log/' + truth, nested([('nested/truth', b'ULog\x01\x12\x35more')]))
        return target

    def test_supported_truth_names_and_arbitrary_payload_names(self):
        with tempfile.TemporaryDirectory() as folder:
            for name in ('ffc_data_log.ulg.zip', 'ffc_data_log.ulog.zip'):
                result = extract_flight(self.make_flight(folder, name), Path(folder) / 'out')
                self.assertEqual(Path(result['gps'][0]).read_bytes(), b'ubx')
                self.assertTrue(Path(result['truth'][0]).read_bytes().startswith(b'ULog'))

    def test_multiple_payloads_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            archive = self.make_flight(folder, gps_files=[('a', b'a'), ('b', b'b')])
            with self.assertRaisesRegex(ValueError, '2'):
                extract_flight(archive, Path(folder) / 'out')

    def test_member_paths_cannot_escape_destination(self):
        with tempfile.TemporaryDirectory() as folder:
            archive = self.make_flight(folder, gps_files=[('../../escaped.ubx', b'data')])
            result = extract_flight(archive, Path(folder) / 'out')
            self.assertTrue(Path(result['gps'][0]).is_relative_to(Path(folder) / 'out'))
            self.assertFalse((Path(folder) / 'escaped.ubx').exists())

    def test_bad_flight_does_not_prevent_next_flight(self):
        with tempfile.TemporaryDirectory() as folder:
            good = self.make_flight(folder)
            bad = Path(folder) / 'bad.zip'
            bad.write_bytes(b'invalid zip')
            def fake_generate(selected, gps_paths, **kwargs):
                kwargs['result_sink']['delay'] = {'status': '成功', 'tables': [(['lag'], [(30,)])]}
                path = Path(kwargs['output']) / 'detail.md'
                path.write_text('detail')
                return path
            with patch('pylib.batch_report.generate', side_effect=fake_generate) as mocked:
                report = generate_batch([bad, good, good], ['delay'], output=Path(folder) / 'reports')
            self.assertEqual(mocked.call_count, 1)
            self.assertIn('002_flight', report.read_text(encoding='utf-8-sig'))
            self.assertIn('| 002_flight | 30 |', report.read_text(encoding='utf-8-sig'))


if __name__ == '__main__':
    unittest.main()
