import unittest
from unittest.mock import patch, mock_open
from types import SimpleNamespace
from pylib.batch_report import detect_flight_phases, phase_label

class FlightPhaseTests(unittest.TestCase):
    def detect(self, states):
        topic=SimpleNamespace(name='flystate_inner_state',data={'timestamp':[i*1000000 for i in range(len(states))],'inner_state':states})
        with patch('builtins.open',mock_open(read_data=b'')), patch('pyulog.ULog',return_value=SimpleNamespace(data_list=[topic])):
            return detect_flight_phases('unused')

    def test_boundaries(self):
        p=self.detect([0,0,4,4,5,0])
        self.assertEqual((p['takeoff_us'],p['landing_us']),(2000000,4000000))
        self.assertEqual([phase_label(t,p) for t in (1999999,2000000,3999999,4000000)],
                         ['起飞前','起飞后未降落','起飞后未降落','降落后'])

    def test_no_landing(self):
        self.assertIsNone(self.detect([0,4,4])['landing_us'])

    def test_no_takeoff(self):
        self.assertIsNone(self.detect([0,1,2])['takeoff_us'])

    def test_multiple_runs_use_last_exit(self):
        p=self.detect([0,4,5,4,4,5])
        self.assertEqual((p['takeoff_us'],p['landing_us']),(1000000,5000000))

if __name__=='__main__': unittest.main()
