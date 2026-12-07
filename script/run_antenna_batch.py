"""Run the requested large-antenna recording set."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pylib.batch_report import generate_batch

if __name__ == '__main__':
    folder=Path(r'J:\06-log\159-不同天线的测试对比\03-3种天线比较\02-大天线')
    report=generate_batch(sorted(folder.glob('*.zip')),
        ['delay','ephemeris','cno','accuracy','relative','sacc'],
        progress=lambda s:print(s,flush=True))
    print(report,flush=True)
