"""校验运行资料的基本完整性。"""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import sys

def verify(directory):
    station = json.loads((directory / 'station.json').read_text(encoding='utf-8'))
    shift = json.loads((directory / 'shift.json').read_text(encoding='utf-8'))
    configs = json.loads((directory / 'calibration.json').read_text(encoding='utf-8'))
    if not station or not shift or len(configs) < 2:
        raise ValueError('缺少设备、班次或标定资料')
    ids = {case['id'] for case in configs}
    if len(ids) != len(configs):
        raise ValueError('标定工况编号重复')
    points = defaultdict(set)
    for cfg in configs:
        if 'initial_asset' in cfg and not (directory / cfg['initial_asset']).is_file():
            raise ValueError(f"初始采样缺失：{cfg['id']}")
    with (directory / 'reference.csv').open(encoding='utf-8', newline='') as source:
        reader = csv.DictReader(source)
        if reader.fieldnames != ['case', 'time_s', 'location', 'value']:
            raise ValueError('测线列名错误')
        for row in reader:
            case = row['case']
            time, location, value = (float(row[k]) for k in reader.fieldnames[1:])
            if case not in ids or not all(map(math.isfinite, [time, location, value])):
                raise ValueError('测线包含未登记工况或无效的数值')
            if (time, location) in points[case]:
                raise ValueError('同工况、同位置、同时刻有重复记录')
            points[case].add((time, location))
    if ids.difference(points) or any(len(p) < 2 for p in points.values()):
        raise ValueError('标定工况的测线缺失')
    print('班次资料已读取；校准工况', len(points), '个，观测点', sum(map(len, points.values())), '条')

if __name__ == '__main__':
    verify(Path(sys.argv[1]))
