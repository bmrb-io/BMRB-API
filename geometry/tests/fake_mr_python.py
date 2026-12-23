#!/usr/bin/env python3
""" Stands in for a Python with wwpdb.utils.nmr (Settings.mr_python): takes mr_worker.py's arguments and
"converts" any file for 1L2Y to its nmr_data fixture. The .mr file's text says what else to do:
"stray" outside a comment: converts nothing, as the parser does with text it doesn't expect; "sleep": takes
too long; "crash": dies; "wrong": gives restraints that the models don't satisfy; "unlucky": the same, unless its
hash seed is 1. """

import gzip
import json
import os
import re
import sys
import time
from pathlib import Path

FIXTURE = Path(__file__).resolve().parent / 'data' / 'h-restraints' / '1l2y_nmr-data.str.gz'


def main() -> None:
    arguments = sys.argv[3:]  # after the options and mr_worker.py
    if arguments == ['--version']:
        print(os.environ.get('FAKE_MR_VERSION', '0.1'))
        return
    directory, components, name = Path(arguments[0]), Path(arguments[1]), arguments[2]
    assert (components / 'T' / 'TRP' / 'TRP.cif').read_text().startswith('data_TRP')
    assert (directory / (name + '.cif')).read_text().startswith('data_')
    text = (directory / (name + '.mr')).read_text()
    if 'crash' in text:
        os.abort()
    if 'sleep' in text:
        time.sleep(60)
    report = {'error': None, 'warning': {'unsupported_mr_data': [{'description': 'line 1\nline 2'}]}}
    (directory / 'log.json').write_text(json.dumps(report))
    if not re.search(r'^(?!\s*#).*stray', text, re.M):
        star = gzip.decompress(FIXTURE.read_bytes()).decode()
        if 'wrong' in text or 'unlucky' in text and os.environ['PYTHONHASHSEED'] != '1':
            # Distance_upper_bound_val, the 22nd column of 35
            star = '\n'.join(' '.join(fields[:21] + ['0.1'] + fields[22:]) if len(fields) == 35 else line
                             for line in star.split('\n') for fields in [line.split()])
        (directory / 'out.str').write_text(star)
    (directory / 'worker.json').write_text(json.dumps({'ok': False, 'error': None, 'seconds': 0.1}))


if __name__ == '__main__':
    main()
