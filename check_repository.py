#!/usr/bin/env python3
"""Offline source-integrity and workflow syntax checks (not execution tests)."""
import csv
import hashlib
import json
import py_compile
from pathlib import Path
root = Path(__file__).resolve().parents[1]
with (root/'scripts/MANIFEST.csv').open(newline='') as f:
    rows = list(csv.DictReader(f))
assert rows, 'No selected sources'
for row in rows:
    f = root/row['relative_path']
    assert f.is_file(), f
    assert hashlib.sha256(f.read_bytes()).hexdigest() == row['sha256'], f
py_compile.compile(str(root/'workflows/metacentrum/submit.py'), doraise=True)
json.loads((root/'workflows/terra/inputs.template.json').read_text())
try:
    import yaml
except ImportError:
    print('WARN: PyYAML unavailable: Galaxy YAML not parsed')
else:
    wf = yaml.safe_load((root/'workflows/galaxy/arabidopsis_workflow.gxwf.yml').read_text())
    assert wf['class'] == 'GalaxyWorkflow'
print(f'OK: {len(rows)} selected source files match SHA-256 manifest; Python and JSON valid')
