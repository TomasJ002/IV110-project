#!/usr/bin/env python3
"""Static workflow wiring assertions; NOT scientific execution validation."""
import ast
from pathlib import Path
root = Path(__file__).resolve().parents[1]
py = root / 'workflows/metacentrum/submit.py'
ns = {"__file__": str(py), "__name__": "iv110_check"}
exec(compile(ast.parse(py.read_text()),str(py),'exec'),ns)
required = ['nanopore_qc','nanopore_graph_map','nanopore_linear_map',
            'nanopore_mapping_stats','nanopore_graph_call',
            'nanopore_graph_filter','nanopore_linear_call','nanopore_variant_comparison']
assert set(required) <= set(ns['STEPS'])
ordered = ns['plan'](['nanopore_variant_comparison','nanopore_mapping_stats'])
for step in ordered:
    for dep in ns['STEPS'][step][1]:
        assert ordered.index(dep) < ordered.index(step)
for step in required:
    src = ns['STEPS'][step][0]
    assert (root/'scripts'/ns['SCRIPT_PATHS'][src]).is_file(), src
wdl = (root/'workflows/terra/arabidopsis_reads.wdl').read_text()
for task in ['NanoFilterLongReads','NanoLongReadQC','NanoMapGraph','NanoMapLinear',
             'NanoMappingStatistics','NanoCallGraph','NanoCallLinear','NanoCompareVariantCounts']:
    assert f'task {task} ' in wdl
try:
    import yaml
except ImportError:
    print('WARN: PyYAML missing: skipping Galaxy parse')
else:
    galaxy = yaml.safe_load((root/'workflows/galaxy/arabidopsis_workflow.gxwf.yml').read_text())
    assert galaxy['class']=='GalaxyWorkflow'
    assert len(galaxy['steps'])>=17
    assert 'nanopore_compare_variant_counts' in galaxy['steps']
print('OK: static Nanopore dependency/source/YAML checks')

# One entry-point workflow per platform; optional scientific branches within it.
assert not (root/'workflows/terra/arabidopsis_nanopore.wdl').exists()
assert not (root/'workflows/galaxy/arabidopsis_nanopore.gxwf.yml').exists()
assert 'workflow ArabidopsisReadAnalysis {' in wdl
assert 'if (run_illumina)' in wdl and 'if (run_nanopore)' in wdl
assert 'nanopore_qc' in galaxy['steps']
