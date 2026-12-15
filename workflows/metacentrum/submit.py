#!/usr/bin/env python3
"""Submit original, unmodified PBS scripts with afterok dependencies.

Dry-run by default; --submit performs qsub. Requires the original dataset
layout at --project and its project-specific .venv/tools.
"""
import argparse
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / 'scripts'
SCRIPT_PATHS = {
    'qc.sh': 'assembly_qc/qc.sh',
    'pangenome_ref.sh': 'graph_construction/pangenome_ref.sh',
    'pggb.sh': 'graph_construction/pggb.sh',
    'pangenome_longread_index.sh': 'graph_construction/pangenome_longread_index.sh',
    'graph_stats.sh': 'graph_analysis/graph_stats.sh',
    'compare_refs.sh': 'graph_analysis/compare_refs.sh',
    'compare_tools.sh': 'graph_analysis/compare_tools.sh',
    'pansketch_compare.sh': 'graph_analysis/pansketch_compare.sh',
    'pansketch_control.sh': 'graph_analysis/pansketch_control.sh',
    'pansketch_figures.sh': 'graph_analysis/pansketch_figures.sh',
    '01_short_read_qc.sh': 'read_processing/illumina/01_short_read_qc.sh',
    '02_short_read_trim_qc.sh': 'read_processing/illumina/02_short_read_trim_qc.sh',
    'illumina_sekvencie/03_fastqc_trimmed.sh': 'read_processing/illumina/03_fastqc_trimmed.sh',
    'nanopore_sekvencie/01_nanopore_qc_filter.sh': 'read_processing/nanopore/01_nanopore_qc_filter.sh',
    'long_read_stats.sh': 'read_processing/nanopore/long_read_stats.sh',
    '03a_short_read_map_pangenome.sh': 'read_mapping/illumina/03a_short_read_map_pangenome.sh',
    '03b_short_read_map_linear.sh': 'read_mapping/illumina/03b_short_read_map_linear.sh',
    '04_short_read_mapping_stats.sh': 'read_mapping/illumina/04_short_read_mapping_stats.sh',
    'pangenome_pggb_giraffe.sh': 'read_mapping/illumina/pangenome_pggb_giraffe.sh',
    'graphaligner.sh': 'read_mapping/nanopore/graphaligner.sh',
    'longread_mapping_stats.sh': 'read_mapping/nanopore/longread_mapping_stats.sh',
    'map_long_linear_ref.sh': 'read_mapping/nanopore/map_long_linear_ref.sh',
    'pangenome_mapping_longreads.sh': 'read_mapping/nanopore/pangenome_mapping_longreads.sh',
    '05a_short_read_variant_call_pangenome.sh': 'variant_analysis/illumina/05a_short_read_variant_call_pangenome.sh',
    '05b_short_read_variant_call_linear.sh': 'variant_analysis/illumina/05b_short_read_variant_call_linear.sh',
    '06_short_read_variant_comparison.sh': 'variant_analysis/illumina/06_short_read_variant_comparison.sh',
    'vcf_short_filter_stats.sh': 'variant_analysis/illumina/vcf_short_filter_stats.sh',
    'vg_call_nanopore.sh': 'variant_analysis/nanopore/vg_call_nanopore.sh',
    'variant_call_long_linear.sh': 'variant_analysis/nanopore/variant_call_long_linear.sh',
    'variant_call_long_linear_fixed.sh': 'variant_analysis/nanopore/variant_call_long_linear_fixed.sh',
    'variant_comparison_nanopore.sh': 'variant_analysis/nanopore/variant_comparison_nanopore.sh',
    'vcf_long_filter_stats.sh': 'variant_analysis/nanopore/vcf_long_filter_stats.sh',
    'vcf_long_filter_stats2.sh': 'variant_analysis/nanopore/vcf_long_filter_stats2.sh',
}

# Each step lists its script, dependencies, and hardcoded external inputs.
STEPS = {
    'qc': ('qc.sh', []),
    'cactus': ('pangenome_ref.sh', ['qc']),
    'pggb_chr1': ('pggb.sh', ['qc']),
    'pggb_chr2': ('pggb.sh', ['qc']),
    'pggb_chr3': ('pggb.sh', ['qc']),
    'pggb_chr4': ('pggb.sh', ['qc']),
    'pggb_chr5': ('pggb.sh', ['qc']),
    'pggb_combine': ('pggb.sh', ['pggb_chr1','pggb_chr2','pggb_chr3','pggb_chr4','pggb_chr5']),
    'graph_stats': ('graph_stats.sh', ['cactus']),
    'illumina_qc': ('01_short_read_qc.sh', []),
    'illumina_trim': ('02_short_read_trim_qc.sh', ['illumina_qc']),
    'map_graph': ('03a_short_read_map_pangenome.sh', ['illumina_trim','cactus']),
    'map_linear': ('03b_short_read_map_linear.sh', ['illumina_trim']),
    'mapping_stats': ('04_short_read_mapping_stats.sh', ['map_graph','map_linear']),
    'call_graph': ('05a_short_read_variant_call_pangenome.sh', ['map_graph']),
    'call_linear': ('05b_short_read_variant_call_linear.sh', ['map_linear']),
    'compare_variants': ('06_short_read_variant_comparison.sh', ['call_graph','call_linear']),
    'nanopore_qc': ('nanopore_sekvencie/01_nanopore_qc_filter.sh', []),
    'nanopore_graph_map': ('graphaligner.sh', ['nanopore_qc', 'cactus']),
    'nanopore_linear_map': ('map_long_linear_ref.sh', ['nanopore_qc']),
    'nanopore_mapping_stats': ('longread_mapping_stats.sh', ['nanopore_graph_map', 'nanopore_linear_map']),
    'nanopore_graph_call': ('vg_call_nanopore.sh', ['nanopore_graph_map']),
    'nanopore_graph_filter': ('vcf_long_filter_stats.sh', ['nanopore_graph_call']),
    'nanopore_linear_call': ('variant_call_long_linear_fixed.sh', ['nanopore_linear_map']),
    'nanopore_variant_comparison': ('variant_comparison_nanopore.sh', ['nanopore_graph_filter', 'nanopore_linear_call']),
}
# Complete workflows can be large. Optional steps are intentionally opt-in.
DEFAULT = ['qc','cactus','graph_stats','illumina_qc','illumina_trim','map_graph',
           'map_linear','mapping_stats','call_graph','call_linear','compare_variants']
NANOPORE = ['nanopore_qc', 'nanopore_graph_map', 'nanopore_linear_map',
            'nanopore_mapping_stats', 'nanopore_graph_call', 'nanopore_graph_filter',
            'nanopore_linear_call', 'nanopore_variant_comparison']
PGGB = ['pggb_chr1','pggb_chr2','pggb_chr3','pggb_chr4','pggb_chr5','pggb_combine']


def plan(targets):
    ordered = []
    def visit(step):
        if step in ordered: return
        for dep in STEPS[step][1]: visit(dep)
        ordered.append(step)
    for t in targets: visit(t)
    return ordered


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project', type=Path, default=Path('/storage/plzen1/home/pavlinap/tymovy_projekt'))
    p.add_argument('--nanopore-only', action='store_true', help='Plan ONT branch using existing pangenome (dry run unless --submit)')
    p.add_argument('--with-nanopore', action='store_true', help='Include ONT branch in full plan')
    p.add_argument('--illumina-only', action='store_true', help='Schedule the six Illumina stages using an already-built graph and reference')
    p.add_argument('--submit', action='store_true', help='Actually submit PBS jobs (otherwise dry-run)')
    p.add_argument('--with-pggb', action='store_true', help='Add per-chromosome PGGB construction')
    p.add_argument('--target', choices=list(STEPS), action='append', help='Build only selected target(s) plus dependencies')
    p.add_argument('--record', type=Path, default=Path('submitted_jobs.json'))
    a = p.parse_args()
    if a.illumina_only and (a.with_pggb or a.with_nanopore or a.nanopore_only):
        p.error('--illumina-only cannot be combined with --with-pggb/--with-nanopore/--nanopore-only')
    if a.nanopore_only and (a.with_pggb or a.with_nanopore or a.illumina_only):
        p.error('--nanopore-only cannot be combined with --with-pggb/--with-nanopore/--illumina-only')
    if a.target:
        targets = a.target
    elif a.nanopore_only:
        targets = NANOPORE
    elif a.illumina_only:
        targets = ['illumina_qc','illumina_trim','map_graph','map_linear',
                   'mapping_stats','call_graph','call_linear','compare_variants']
    else:
        targets = DEFAULT + (PGGB if a.with_pggb else []) + (NANOPORE if a.with_nanopore else [])
    order = plan(targets)
    if a.nanopore_only and not a.target:
        order = [x for x in order if x not in {'qc','cactus','graph_stats'}]
        needed = ['pangenome/athal.gbz', 'pangenome/athal.gfa.gz', 'Col0_nuclear.fna']
        missing = [x for x in needed if not (a.project / x).is_file()]
        if missing: p.error('Missing prebuilt Nanopore inputs: ' + ', '.join(missing))
    # --illumina-only assumes the Cactus graph already exists; skip its build dependency.
    if a.illumina_only and not a.target:
        order = [x for x in order if x not in {'qc','cactus','graph_stats'}]
        needed = ['pangenome_ref_Col0/athal.gbz', 'pangenome_ref_Col0/athal.dist',
                  'pangenome_ref_Col0/athal.shortread.withzip.min',
                  'pangenome_ref_Col0/athal.shortread.zipcodes', 'Col0_nuclear.fna']
        missing = [x for x in needed if not (a.project / x).is_file()]
        if missing: p.error('Missing prebuilt Illumina inputs: ' + ', '.join(missing))
    if not a.project.is_dir(): p.error(f'Project directory does not exist: {a.project}')
    if not (a.project/'.venv/bin/activate').exists():
        p.error('Missing expected project .venv/bin/activate')
    ids = {}
    # Keep original scientific sources byte-identical; some contain known runtime defects.
    if a.submit and set(NANOPORE).intersection(order):
        p.error('Nanopore scripts contain unresolved cleanup and GAM-path defects; '
                'submission is disabled until fixed workflow adapters are validated.')
    if a.submit and a.record.exists():
        p.error(f'Record already exists: {a.record}. Choose another --record to avoid losing job IDs.')
    for step in order:
        script, deps = STEPS[step]
        source = SCRIPTS / SCRIPT_PATHS[script]
        if not source.is_file(): p.error(f'Missing original script: {source}')
        cmd = ['qsub', '-d', str(a.project)]  # Explicitly set PBS working directory
        deps = [d for d in deps if d in order]
        if deps:
            if a.submit: cmd.extend(['-W', 'depend=afterok:' + ':'.join(ids[d] for d in deps)])
            else: cmd.extend(['-W','depend=afterok:' + ':'.join(deps)])
        vars = []
        if step.startswith('pggb_chr'): vars.append('CHR=Chr'+step[-1])
        if step == 'pggb_combine': vars.append('MODE=combine')
        if step == 'cactus': vars.append('REF=Col0')
        if step == 'graph_stats': vars.append('PG=pangenome_ref_Col0')
        if vars: cmd.extend(['-v', ','.join(vars)])
        cmd.append(str(source))
        if not a.submit:
            print(f'{step:20}  '+ ' '.join(cmd))
            ids[step] = f'DRYRUN_{step}'
        else:
            result = subprocess.run(cmd, cwd=a.project, text=True, capture_output=True)
            if result.returncode:
                raise SystemExit(f'Submission failed at {step}: {result.stderr}\nPreviously submitted: {ids}')
            jobid = result.stdout.strip()
            if not re.match(r'^\d+(?:\[\])?\.[\w.-]+$', jobid):
                raise SystemExit(f'Unexpected PBS job ID for {step}: {jobid!r}')
            ids[step] = jobid
            print(f'{step:20}  {jobid}')
            a.record.write_text(json.dumps(ids, indent=2)+'\n')
    if not a.submit: print('\nDRY RUN ONLY: pass --submit to actually schedule jobs.')

if __name__ == '__main__': main()
