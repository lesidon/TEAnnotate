"""Verify shared assets in both entry points with the bundled Nextflow stubs."""
import csv
import os
from pathlib import Path
import shutil
import subprocess

import pytest


ROOT = Path(__file__).resolve().parents[2]
GENOME = ROOT / 'tests/test_data/zymoseptoria_tritici_chr21.fa.gz'
pytestmark = pytest.mark.skipif(not shutil.which('nextflow'), reason='requires Nextflow')


def run_stub(directory, entry, *args):
    config = directory / 'stub.config'
    config.write_text("executor.pollInterval = '1 sec'\n")
    result = subprocess.run(
        ['nextflow', 'run', entry, '-profile', 'test', '-c', config, '-stub',
         '-ansi-log', 'false', '--outdir', 'results', *args],
        cwd=directory, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        env=dict(os.environ, NXF_DISABLE_CHECK_LATEST='true'), timeout=240,
    )
    assert result.returncode == 0, result.stdout
    assert 'is useless when applied to a value channel' not in result.stdout
    trace, = (directory / 'results/pipeline_info').glob('execution_trace_*.txt')
    with trace.open() as stream:
        return [row['name'].split(':')[-1] for row in csv.DictReader(stream, delimiter='\t')
                if row['status'] == 'COMPLETED']


@pytest.mark.parametrize('enabled', [True, False])
def test_shared_inputs_reach_each_sample_once(tmp_path, enabled):
    sheet = tmp_path / 'samples.csv'
    sheet.write_text(f'sample,genome,organism_type\nb,{GENOME},fungus\na,{GENOME},fungus\n')
    flags = [] if enabled else ['--skip_hite', '--skip_starfish', '--evidence_gate', 'off']
    tasks = run_stub(tmp_path, ROOT, '--input', sheet, *flags)
    for shared in ('HITE_LTRDETECTOR', 'PFAM_FETCH'):
        assert sum(name.split()[0] == shared for name in tasks) == int(enabled)
    for step in ('HITE', 'TE_EVIDENCE', 'STARFISH_ANNOTATE', 'FINAL_LIBRARY'):
        expected = ['a', 'b'] if enabled or step == 'FINAL_LIBRARY' else []
        assert sorted(name for name in tasks if name.split()[0] == step) == [
            f'{step} ({sample})' for sample in expected
        ]
    summary = tmp_path / 'results/pipeline_info/starfish_summary.tsv'
    fields = 'stub\tNA\t' if enabled else 'disabled\tNA\t--skip_starfish'
    assert summary.read_text().splitlines()[1:] == [f'{s}\t{fields}' for s in ('a', 'b')]


def test_reclassify_existing_library_with_pfam(tmp_path):
    tasks = run_stub(tmp_path, ROOT / 'run_reclassify.nf', '--input', ROOT / 'tests/stub/user_library.fa',
                     '--id', 'recheck', '--organism_type', 'fungus', '--genome', GENOME)
    for name in ('PFAM_FETCH', 'TE_EVIDENCE (recheck)', 'FINAL_LIBRARY (recheck)'):
        assert tasks.count(name) == 1
