"""Exercise the real fungal workflow with local command doubles, no downloads."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(not shutil.which('nextflow'), reason='requires Nextflow')


def executable(path, commands):
    path.write_text('#!/bin/bash\nset -eu\n' + commands)
    path.chmod(0o755)


@pytest.fixture
def project(tmp_path):
    """Keep the pipeline, input paths and parameters fixed across -resume."""
    # Keep projectDir separate from logs, cache and the changing environment.
    # Model an existing work directory whose hash buckets are already present:
    # creating a new bucket changes the workDir mtime and can mask stale reuse.
    for bucket in range(256):
        (tmp_path / 'work' / f'{bucket:02x}').mkdir(parents=True)
    tools = tmp_path / 'pipeline/bin'
    tools.mkdir(parents=True)
    (tools.parent / 'share/RepeatMasker/Libraries/famdb').mkdir(parents=True)
    executable(tools / 'RepeatMasker', 'exit 0\n')
    executable(tools / 'earlGreyLibConstruct', """
mkdir -p earlgrey_out/summaryFiles
printf '>repeat#Unknown\\nACGT\\n' > earlgrey_out/summaryFiles/mock-families.fa
""")
    (tmp_path / 'genome.fa').write_text('>chr_1\nACGTACGT\n')
    (tmp_path / 'pipeline/main.nf').write_text(f"""
include {{ DENOVO_TE_FUNGUS }} from '{ROOT}/subworkflows/local/denovo_te_fungus/main'
workflow {{
    genomes = Channel.of('fungus').map {{ id -> [[id: id], file('genome.fa')] }}
    DENOVO_TE_FUNGUS(genomes, Channel.value([]))
    DENOVO_TE_FUNGUS.out.versions.map {{ it.text.trim() }}
        .collectFile(name: 'versions.yml', storeDir: params.outdir, newLine: true)
}}
""")
    (tmp_path / 'test.config').write_text("""
params {
    skip_hite = true
    skip_starfish = false
    starfish_env = "$launchDir/env"
    conda_cachedir = null
    outdir = "$launchDir/results"
}
process {
    shell = ['/bin/bash', '-euo', 'pipefail']
    withLabel: error_ignore { errorStrategy = 'ignore' }
    withName: 'STARFISH_(PREPARE|ANNOTATE)' {
        publishDir = [path: params.outdir, mode: 'copy', overwrite: true, pattern: '*_starfish']
    }
}
""")
    return tmp_path


def install_starfish(project):
    env = project / 'env'
    for subdir in ['bin', 'db', 'conda-meta']:
        (env / subdir).mkdir(parents=True)
    (env / 'db/YRsuperfamRefs.faa').touch()
    (env / 'db/YRsuperfams.hmm').touch()
    (env / 'conda-meta/starfish-1.1.0-test.json').touch()
    executable(env / 'bin/makeblastdb', 'exit 0\n')
    executable(env / 'bin/starfish', r"""
case "$1" in
    annotate)
        echo gene1 > geneFinder/fungus_tyr.filt.ids
        printf 'fungus_1\ttest\tmRNA\t1\t8\t9\t+\t.\tName=gene1;Target_ID=ref\n' > geneFinder/fungus_tyr.filt.gff ;;
    sketch) printf 'fungus_1\t1\t8\tgene1\ttyr\t+\tneighbourhood\n' > geneFinder/fungus.bed ;;
    insert) exit 0 ;;
    *) exit 1 ;;
esac
""")


def run(project, name, *options):
    trace = project / f'{name}.tsv'
    cmd = ['nextflow', '-C', 'test.config', 'run', 'pipeline/main.nf', '-ansi-log', 'false',
           '-with-trace', str(trace), *options]
    env = dict(os.environ, NXF_DISABLE_CHECK_LATEST='true', NXF_OFFLINE='true')
    result = subprocess.run(cmd, cwd=project, env=env, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=120)
    print(result.stdout)
    assert result.returncode == 0
    with trace.open() as stream:
        return {row['name'].split(':')[-1].split()[0]: row['status']
                for row in csv.DictReader(stream, delimiter='\t')}


def check_report(project, status, count, reason, version):
    results = project / 'results'
    with (results / 'pipeline_info/starfish_summary.tsv').open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    assert rows == [dict(sample='fungus', status=status, captain_count=count, reason=reason)]
    versions = yaml.safe_load((results / 'versions.yml').read_text())
    assert [v['starfish'] for v in versions.values() if 'starfish' in v] == [version]


def test_resume_after_repair(project):
    status = project / 'results/fungus_starfish/status.txt'
    run(project, 'initial')
    assert status.read_text().startswith('skipped: --starfish_env')
    check_report(project, 'skipped', 'NA', f'--starfish_env {project}/env has no bin/starfish', 'not run')
    install_starfish(project)
    repaired = run(project, 'repaired', '-resume')
    assert repaired['EARLGREY'] == repaired['CAT_TE_LIBRARIES'] == 'CACHED'
    assert status.read_text().strip() == 'ok: 1 captains'
    assert repaired['STARFISH_ANNOTATE'] == 'COMPLETED'
    check_report(project, 'ok', '1', '', '1.1.0')
    cached = run(project, 'unchanged', '-resume')
    assert cached['STARFISH_ANNOTATE'] == 'CACHED'
    check_report(project, 'ok', '1', '', '1.1.0')


def test_disabled(project):
    trace = run(project, 'disabled', '--skip_starfish')
    assert not any(name.startswith('STARFISH_') for name in trace)
    check_report(project, 'disabled', 'NA', '--skip_starfish', 'not run')


@pytest.mark.parametrize('command,status,count', [
    ('touch geneFinder/fungus_tyr.filt.ids', 'ok', '0'),
    ('exit 1', 'missing', 'NA'),
])
def test_empty_or_failed_search(project, command, status, count):
    install_starfish(project)
    executable(project / 'env/bin/starfish', command)
    run(project, 'search')
    reason = '' if status == 'ok' else 'No task result'
    check_report(project, status, count, reason, '1.1.0' if status == 'ok' else 'not run')


@pytest.mark.parametrize('reverse', [False, True])
def test_mixed_reports_are_order_independent(project, reverse):
    reports = [
        ('skip', 'skipped: solver unavailable', None),
        ('found', 'ok: 3 captains', '1.1.0'),
        ('empty', 'ok: 0 captains', '1.1.0'),
        ('other', 'ok: 1 captains', '1.2.0'),
        ('missing_status', None, '1.1.0'),
    ]
    events = []
    for sample, status, version in reports:
        (project / sample).mkdir()
        if status:
            (project / sample / 'status.txt').write_text(status + '\n')
        value = repr(version) if version else 'null'
        events.append(f"[[id: '{sample}'], file('{sample}'), {value}]")
    if reverse:
        events.reverse()
    (project / 'pipeline/main.nf').write_text(f"""
include {{ STARFISH_REPORT }} from '{ROOT}/subworkflows/local/denovo_te_fungus/starfish_report'
workflow {{
    ids = Channel.of('skip', 'empty', 'found', 'missing', 'other', 'missing_status')
    STARFISH_REPORT(ids, Channel.of({', '.join(events)}))
    STARFISH_REPORT.out.versions.map {{ it.text }}.collectFile(name: 'versions.yml', storeDir: params.outdir)
}}
""")
    run(project, 'mixed')
    results = project / 'results'
    assert (results / 'pipeline_info/starfish_summary.tsv').read_text().splitlines() == [
        'sample\tstatus\tcaptain_count\treason',
        'empty\tok\t0\t',
        'found\tok\t3\t',
        'missing\tmissing\tNA\tNo task result',
        'missing_status\tmissing\tNA\tMissing or invalid status.txt',
        'other\tok\t1\t',
        'skip\tskipped\tNA\tsolver unavailable',
    ]
    subprocess.run([sys.executable, ROOT / 'tests/check_versions.py', results / 'versions.yml',
                    '--expect-starfish', '1.1.0,1.2.0'], check=True)
