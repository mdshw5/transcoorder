import shutil
from pathlib import Path

import pytest

from transcoorder.cli import main as cli_main

DATA = Path(__file__).parent / 'data'


@pytest.fixture(scope='session')
def data_dir(tmp_path_factory):
    """Copy the fixtures so the CLI's .db/.fai files stay out of the tree."""
    directory = tmp_path_factory.mktemp('cli-data')
    for name in ('genome.fa', 'transcripts.gtf', 'exons_only.gtf',
                 'reads.sam'):
        shutil.copy(str(DATA / name), str(directory / name))
    return directory


def test_cli_end_to_end(data_dir, tmp_path):
    out = tmp_path / 'out.sam'
    cli_main([
        str(data_dir / 'transcripts.gtf'),
        str(data_dir / 'reads.sam'),
        str(data_dir / 'genome.fa'), '-o', str(out)
    ])
    records = [line for line in out.read_text().splitlines()
               if not line.startswith('@')]
    assert len(records) == 7
    assert records[0].split('\t')[2:6] == ['chr1', '110', '60', '30M']
    assert records[1].split('\t')[2:6] == ['chr1', '140', '60',
                                           '11M50N19M']
    assert '\tZT:Z:T1' in records[0]
    assert records[-1].startswith('r7\t4\t*')


def test_cli_custom_tag(data_dir, tmp_path):
    out = tmp_path / 'out.sam'
    cli_main([
        str(data_dir / 'transcripts.gtf'),
        str(data_dir / 'reads.sam'),
        str(data_dir / 'genome.fa'), '-o', str(out), '-t', 'ZG'
    ])
    records = [line for line in out.read_text().splitlines()
               if not line.startswith('@')]
    assert '\tZG:Z:T1' in records[0]
    assert '\tZT:Z:T1' not in records[0]


def test_cli_writes_to_stdout(data_dir, capsys):
    cli_main([
        str(data_dir / 'transcripts.gtf'),
        str(data_dir / 'reads.sam'),
        str(data_dir / 'genome.fa')
    ])
    out, _ = capsys.readouterr()
    assert '@SQ\tSN:chr1\tLN:1000' in out
    assert '11M50N19M' in out


def test_cli_builds_database_for_exons_only_gtf(data_dir, tmp_path):
    out = tmp_path / 'out.sam'
    cli_main([
        str(data_dir / 'exons_only.gtf'),
        str(data_dir / 'reads.sam'),
        str(data_dir / 'genome.fa'), '-o', str(out)
    ])
    records = [line for line in out.read_text().splitlines()
               if not line.startswith('@')]
    assert records[0].split('\t')[2:6] == ['chr1', '110', '60', '30M']
