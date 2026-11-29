import shutil
from pathlib import Path

import pytest
from gffutils import create_db
from pyfaidx import Fasta
from simplesam import Sam

from transcoorder import (build_sam_header_from_fasta, cache_gtf_features,
                          reverse_complement, transcript_sam_to_genomic_sam)

DATA = Path(__file__).parent / 'data'
GENOME = DATA / 'genome.fa'
GTF = DATA / 'transcripts.gtf'


@pytest.fixture(scope='session')
def genome_fasta(tmp_path_factory):
    fasta_dir = tmp_path_factory.mktemp('fasta')
    fasta_path = fasta_dir / 'genome.fa'
    shutil.copy(str(GENOME), str(fasta_path))
    return Fasta(str(fasta_path))


@pytest.fixture(scope='session')
def db(tmp_path_factory):
    dbfn = tmp_path_factory.mktemp('db') / 'transcripts.db'
    return create_db(
        str(GTF),
        str(dbfn),
        merge_strategy='create_unique',
        disable_infer_genes=True,
        disable_infer_transcripts=True)


def make_read(tid, pos, cigar, seq=None, flag=0, tags=(), **kwargs):
    if seq is None:
        query_length = sum(length for length, op in Sam(cigar=cigar).cigars
                           if op in 'MIS=X')
        seq = 'A' * max(query_length, 1)
    return Sam(
        qname=kwargs.pop('qname', 'read'),
        flag=flag,
        rname=tid,
        pos=pos,
        mapq=60,
        cigar=cigar,
        seq=seq,
        qual=kwargs.pop('qual', '*'),
        tags=list(tags),
        **kwargs)


def convert(db, read, tag='ZT'):
    return transcript_sam_to_genomic_sam(
        read, cache_gtf_features(db, read.rname), tag=tag)


def test_header_from_fasta(genome_fasta):
    header = build_sam_header_from_fasta(genome_fasta)
    assert header['@HD']['VN:1.0'] == ['SO:unknown']
    assert header['@SQ']['SN:chr1'] == ['LN:1000']


def test_single_exon_plus(db):
    read = convert(db, make_read('T1', 10, '30M'))
    assert (read.rname, read.pos, read.cigar) == ('chr1', 110, '30M')
    assert read['ZT'] == 'T1'


def test_second_exon_plus(db):
    read = convert(db, make_read('T1', 60, '30M'))
    assert (read.rname, read.pos, read.cigar) == ('chr1', 210, '30M')


def test_single_junction_plus(db):
    read = convert(db, make_read('T1', 40, '30M'))
    assert (read.rname, read.pos, read.cigar) == ('chr1', 140,
                                                  '11M50N19M')


def test_multiple_junctions_plus(db):
    read = convert(db, make_read('T1', 30, '100M'))
    assert (read.rname, read.pos, read.cigar) == (
        'chr1', 130, '21M50N50M50N29M')


def test_exact_exon_boundary_plus(db):
    read = convert(db, make_read('T1', 50, '2M'))
    assert (read.pos, read.cigar) == (150, '1M50N1M')


def test_single_junction_minus(db):
    read = convert(db, make_read('T2', 40, '30M', seq='A' * 30))
    assert (read.rname, read.pos, read.cigar, read.flag) == (
        'chr1', 732, '19M50N11M', 0x10)
    assert read.seq == 'T' * 30


def test_multiple_junctions_minus(db):
    read = convert(db, make_read('T2', 30, '100M'))
    assert (read.rname, read.pos, read.cigar, read.flag) == (
        'chr1', 622, '29M50N50M50N21M', 0x10)


def test_minus_strand_toggles_back_to_forward(db):
    read = convert(db, make_read('T2', 40, '30M', flag=0x10))
    assert read.flag == 0
    assert read.seq == 'T' * 30


def test_soft_clips_across_junction(db):
    read = convert(db, make_read('T1', 40, '5S30M5S', seq='A' * 40))
    assert (read.pos, read.cigar) == (140, '5S11M50N19M5S')


def test_soft_clips_across_junction_minus(db):
    read = convert(db, make_read('T2', 40, '5S30M5S', seq='A' * 40))
    assert (read.pos, read.cigar) == (732, '5S19M50N11M5S')


def test_asymmetric_clips_move_ends_on_minus(db):
    read = convert(db, make_read('T2', 40, '8S30M2S', seq='A' * 40))
    assert (read.pos, read.cigar) == (732, '2S19M50N11M8S')


def test_deletion_split_across_junction(db):
    read = convert(db, make_read('T1', 40, '10M5D20M'))
    assert (read.pos, read.cigar) == (140, '10M1D50N4D20M')


def test_insertion_at_junction(db):
    read = convert(db, make_read('T1', 50, '1M1I49M'))
    assert (read.pos, read.cigar) == (150, '1M1I50N49M')


def test_matches_and_mismatches_are_preserved(db):
    read = convert(db, make_read('T1', 40, '11=19X'))
    assert (read.pos, read.cigar) == (140, '11=50N19X')


def test_md_is_kept_on_plus_strand(db):
    read = make_read('T1', 10, '30M', tags=['MD:Z:30'])
    read = convert(db, read)
    assert read['MD'] == '30'


def test_md_is_kept_for_plus_junction_read(db):
    read = make_read('T1', 40, '30M', tags=['MD:Z:30'])
    read = convert(db, read)
    assert 'MD' in read.tags
    assert read.cigar == '11M50N19M'


def test_md_is_dropped_when_deletion_crosses_junction(db):
    read = make_read('T1', 40, '10M5D20M', tags=['MD:Z:10^AAAAA20'])
    read = convert(db, read)
    assert 'MD' not in read.tags


def test_md_is_dropped_on_minus_strand(db):
    read = make_read('T2', 40, '30M', tags=['MD:Z:30', 'NM:i:0'])
    read = convert(db, read)
    assert 'MD' not in read.tags
    assert read['NM'] == 0


def test_custom_tag_name(db):
    read = convert(db, make_read('T1', 40, '30M'), tag='ZG')
    assert read['ZG'] == 'T1'
    assert 'ZT' not in read.tags


def test_unmapped_read_passes_through(db):
    read = Sam(
        qname='unmapped',
        flag=4,
        rname='*',
        pos=0,
        mapq=0,
        cigar='*',
        seq='ACGT')
    converted = transcript_sam_to_genomic_sam(
        read, cache_gtf_features(db, 'T1'))
    assert converted is read
    assert converted.rname == '*'


def test_unknown_transcript_returns_none(db):
    assert cache_gtf_features(db, 'does-not-exist') is None
    assert convert(db, make_read('does-not-exist', 1, '10M')) is None


def test_unversioned_read_id_matches_versioned_annotation(tmp_path):
    gtf = tmp_path / 'versioned.gtf'
    gtf.write_text(GTF.read_text().replace('T1', 'T1.1'))
    versioned = create_db(
        str(gtf),
        str(tmp_path / 'versioned.db'),
        merge_strategy='create_unique',
        disable_infer_genes=True,
        disable_infer_transcripts=True)
    model = cache_gtf_features(versioned, 'T1')
    assert model is not None
    assert model.transcript.id == 'T1.1'
    read = convert(versioned, make_read('T1', 40, '30M'))
    assert (read.pos, read.cigar) == (140, '11M50N19M')


def test_versioned_read_id_matches_unversioned_annotation(db):
    model = cache_gtf_features(db, 'T1.9')
    assert model is not None
    assert model.transcript.id == 'T1'


def test_alignment_past_transcript_returns_none(db):
    assert convert(db, make_read('T1', 160, '10M')) is None


def test_invalid_reference_start_returns_none(db):
    assert convert(db, make_read('T1', 0, '10M')) is None


def test_cigar_cache_is_refreshed(db):
    read = convert(db, make_read('T1', 40, '30M'))
    assert read.cigars == ((11, 'M'), (50, 'N'), (19, 'M'))
    assert len(read) == 80


def test_legacy_three_tuple_api(db):
    transcript, genome_offset, transcript_coords = cache_gtf_features(
        db, 'T1')
    assert genome_offset == 100
    assert transcript_coords == [(1, 50), (101, 150), (201, 250)]
    read = transcript_sam_to_genomic_sam(
        make_read('T1', 40, '30M'), transcript, genome_offset,
        transcript_coords)
    assert (read.pos, read.cigar) == (140, '11M50N19M')


def test_paired_mate_coordinates_plus(db):
    read = make_read(
        'T1', 40, '30M', flag=0x1 | 0x2, rnext='=', pnext=60, tlen=50)
    read = convert(db, read)
    assert read.rnext == '='
    assert read.pnext == 210
    assert read.tlen > 0


def test_paired_mate_coordinates_minus(db):
    read = make_read(
        'T2', 40, '30M', flag=0x1 | 0x2, rnext='=', pnext=60, tlen=50)
    read = convert(db, read)
    assert read.rnext == '='
    assert read.pnext == 712
    assert read.tlen < 0


def test_reverse_complement_helper():
    assert reverse_complement('ACGTN') == 'NACGT'
