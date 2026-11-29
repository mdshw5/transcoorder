#!/usr/bin/env python
import argparse
import os
import sys

from gffutils import FeatureDB, create_db
from pyfaidx import Fasta
from simplesam import Reader, Writer
from tqdm import tqdm

from transcoorder import (build_sam_header_from_fasta, cache_gtf_features,
                          transcript_sam_to_genomic_sam)


class _NonClosingStream:
    """File-like wrapper for stdout.

    ``simplesam.Writer`` expects a file with ``mode`` and closes it on exit.
    Test harnesses and some shells replace stdout with an object that has
    neither, so wrap it to keep those assumptions from leaking into the CLI.
    """

    def __init__(self, stream):
        self._stream = stream

    @property
    def mode(self):
        return getattr(self._stream, 'mode', 'w')

    @property
    def name(self):
        return getattr(self._stream, 'name', '<stdout>')

    def tell(self):
        try:
            return self._stream.tell()
        except (AttributeError, OSError):
            return 0

    def write(self, data):
        return self._stream.write(data)

    def flush(self):
        return self._stream.flush()

    def close(self):
        # Leave stdout open for the caller.
        pass


def _has_transcript_features(db):
    for featuretype in ('transcript', 'mRNA'):
        try:
            if db.count_features_of_type(featuretype) > 0:
                return True
        except Exception:
            # If this gffutils version cannot report counts, assume the
            # database is usable rather than rebuilding it.
            return True
    return False


def _open_database(gtf, debug=False):
    """Open (or build) the gffutils database for ``gtf``."""
    dbfn = gtf + '.db'
    needs_build = (not os.path.exists(dbfn)
                   or os.path.getmtime(dbfn) < os.path.getmtime(gtf))
    if not needs_build:
        try:
            db = FeatureDB(dbfn)
            if _has_transcript_features(db):
                return db
        except Exception:
            pass
        # A corrupt, incomplete, or transcript-free database should be
        # rebuilt rather than aborting the conversion.
        if debug:
            sys.stderr.write("could not use %s; rebuilding it...\n" % dbfn)
        needs_build = True

    if debug:
        sys.stderr.write("building sqlite database for %s...\n" % gtf)
    db = create_db(
        gtf,
        dbfn,
        force=os.path.exists(dbfn),
        merge_strategy='create_unique',
        disable_infer_genes=True,
        disable_infer_transcripts=True)
    if not _has_transcript_features(db):
        # GTF files that only contain exon records need gffutils to infer the
        # transcript features from them.
        db = create_db(
            gtf,
            dbfn,
            force=True,
            merge_strategy='create_unique',
            disable_infer_genes=True,
            disable_infer_transcripts=False)
    return db


def main(ext_args=None):
    from transcoorder import __version__
    parser = argparse.ArgumentParser(
        description="Convert transcriptome-aligned SAM/BAM to genomic SAM")
    parser.add_argument(
        'gtf', type=str, help='GTF file containing transcripts')
    parser.add_argument(
        'bam',
        type=argparse.FileType('r'),
        help="SAM or BAM file aligned to the transcriptome")
    parser.add_argument(
        'fasta', type=Fasta, help="FASTA assembly corresponding to the GTF")
    parser.add_argument(
        '-o',
        '--out',
        type=argparse.FileType('w'),
        default='-',
        help="output file for genomic SAM (default: stdout)")
    parser.add_argument(
        '-t',
        '--tag-name',
        type=str,
        default='ZT',
        help=
        "SAM tag name for storing transcript identifier. default: %(default)s")
    parser.add_argument(
        '--debug', action="store_true", help="enable debugging")
    parser.add_argument(
        '--version',
        action="version",
        version=__version__,
        help="display version number")
    # print help usage if no arguments are supplied
    if len(sys.argv) == 1 and not ext_args:
        parser.print_help()
        sys.exit(1)
    elif ext_args:
        args = parser.parse_args(ext_args)
    else:
        args = parser.parse_args()

    db = _open_database(args.gtf, debug=args.debug)
    header = build_sam_header_from_fasta(args.fasta)
    to_stdout = args.out == '-' or args.out is sys.stdout
    out = _NonClosingStream(sys.stdout) if to_stdout else args.out

    bamfile = Reader(args.bam)
    writer = Writer(out, header)
    try:
        try:
            read_count = len(bamfile)
        except NotImplementedError:
            read_count = None
        with tqdm(total=read_count, unit='read') as pbar:
            for read in bamfile:
                if not read.mapped:
                    # Unmapped reads have no transcript coordinates to change.
                    writer.write(read)
                    pbar.update(1)
                    continue

                features = cache_gtf_features(db, read.rname)
                if features is None:
                    if args.debug:
                        sys.stderr.write("%s not found in %s\n" % (read.rname,
                                                                   args.gtf))
                else:
                    converted = transcript_sam_to_genomic_sam(
                        read, features, tag=args.tag_name)
                    if converted is None:
                        if args.debug:
                            sys.stderr.write(
                                "could not convert read %s on %s\n" %
                                (read.qname, read.rname))
                    else:
                        writer.write(converted)
                pbar.update(1)
    finally:
        bamfile.close()
        # Do not close stdout when no output file was requested.
        if to_stdout:
            out.flush()
        else:
            writer.close()


if __name__ == "__main__":
    main()
