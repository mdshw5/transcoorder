# Transcoorder

Convert SAM/BAM files aligned to a transcriptome into SAM files aligned to the
genome.

```
$ transcoord -h
usage: transcoord [-h] [-o OUT] [-t TAG_NAME] [--debug] [--version] gtf bam fasta

positional arguments:
  gtf                   GTF file containing transcripts
  bam                   SAM or BAM file aligned to the transcriptome
  fasta                 FASTA assembly corresponding to the GTF

optional arguments:
  -h, --help            show this help message and exit
  -o OUT, --out OUT     output file for genomic SAM (default: stdout)
  -t TAG_NAME, --tag-name TAG_NAME
                        SAM tag name for storing transcript identifier. default: ZT
  --debug               enable debugging
  --version             display version number
```

## How it works

Each alignment is translated from transcript coordinates to genomic
coordinates using the exon structure in the GTF:

1. Transcript positions are mapped onto genomic exon intervals.
2. CIGAR operations are split wherever an alignment crosses an exon boundary.
3. The introns between consecutive exons are inserted as `N` (reference skip)
   operations. For example, a 100 bp read spanning two junctions can become
   `21M50N50M50N29M`.
4. Transcripts on the minus strand are handled by reversing the alignment
   order, toggling the reverse-strand flag, and reverse-complementing `SEQ`.
   Soft/hard clips move to the correct end of the genomic alignment.
5. Insertions, deletions, matches (`=`), and mismatches (`X`) inside exons are
   preserved. Deletions that cross a junction are split around the intron.

The original transcript identifier is stored in the `ZT` tag by default; use
`--tag-name` to choose another two-character SAM tag.

Reads that are entirely within a single exon are converted too, so the tool
handles arbitrary mixtures of spliced and unspliced alignments.

## Notes and limitations

* BAM input requires `samtools` to be installed (this is how `simplesam`
  iterates BAM files). Output is always SAM.
* Unmapped reads are written through unchanged.
* Reads whose alignment cannot be translated (for example, because the
  transcript is absent from the GTF or the alignment extends past the
  transcript end) are skipped; use `--debug` to report them.
* `MD` tags are dropped for minus-strand alignments (their reference bases and
  orientation change) and when a deletion is split by an intron. `SA` tags are
  dropped because they contain transcript-coordinate entries. `NM` and other
  orientation-independent tags are preserved.
* Mate coordinates are translated when the mate is on the same transcript.
  Because a SAM record does not contain the mate's CIGAR, the mate's reference
  span is estimated from `TLEN` when possible. Mates on a different transcript
  cannot be translated from a single record; their `RNEXT`/`PNEXT`/`TLEN`
  fields are cleared.

## Installation

```
pip install .
```

For development:

```
python -m venv .venv
. .venv/bin/activate
pip install -e . pytest
pytest
```
