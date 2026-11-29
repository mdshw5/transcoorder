"""Translate alignments from transcript coordinates to genomic coordinates.

A transcriptome alignment describes a read against the spliced transcript
sequence.  Every transcript base maps to a base in an exon, but positions that
are adjacent in the transcript can be far apart in the genome.  Converting an
alignment therefore has to split its CIGAR string at exon boundaries and insert
``N`` operations for the introns that are skipped.
"""
from collections import OrderedDict
from dataclasses import dataclass
from functools import lru_cache

from gffutils.exceptions import FeatureNotFoundError
from simplesam import DefaultOrderedDict

__version__ = '0.0.1'

# CIGAR operations that consume the reference.
_REF_CONSUMING = frozenset(('M', 'D', 'N', '=', 'X'))

_COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def reverse_complement(sequence):
    """Return the reverse complement of a DNA sequence."""
    return sequence.translate(_COMPLEMENT)[::-1]


def build_sam_header_from_fasta(fasta):
    """ Make a new header for the genomic SAM file from the chromosomes
    in the assembly file """
    header = DefaultOrderedDict(OrderedDict)
    header['@HD']['VN:1.0'] = ['SO:unknown']
    for rec in fasta:
        header['@SQ']['SN:{name}'.format(name=rec.name)] = [
            'LN:{len}'.format(len=len(rec))
        ]
    return header


@dataclass(frozen=True)
class ExonSegment:
    """An exon with both its genomic and transcript coordinates.

    ``start`` and ``end`` are 1-based inclusive genomic coordinates (always
    ``start <= end``).  ``t_start`` and ``t_end`` are the corresponding 1-based
    inclusive positions in the spliced transcript.
    """
    start: int
    end: int
    t_start: int
    t_end: int

    @property
    def length(self):
        return self.end - self.start + 1


@dataclass(frozen=True)
class TranscriptModel:
    """The exon structure of a transcript, used to translate coordinates."""
    transcript: object
    exons: tuple
    length: int
    plus: bool
    seqid: str

    @property
    def strand(self):
        return '+' if self.plus else '-'

    def __iter__(self):
        """Unpack like the original ``(transcript, offset, coords)`` tuple.

        The old implementation exposed shifted genomic exon coordinates rather
        than true transcript coordinates.  Yielding the same shape here keeps
        callers that did ``transcript, offset, coords = cache_gtf_features(
        ...)`` working.
        """
        genome_offset = min(exon.start for exon in self.exons) - 1
        coords = sorted((exon.start - genome_offset, exon.end - genome_offset)
                        for exon in self.exons)
        return iter((self.transcript, genome_offset, coords))

    def __len__(self):
        return 3

    def __getitem__(self, index):
        return tuple(self)[index]

    def split_interval(self, t_start, t_end):
        """Split the half-open transcript interval ``[t_start, t_end)`` into
        exon-local pieces.

        Returns a list of ``(piece_t_start, piece_t_end, exon_index)`` tuples
        in transcript order.
        """
        pieces = []
        for index, exon in enumerate(self.exons):
            lo = max(t_start, exon.t_start)
            hi = min(t_end, exon.t_end + 1)
            if lo < hi:
                pieces.append((lo, hi, index))
        return pieces

    def genomic_start(self, t_start, t_end, exon_index):
        """Return the leftmost genomic coordinate of a transcript interval.

        ``[t_start, t_end)`` must lie entirely within the given exon.  The
        returned coordinate is the leftmost coordinate in genome orientation,
        which is the start of the interval on the plus strand and the end of
        the interval on the minus strand.
        """
        exon = self.exons[exon_index]
        offset = t_start - exon.t_start
        if self.plus:
            return exon.start + offset
        return exon.end - offset - (t_end - t_start) + 1

    def transcript_to_genomic(self, position):
        """Map a single 1-based transcript position to a genomic position."""
        for exon in self.exons:
            if exon.t_start <= position <= exon.t_end:
                offset = position - exon.t_start
                if self.plus:
                    return exon.start + offset
                return exon.end - offset
        return None

    def intron_length(self, left_exon_index, right_exon_index):
        """Return the genomic distance between two adjacent transcript exons.

        The exons are adjacent in transcript order.  For a plus-strand
        transcript that means exon ``left`` is genomically upstream; for a
        minus-strand transcript it is downstream.  In either case the intron
        length is the gap between the two genomic intervals.
        """
        left = self.exons[left_exon_index]
        right = self.exons[right_exon_index]
        return max(right.start - left.end - 1, left.start - right.end - 1, 0)


def _merge_exons(exons):
    """Sort exons by genomic position and merge overlapping duplicates."""
    merged = []
    for exon in sorted(exons, key=lambda e: (e.start, e.end)):
        if merged and exon.start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], exon.end))
        else:
            merged.append((exon.start, exon.end))
    return merged


def _build_transcript_model(transcript, exons):
    """Create a :class:`TranscriptModel` from a gffutils transcript and exons"""
    intervals = _merge_exons(exons)
    if not intervals:
        # A transcript without exon features is treated as a single exon.
        intervals = [(transcript.start, transcript.end)]

    plus = getattr(transcript, 'strand', '+') != '-'
    ordered = intervals if plus else list(reversed(intervals))

    segments = []
    position = 1
    for start, end in ordered:
        length = end - start + 1
        segments.append(
            ExonSegment(
                start=start,
                end=end,
                t_start=position,
                t_end=position + length - 1))
        position += length

    return TranscriptModel(
        transcript=transcript,
        exons=tuple(segments),
        length=position - 1,
        plus=plus,
        seqid=transcript.seqid)


def _model_from_legacy_args(transcript, genome_offset, transcript_coords):
    """Build a model from the original function signature's arguments."""
    if genome_offset is None or transcript_coords is None:
        return None
    exons = [
        ExonSegment(
            start=genome_offset + start,
            end=genome_offset + end,
            t_start=0,
            t_end=0) for start, end in transcript_coords
    ]
    return _build_transcript_model(transcript, exons)


@lru_cache(maxsize=1000)
def cache_gtf_features(db, transcript_id):
    """Look up a transcript and build (and cache) its coordinate model.

    Returns ``None`` if the transcript cannot be found in the GTF database.
    """
    transcript = _lookup_transcript(db, transcript_id)
    if transcript is None:
        return None

    exons = list(
        db.children(
            transcript, featuretype='exon', order_by='start', reverse=False))
    return _build_transcript_model(transcript, exons)


def _lookup_transcript(db, transcript_id):
    """Find a transcript, tolerating a missing or extra version suffix."""
    try:
        return db[transcript_id]
    except (FeatureNotFoundError, KeyError):
        pass

    candidates = []
    if '.' in transcript_id:
        candidates.append(transcript_id.split('.')[0])
    else:
        # The annotation may store a versioned ID while the alignment uses the
        # unversioned one.  Prefer the shortest matching ID.
        prefix = (transcript_id.replace('\\', '\\\\').replace('%', '\\%')
                  .replace('_', '\\_'))
        try:
            row = db.conn.execute(
                "SELECT id FROM features WHERE id LIKE ? ESCAPE '\\' "
                "ORDER BY length(id), id LIMIT 1",
                (prefix + '.%', )).fetchone()
        except Exception:
            row = None
        if row is not None:
            candidates.append(row[0])

    for candidate in candidates:
        if candidate == transcript_id:
            continue
        try:
            return db[candidate]
        except (FeatureNotFoundError, KeyError):
            continue
    return None


@dataclass
class _Token:
    """One CIGAR operation, with genomic coordinates for reference ops."""
    op: str
    length: int
    genomic_start: int = None
    exon_index: int = None

    @property
    def consumes_reference(self):
        return self.op in _REF_CONSUMING


def _cigar_to_genomic_tokens(sam, model):
    """Convert a transcript-coordinate CIGAR into genomic-coordinate tokens.

    Returns ``(tokens, split_deletion)``, or ``(None, False)`` if the alignment
    falls outside the transcript.  Introns are represented by ``N`` tokens
    between exon-local pieces.  ``split_deletion`` is true when an intron was
    inserted inside a deletion, which makes the original MD tag unusable.
    """
    position = sam.pos
    if position < 1:
        return None, False

    tokens = []
    last_exon = None
    split_deletion = False
    for length, op in sam.cigars:
        if length <= 0:
            continue
        if op in _REF_CONSUMING:
            if position + length - 1 > model.length:
                return None, False
            pieces = model.split_interval(position, position + length)
            if sum(hi - lo for lo, hi, _ in pieces) != length:
                return None, False
            for piece_index, (lo, hi, exon_index) in enumerate(pieces):
                if last_exon is not None and exon_index != last_exon:
                    intron = model.intron_length(last_exon, exon_index)
                    if intron > 0:
                        tokens.append(_Token('N', intron))
                        if op == 'D' and piece_index > 0:
                            split_deletion = True
                tokens.append(
                    _Token(
                        op=op,
                        length=hi - lo,
                        genomic_start=model.genomic_start(lo, hi,
                                                          exon_index),
                        exon_index=exon_index))
                last_exon = exon_index
            position += length
        else:
            tokens.append(_Token(op, length))

    if not any(token.consumes_reference for token in tokens):
        return None, False
    return tokens, split_deletion


def _coalesce_tokens(tokens):
    """Merge adjacent identical CIGAR operations."""
    coalesced = []
    for token in tokens:
        if coalesced and coalesced[-1].op == token.op:
            coalesced[-1].length += token.length
        else:
            coalesced.append(_Token(token.op, token.length,
                                    token.genomic_start, token.exon_index))
    return coalesced


def _tokens_to_cigar(tokens):
    return ''.join('{0}{1}'.format(token.length, token.op) for token in tokens)


def _estimate_mate_span(original_pos, original_tlen, original_pnext,
                        reference_span):
    """Best-effort estimate of the mate's reference span.

    The mate CIGAR is not available in this SAM record.  When the template
    length is usable, derive the mate end from it; otherwise assume both mates
    have the same reference span.
    """
    if original_tlen > 0 and original_pnext > original_pos:
        estimate = original_pos + original_tlen - original_pnext
        if estimate > 0:
            return estimate
    return reference_span


def _map_mate(sam, model, original_rname, original_pos, original_tlen,
              original_pnext, reference_span, template_left, template_right):
    """Translate mate coordinates when the mate is on the same transcript."""
    if not sam.flag & 0x1:
        return

    if original_pnext <= 0 or sam.rnext == '*':
        sam.rnext = '*'
        sam.pnext = 0
        sam.tlen = 0
        return

    same_transcript = sam.rnext in ('=', original_rname)
    if not same_transcript:
        # The mate is on a different transcript; its coordinates cannot be
        # translated without that transcript's model.
        sam.rnext = '*'
        sam.pnext = 0
        sam.tlen = 0
        return

    mate_span = _estimate_mate_span(original_pos, original_tlen,
                                    original_pnext, reference_span)

    if model.plus:
        mate_left = model.transcript_to_genomic(original_pnext)
        mate_right = model.transcript_to_genomic(original_pnext + mate_span -
                                                 1)
    else:
        # In transcript orientation pnext is the mate's leftmost position.  On
        # the minus strand that corresponds to the rightmost genomic position.
        mate_right = model.transcript_to_genomic(original_pnext)
        mate_left = model.transcript_to_genomic(original_pnext + mate_span - 1)

    if mate_left is None or mate_right is None:
        sam.rnext = '*'
        sam.pnext = 0
        sam.tlen = 0
        return

    if mate_left > mate_right:
        mate_left, mate_right = mate_right, mate_left

    sam.rnext = '='
    sam.pnext = mate_left
    left = min(template_left, mate_left)
    right = max(template_right, mate_right)
    length = right - left + 1
    sam.tlen = length if template_left <= mate_left else -length

    # The mate's orientation is relative to the reference, so it flips too when
    # the transcript is on the minus strand.
    if not model.plus:
        sam.flag ^= 0x20


def transcript_sam_to_genomic_sam(sam,
                                  model,
                                  genome_offset=None,
                                  transcript_coords=None,
                                  tag='ZT'):
    """Transform a :class:`simplesam.Sam` record to genomic coordinates.

    Arguments:
        sam: simplesam.Sam object with transcriptome coordinates
        model: TranscriptModel describing the transcript's exon structure.  For
            backwards compatibility, the original
            ``(transcript, genome_offset, transcript_coords)`` arguments are
            also accepted.
        tag: SAM tag used to store the original transcript identifier

    Returns:
        The converted ``simplesam.Sam`` object, or ``None`` if the alignment
        cannot be translated (for example, if it extends past the transcript).
    """
    if not isinstance(model, TranscriptModel):
        model = _model_from_legacy_args(model, genome_offset,
                                        transcript_coords)
    if model is None:
        return None

    # Keep unmapped records intact; there are no coordinates to translate.
    if not sam.mapped:
        return sam

    if sam.cigar == '*':
        return None

    original_rname = sam.rname
    original_pos = sam.pos
    original_span = len(sam)
    original_pnext = sam.pnext
    original_tlen = sam.tlen

    tokens, split_deletion = _cigar_to_genomic_tokens(sam, model)
    if tokens is None:
        return None

    # Transcript coordinates run in the opposite direction on the minus strand,
    # so the alignment, sequence and orientation flag all have to be flipped.
    if not model.plus:
        tokens.reverse()
        sam.flag ^= 0x10
        if sam.seq != '*':
            sam.seq = reverse_complement(sam.seq)
        if sam.qual != '*':
            sam.qual = sam.qual[::-1]
        # MD and SA are tied to the original (transcript) reference
        # orientation and coordinates.
        for stale_tag in ('MD', 'SA'):
            if stale_tag in sam.tags:
                del sam.tags[stale_tag]
        sam._cache.pop('parse_md', None)
    else:
        # SA entries reference transcript names and coordinates.  MD stays
        # valid when only M operations are split by introns, but a deletion
        # that is split by an intron cannot be represented by MD.
        if 'SA' in sam.tags:
            del sam.tags['SA']
        if split_deletion and 'MD' in sam.tags:
            del sam.tags['MD']
            sam._cache.pop('parse_md', None)

    tokens = _coalesce_tokens(tokens)
    aligned_tokens = [
        token for token in tokens
        if token.consumes_reference and token.genomic_start is not None
    ]
    template_left = min(token.genomic_start for token in aligned_tokens)
    reference_span = sum(token.length for token in tokens
                         if token.consumes_reference)
    template_right = template_left + reference_span - 1

    sam.rname = model.seqid
    sam.pos = template_left
    sam.cigar = _tokens_to_cigar(tokens)
    # simplesam caches parsed CIGARs; make sure subsequent access sees the new
    # CIGAR rather than the transcript-coordinate one.
    sam._cache.pop('cigars', None)
    sam._cache.pop('parse_md', None)

    sam[tag] = original_rname
    _map_mate(sam, model, original_rname, original_pos, original_tlen,
              original_pnext, original_span, template_left, template_right)
    return sam
