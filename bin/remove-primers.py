#!/usr/bin/env -S uv run --script
# /// script
# dependencies = ["biopython"]
# ///

"""
remove-primers.py — locate degenerate primer binding sites in a gapped multiple
sequence alignment and report the alignment coordinates of the inner region
(the amplicon interior, excluding the primer-binding sites themselves).

Biopython implementation. Requires biopython >= 1.80.

Handles:
  * IUPAC ambiguity in both the primer and the template
  * inosine (I) in the jgLCO/jgHCO primers, treated as a universal match
  * gaps in the alignment (matching is done on the ungapped sequence, then
    coordinates are mapped back to alignment columns)
  * mismatch-tolerant search, since primer regions are frequently divergent
    or partly trimmed in submitted barcodes

All reported coordinates are 1-based and inclusive.

The reverse primer is supplied as written (5'->3' on the heavy strand); it is
reverse-complemented internally before searching.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter

from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import Seq
from Bio.SeqUtils import nt_search

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #

# Biopython's table, extended with inosine and uracil. Inosine pairs with all
# four bases, so it behaves as a wildcard for our purposes.
IUPAC = {code: frozenset(bases)
         for code, bases in ambiguous_dna_values.items()}
IUPAC["I"] = frozenset("ACGT")
IUPAC["U"] = frozenset("T")
WILDCARD = frozenset("ACGT")

GAP_CHARS = set("-.~ ")

# Folmer (1994) and the commonly used degenerate derivatives.
PRIMERS = {
    # name          orientation  sequence (5'->3')
    "LCO1490":    ("F", "GGTCAACAAATCATAAAGATATTGG"),
    "HCO2198":    ("R", "TAAACTTCAGGGTGACCAAAAAATCA"),
    "dgLCO1490":  ("F", "GGTCAACAAATCATAAAGAYATYGG"),
    "dgHCO2198":  ("R", "TAAACTTCAGGGTGACCAAARAAYCA"),
    "LCO1490-JJ": ("F", "CHACWAAYCATAAAGATATYGG"),
    "HCO2198-JJ": ("R", "AWACTTCVGGRTGVCCAAARAATCA"),
    "jgLCO1490":  ("F", "TITCIACIAAYCAYAARGAYATTGG"),
    "jgHCO2198":  ("R", "TAIACYTCIGGRTGICCRAARAAYCA"),
    "mlCOIintF":  ("F", "GGWACWGGWTGAACWGTWTAYCCYCC"),
}

#TODO: Use partial match instead of fixed reduced sized
PRIMERS = {
    # name          orientation  sequence (5'->3')
    "dgLCO1490": ("F", "AGAYATYGG"),
    "dgHCO2198": ("R", "TGACCAAARAAYCA"),
}


DEFAULT_FWD = "dgLCO1490"
DEFAULT_REV = "dgHCO2198"

VALID_CHARS = set("ACGTURYSWKMBDHVNXI")


# --------------------------------------------------------------------------- #
# Sequence utilities
# --------------------------------------------------------------------------- #

def code_set(base: str) -> frozenset:
    """Base -> set of possible nucleotides. Unknown characters act as N."""
    return IUPAC.get(base, WILDCARD)


def revcomp(seq: str) -> str:
    """Reverse complement via Bio.Seq, which respects IUPAC ambiguity codes."""
    return str(Seq(seq.upper()).reverse_complement())


def degap(seq: str):
    """Return (ungapped_sequence, index_map) where index_map[i] is the
    0-based alignment column of the i-th ungapped residue."""
    bases, index_map = [], []
    for col, char in enumerate(seq):
        if char not in GAP_CHARS:
            bases.append(char.upper())
            index_map.append(col)
    return "".join(bases), index_map


# --------------------------------------------------------------------------- #
# Primer search
# --------------------------------------------------------------------------- #

def find_exact(template: str, primer: str, lo: int = 0):
    """Zero-mismatch search using Bio.SeqUtils.nt_search, which expands
    ambiguity codes in the pattern into a regex. Returns [(start, 0), ...]."""
    hits = nt_search(template[lo:], primer.upper())[1:]
    return [(pos + lo, 0) for pos in hits]


def count_mismatches(template: str, primer_sets, start: int, cutoff: int) -> int:
    """Mismatches between primer and template starting at `start`.
    Aborts early once `cutoff` is exceeded, returning cutoff + 1."""
    mm = 0
    for offset, allowed in enumerate(primer_sets):
        if not (allowed & code_set(template[start + offset])):
            mm += 1
            if mm > cutoff:
                return cutoff + 1
    return mm


def find_sites(template: str, primer: str, max_mm: int, lo: int = 0):
    """Return every hit within `max_mm` as a list of (start, mismatches),
    0-based, sorted by position."""
    if max_mm == 0:
        return find_exact(template, primer, lo)

    primer_sets = [code_set(b) for b in primer.upper()]
    plen = len(primer_sets)
    hits = []
    for start in range(lo, len(template) - plen + 1):
        mm = count_mismatches(template, primer_sets, start, max_mm)
        if mm <= max_mm:
            hits.append((start, mm))
    return hits


def best_hit(hits, prefer: str):
    """Pick the most permissive hit within the mismatch budget: the first
    (5'-most) occurrence for forward primers, or the last (3'-most)
    occurrence for reverse primers — trimming as little as possible.
    `prefer` is 'left' (for forward primers) or 'right' (for reverse)."""
    if not hits:
        return None
    positions = [pos for pos, _ in hits]
    chosen = min(positions) if prefer == "left" else max(positions)
    mm = next(m for pos, m in hits if pos == chosen)
    return (chosen, mm, len(hits))


# --------------------------------------------------------------------------- #
# Core analysis
# --------------------------------------------------------------------------- #

def analyse(alignment, fwd_seq, rev_seq, max_mm_f, max_mm_r):
    """Locate both primers in every record; return a list of result dicts."""
    rev_search = revcomp(rev_seq)          # search the sense strand
    results = []

    for record in alignment:
        ungapped, index_map = degap(str(record.seq))
        seq_len = len(ungapped)
        row = {
            "id": record.id,
            "status": "ok",
            "fwd_start": None, "fwd_end": None, "fwd_mm": None, "fwd_ties": 0,
            "rev_start": None, "rev_end": None, "rev_mm": None, "rev_ties": 0,
            "inner_start": None, "inner_end": None, "inner_len": None,
            # residue (ungapped, 1-based) coordinates, for Jalview features
            "fwd_res": None, "rev_res": None, "inner_res": None,
        }

        f = best_hit(find_sites(ungapped, fwd_seq, max_mm_f), "left")
        f_end = None
        if f is not None:
            f_pos, f_mm, f_ties = f
            f_end = f_pos + len(fwd_seq) - 1
            row["fwd_start"] = index_map[f_pos] + 1
            row["fwd_end"] = index_map[f_end] + 1
            row["fwd_mm"], row["fwd_ties"] = f_mm, f_ties
            row["fwd_res"] = (f_pos + 1, f_end + 1)

        # The reverse site must lie downstream of the forward site, if found.
        r = best_hit(find_sites(ungapped, rev_search, max_mm_r,
                                lo=f_end + 1 if f_end is not None else 0),
                     "right")
        r_pos = None
        if r is not None:
            r_pos, r_mm, r_ties = r
            r_end = r_pos + len(rev_search) - 1
            row["rev_start"] = index_map[r_pos] + 1
            row["rev_end"] = index_map[r_end] + 1
            row["rev_mm"], row["rev_ties"] = r_mm, r_ties
            row["rev_res"] = (r_pos + 1, r_end + 1)

        if f_end is None and r_pos is None:
            row["status"] = "forward_not_found"
        elif f_end is None:
            # Forward primer missing: inner region runs from the start of
            # this sequence (not the alignment, which may start earlier due
            # to other, longer sequences) up to just before the reverse
            # primer.
            row["status"] = "forward_not_found"
            row["inner_start"] = index_map[0] + 1
            row["inner_end"] = row["rev_start"] - 1
            row["inner_len"] = r_pos
            row["inner_res"] = (1, r_pos)
        elif r_pos is None:
            # Reverse primer missing: inner region runs from just after the
            # forward primer to the end of this sequence (not the alignment,
            # which may extend further due to other, longer sequences).
            row["status"] = "reverse_not_found"
            row["inner_start"] = row["fwd_end"] + 1
            row["inner_end"] = index_map[-1] + 1
            row["inner_len"] = max(0, seq_len - f_end - 1)
            row["inner_res"] = (f_end + 2, seq_len)
        elif r_pos <= f_end + 1:
            row["status"] = "primers_overlap"
        else:
            row["inner_start"] = index_map[f_end + 1] + 1
            row["inner_end"] = index_map[r_pos - 1] + 1
            row["inner_len"] = r_pos - f_end - 1   # ungapped length
            row["inner_res"] = (f_end + 2, r_pos)

        results.append(row)

    return results


def consensus_span(results, key_start, key_end):
    """Liberal alignment start/end columns across all successful rows: the
    earliest inner-region start (cutting only what precedes the first
    forward-primer match) and the latest inner-region end (cutting only what
    follows the last reverse-primer match), so the trim keeps as much of
    every sequence as possible."""
    starts = [r[key_start] for r in results if r[key_start] is not None]
    ends = [r[key_end] for r in results if r[key_end] is not None]
    if not starts or not ends:
        return None
    s_mode, s_n = min(starts), starts.count(min(starts))
    e_mode, e_n = max(ends), ends.count(max(ends))
    return {
        "start": s_mode, "end": e_mode,
        "start_agree": s_n, "end_agree": e_n, "n": len(starts),
        "start_range": (min(starts), max(starts)),
        "end_range": (min(ends), max(ends)),
    }


# --------------------------------------------------------------------------- #
# Output
# --------------------------------------------------------------------------- #

COLUMNS = ["id", "fwd_start", "fwd_end", "fwd_mm", "rev_start", "rev_end",
           "rev_mm", "inner_start", "inner_end", "inner_len", "status"]


def write_table(results, path):
    out = sys.stdout if path == "-" else open(path, "w")
    try:
        out.write("\t".join(COLUMNS) + "\n")
        for r in results:
            out.write("\t".join(
                "NA" if r[c] is None else str(r[c]) for c in COLUMNS) + "\n")
    finally:
        if out is not sys.stdout:
            out.close()


def write_slice(alignment, start, end, path, fmt):
    """Write alignment columns [start, end], 1-based inclusive.
    MultipleSeqAlignment supports numpy-style column slicing."""
    sliced = alignment[:, start - 1:end]
    # NEXUS (and a few other writers) refuse to write without this.
    for record in sliced:
        record.annotations.setdefault("molecule_type", "DNA")
    AlignIO.write(sliced, path, fmt)


# --------------------------------------------------------------------------- #
# Jalview output
# --------------------------------------------------------------------------- #

# Feature type -> colour, as 24-bit RGB hex (Jalview also accepts "255,0,0"
# or colour names such as "red").
FEATURE_COLOURS = {"forward": "e41a1c",     # red
                   "reverse": "377eb8",     # blue
                   "inner":   "d9d9d9"}     # pale grey

GROUP_COLOURS = {"inner": "fff2b3"}

ID_SUFFIX = re.compile(r"/\d+-\d+$")


def clean_id(seq_id: str) -> str:
    """Jalview appends /start-end to sequence names on export; a features file
    must refer to the bare ID or the association silently fails."""
    return ID_SUFFIX.sub("", seq_id)


def write_jalview_features(results, fwd_name, rev_name, path, include_inner=True):
    """Jalview sequence features file.

    Line format (tab delimited, comments are NOT permitted):
        description  sequenceId  sequenceIndex  start  end  featureType  score
    sequenceIndex is -1 because sequences are identified by ID. Start and end
    are positions in the sequence's own residue numbering, not alignment
    columns, so each sequence gets its own coordinates. The mismatch count is
    written to the optional score field, which lets you shade or filter the
    features by match quality inside Jalview.
    """
    types = [(fwd_name, FEATURE_COLOURS["forward"]),
             (rev_name, FEATURE_COLOURS["reverse"])]
    if include_inner:
        types.append(("inner_region", FEATURE_COLOURS["inner"]))

    with open(path, "w") as out:
        for name, colour in types:
            out.write(f"{name}\t{colour}\n")

        def mm_text(n):
            return f"{n} mismatch" + ("" if n == 1 else "es")

        out.write("startgroup\tFolmer_primers\n")
        for r in results:
            sid = clean_id(r["id"])
            if r["fwd_res"]:
                s, e = r["fwd_res"]
                out.write(f"{fwd_name} ({mm_text(r['fwd_mm'])})\t{sid}\t-1\t"
                          f"{s}\t{e}\t{fwd_name}\t{r['fwd_mm']}\n")
            if r["rev_res"]:
                s, e = r["rev_res"]
                out.write(f"{rev_name} ({mm_text(r['rev_mm'])}, "
                          f"reverse complement)\t{sid}\t-1\t"
                          f"{s}\t{e}\t{rev_name}\t{r['rev_mm']}\n")
            if include_inner and r["inner_res"]:
                s, e = r["inner_res"]
                out.write(f"inner region ({e - s + 1} bp)\t{sid}\t-1\t"
                          f"{s}\t{e}\tinner_region\n")
        out.write("endgroup\tFolmer_primers\n")


def _no_graph_row(length, marks):
    """Build a NO_GRAPH value string of `length` columns.
    `marks` maps 1-based column -> display character. Each value field is
    '<secondary structure>,<label>,<tooltip>'; leaving the first field empty
    stops the character being read as an RNA structure symbol."""
    cells = []
    for col in range(1, length + 1):
        char = marks.get(col)
        cells.append(f",{char}" if char else "")
    return "|".join(cells)


def write_jalview_annotation(results, alignment, fwd_name, rev_name, path):
    """Jalview alignment annotation file.

    Unlike the features file this works in alignment column coordinates, so it
    uses the consensus (modal) span across sequences. It writes a NO_GRAPH
    label row marking the primer columns, plus a SEQUENCE_GROUP definition
    that shades the inner region (amplicon interior) across every sequence.
    """
    length = alignment.get_alignment_length()
    fwd = consensus_span(results, "fwd_start", "fwd_end")
    rev = consensus_span(results, "rev_start", "rev_end")
    inner = consensus_span(results, "inner_start", "inner_end")

    marks = {}
    if fwd:
        for c in range(fwd["start"], fwd["end"] + 1):
            marks[c] = "F"
    if rev:
        for c in range(rev["start"], rev["end"] + 1):
            marks[c] = "R"

    with open(path, "w") as out:
        out.write("JALVIEW_ANNOTATION\n")
        out.write(f"# Primer sites for {fwd_name} / {rev_name}\n")
        out.write("# Columns are alignment positions (1-based, consensus "
                  "across sequences).\n")

        if marks:
            out.write("NO_GRAPH\tPrimer sites\t"
                      f"Binding sites for {fwd_name} (F) and {rev_name} (R)\t"
                      + _no_graph_row(length, marks) + "\n")
            out.write("COLOUR\tPrimer sites\t"
                      f"{FEATURE_COLOURS['forward']}\n")
            # Without showalllabs only the first letter of each run is drawn.
            out.write("ROWPROPERTIES\tPrimer sites\tcentrelabs=false\t"
                      "showalllabs=true\tscaletofit=true\n")

        groups = []
        if inner:
            groups.append(("Inner_region", inner["start"], inner["end"],
                           "inner", "Amplicon interior, primers excluded"))

        for gname, gstart, gend, key, desc in groups:
            # '*' selects every sequence in the alignment.
            out.write(f"SEQUENCE_GROUP\t{gname}\t{gstart}\t{gend}\t*\n")
        for gname, gstart, gend, key, desc in groups:
            out.write(f"PROPERTIES\t{gname}\tdescription={desc}\t"
                      f"colour={GROUP_COLOURS[key]}\toutlineColour=black\t"
                      f"displayBoxes=true\tdisplayText=true\n")


def summarise(results, span, fwd_name, rev_name, alignment, stream=sys.stderr):
    w = stream.write
    n = len(results)
    ok = sum(1 for r in results if r["status"] == "ok")
    w(f"\nSequences in alignment : {n}\n")
    w(f"Alignment length       : {alignment.get_alignment_length()} columns\n")
    w(f"Primer pair            : {fwd_name} / {rev_name}\n")
    w(f"Both primers located   : {ok}\n")
    for status, count in Counter(r["status"] for r in results).items():
        if status != "ok":
            w(f"  {status:<20} : {count}\n")

    if span is None:
        w("\nNo inner region could be determined.\n")
        return

    w("\nINNER REGION (alignment coordinates, 1-based inclusive)\n")
    w(f"  start column : {span['start']}"
      f"   ({span['start_agree']}/{span['n']} sequences agree;"
      f" observed {span['start_range'][0]}-{span['start_range'][1]})\n")
    w(f"  end column   : {span['end']}"
      f"   ({span['end_agree']}/{span['n']} sequences agree;"
      f" observed {span['end_range'][0]}-{span['end_range'][1]})\n")
    w(f"  width        : {span['end'] - span['start'] + 1} columns\n")

    lens = [r["inner_len"] for r in results if r["inner_len"] is not None]
    if lens:
        w(f"  ungapped length: min {min(lens)}, median "
          f"{sorted(lens)[len(lens) // 2]}, max {max(lens)} bp\n")
    w("\n")


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def resolve_primer(value, expect):
    """Accept either a built-in primer name or a literal sequence."""
    if value and set(value.upper()) <= VALID_CHARS:
        return ("custom", value.upper())
    for name, (orient, seq) in PRIMERS.items():
        if name.lower() == value.lower():
            if orient != expect:
                sys.stderr.write(
                    f"note: {name} is normally a "
                    f"{'forward' if orient == 'F' else 'reverse'} primer\n")
            return (name, seq)
    sys.exit(f"error: unknown primer '{value}' (use --list-primers)")


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Locate primer sites in an aligned FASTA and report the "
                    "alignment coordinates of the inner region.")
    p.add_argument("alignment", nargs="?", default="-",
                   help="aligned FASTA ('-' for stdin)")
    p.add_argument("-f", "--forward", default=DEFAULT_FWD,
                   help=f"forward primer name or sequence (default {DEFAULT_FWD})")
    p.add_argument("-r", "--reverse", default=DEFAULT_REV,
                   help=f"reverse primer name or sequence (default {DEFAULT_REV})")
    p.add_argument("-m", "--max-mismatch", type=int, default=4,
                   help="mismatches allowed per primer (default 4)")
    p.add_argument("--max-mismatch-rev", type=int, default=None,
                   help="override mismatch budget for the reverse primer")
    p.add_argument("-x", "--tail", type=int, default=None, metavar="N",
                   help="search using only the last N nucleotides (3' end) "
                        "of each primer, taken before the reverse primer is "
                        "reverse-complemented")
    p.add_argument("--in-format", default="fasta",
                   help="input alignment format (any Bio.AlignIO format; "
                        "default fasta)")
    p.add_argument("-o", "--out", default="-",
                   help="per-sequence TSV output (default stdout)")
    p.add_argument("--write-inner", metavar="FILE",
                   help="write the inner region of every sequence, sliced at "
                        "the consensus columns, to this file")
    p.add_argument("--out-format", default="fasta",
                   help="format for --write-inner (fasta, nexus, phylip, "
                        "clustal, stockholm; default fasta)")
    p.add_argument("--jalview-features", metavar="FILE",
                   help="write a Jalview sequence features file (per-sequence "
                        "residue coordinates)")
    p.add_argument("--jalview-annotation", metavar="FILE",
                   help="write a Jalview alignment annotation file (consensus "
                        "alignment column coordinates)")
    p.add_argument("--no-inner-feature", action="store_true",
                   help="omit the inner_region feature from the features file")
    p.add_argument("--list-primers", action="store_true",
                   help="print the built-in primer set and exit")
    args = p.parse_args(argv)

    if args.list_primers:
        for name, (orient, seq) in PRIMERS.items():
            print(f"{name:<12} {'fwd' if orient == 'F' else 'rev'}  {seq}")
        return 0

    fwd_name, fwd_seq = resolve_primer(args.forward, "F")
    rev_name, rev_seq = resolve_primer(args.reverse, "R")
    mm_r = args.max_mismatch if args.max_mismatch_rev is None else args.max_mismatch_rev

    if args.tail:
        fwd_seq = fwd_seq[-args.tail:]
        rev_seq = rev_seq[-args.tail:]

    # AlignIO enforces equal sequence lengths and raises if the input is
    # not actually aligned.
    handle = sys.stdin if args.alignment == "-" else args.alignment
    try:
        alignment = AlignIO.read(handle, args.in_format)
    except ValueError as exc:
        sys.exit(f"error: could not read alignment — {exc}")
    if len(alignment) == 0:
        sys.exit("error: no sequences read")

    results = analyse(alignment, fwd_seq, rev_seq, args.max_mismatch, mm_r)
    span = consensus_span(results, "inner_start", "inner_end")

    write_table(results, args.out)
    summarise(results, span, fwd_name, rev_name, alignment)

    if args.jalview_features:
        write_jalview_features(results, fwd_name, rev_name,
                               args.jalview_features,
                               include_inner=not args.no_inner_feature)
        sys.stderr.write(f"wrote {args.jalview_features} "
                         "(Jalview features, residue coordinates)\n")

    if args.jalview_annotation:
        write_jalview_annotation(results, alignment, fwd_name, rev_name,
                                 args.jalview_annotation)
        sys.stderr.write(f"wrote {args.jalview_annotation} "
                         "(Jalview annotation, alignment columns)\n")

    if args.write_inner:
        if span is None:
            write_slice(alignment, 1, alignment.get_alignment_length(),
                        args.write_inner, args.out_format)
            sys.stderr.write(f"wrote {args.write_inner} "
                             "(no primers located — untrimmed alignment, "
                             f"{args.out_format})\n")
        else:
            write_slice(alignment, span["start"], span["end"],
                        args.write_inner, args.out_format)
            sys.stderr.write(f"wrote {args.write_inner} "
                             f"(columns {span['start']}-{span['end']}, "
                             f"{args.out_format})\n")

    return 0


if __name__ == "__main__":
    sys.exit(main())
