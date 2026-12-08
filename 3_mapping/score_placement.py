#!/usr/bin/env python3
"""Count misplaced reads: compare where each simulated read was mapped with
where it truly came from.

The reads were simulated from the held-out chimp haplotype, so their true
positions are in that haplotype's coordinates. The BAMs are in CHM13 or
in-graph chimp coordinates. A minimap2 alignment (PAF with a cg:Z CIGAR) of the
held-out region to each reference lifts every true position across.

A read counts as correctly placed when the middle of its mapped alignment lies
within --tol bp of the lifted middle of its true origin. Using the middle
instead of the start makes the test work the same on both strands and
tolerates small indels between the species.

Usage (score_placement.sh runs it):
  score_placement.py --truth TRUTH.sam [--tol 150] [--min-sec-len 10000] \
      METHOD:MAPPED.bam:LIFT.paf [METHOD:MAPPED.bam:LIFT.paf ...]

Output (stdout, tab-separated), one row per METHOD:
  reads            primary read records in the BAM
  truth_lifted     reads whose true middle lifts onto the reference through
                   the primary (orthologous) alignment
  no_truth         reads with no lifted position (sequence missing from the
                   reference, e.g. chimp-specific insertions); not scored
  mapped           scored reads (truth_lifted) that the mapper placed
  correct          mapped within tol of the orthologous position
  misplaced        mapped, but not within tol of the orthologous position
  pct_misplaced    misplaced / mapped x 100
  misplaced_q30    misplaced reads the mapper was confident in (MAPQ >= 30)
  misplaced_anycopy  misplaced even when any aligned copy counts as correct
                   (secondary alignments >= min-sec-len, i.e. segmental
                   duplicates such as the extra glycophorin block)
"""

import argparse
import bisect
import re
import subprocess
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MAX_GAP_FILL = 50   # a true middle inside a short insertion lifts to the base before it
BIN = 1_000         # query bin size for block lookup


def ref_span(cigar):
    """Reference bases an alignment covers (M, D, N, =, X)."""
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in "MDN=X")


def read_sam(path):
    """Yield (name, flag, pos0, mapq, cigar) for primary records of a SAM/BAM."""
    if path.endswith(".sam"):
        handle = open(path)
        proc = None
    else:
        proc = subprocess.Popen(["samtools", "view", path],
                                stdout=subprocess.PIPE, text=True)
        handle = proc.stdout
    for line in handle:
        if line.startswith("@"):
            continue
        f = line.split("\t", 6)
        flag = int(f[1])
        if flag & 0x900:          # secondary or supplementary: count each read once
            continue
        yield f[0], flag, int(f[3]) - 1, int(f[4]), f[5]
    handle.close()
    if proc is not None and proc.wait() != 0:
        sys.exit(f"ERROR: samtools view failed on {path}")


def mid_of(pos0, cigar):
    """0-based middle base of an alignment on the reference."""
    return pos0 + ref_span(cigar) // 2


class Lifter:
    """Lift positions on the query (held-out haplotype) onto the target
    (reference) through the aligned blocks of a PAF file."""

    def __init__(self, paf_path, min_sec_len):
        self.bins = {}     # bin -> list of (qs, qe, ts, slope, is_primary)
        n_pri = n_sec = 0
        with open(paf_path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                tags = dict((t[:2], t[5:]) for t in f[12:])
                if "cg" not in tags:
                    sys.exit(f"ERROR: {paf_path} has no cg:Z CIGAR (run minimap2 with -c)")
                primary = tags.get("tp") == "P"
                if not primary and int(f[10]) < min_sec_len:
                    continue      # short secondary hit (a repeat), not a duplicated copy
                n_pri += primary
                n_sec += not primary
                self._add_record(int(f[2]), int(f[3]), f[4], int(f[7]),
                                 tags["cg"], primary)
        for blocks in self.bins.values():
            blocks.sort()
        print(f"[lift] {paf_path}: {n_pri} primary, {n_sec} secondary alignments used",
              file=sys.stderr)

    def _block(self, qs, qe, ts, slope, primary):
        # t(q) = ts + slope * (q - qs) for qs <= q < qe; slope 0 = gap fill
        for b in range(qs // BIN, (qe - 1) // BIN + 1):
            self.bins.setdefault(b, []).append((qs, qe, ts, slope, primary))

    def _add_record(self, qstart, qend, strand, tstart, cigar, primary):
        t = tstart
        if strand == "+":
            q = qstart
            for n, op in CIGAR_RE.findall(cigar):
                n = int(n)
                if op in "M=X":
                    self._block(q, q + n, t, 1, primary)
                    q += n
                    t += n
                elif op == "I":
                    if n <= MAX_GAP_FILL:
                        self._block(q, q + n, max(t - 1, tstart), 0, primary)
                    q += n
                elif op in "DN":
                    t += n
        else:
            # Reverse strand: the CIGAR walks the target forwards and the query backwards.
            q_hi = qend
            for n, op in CIGAR_RE.findall(cigar):
                n = int(n)
                if op in "M=X":
                    self._block(q_hi - n, q_hi, t + n - 1, -1, primary)
                    q_hi -= n
                    t += n
                elif op == "I":
                    if n <= MAX_GAP_FILL:
                        self._block(q_hi - n, q_hi, max(t - 1, tstart), 0, primary)
                    q_hi -= n
                elif op in "DN":
                    t += n

    def lift(self, q):
        """Return (primary_positions, all_positions) for query position q."""
        pri, every = [], []
        blocks = self.bins.get(q // BIN, [])
        i = bisect.bisect_right(blocks, (q, float("inf")))
        for qs, qe, ts, slope, primary in blocks[:i]:
            if qs <= q < qe:
                t = ts + slope * (q - qs)
                every.append(t)
                if primary:
                    pri.append(t)
        return pri, every


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True,
                    help="SAM/BAM of the simulated reads on the held-out haplotype")
    ap.add_argument("--tol", type=int, default=150,
                    help="max distance (bp) between mapped and lifted true middles")
    ap.add_argument("--min-sec-len", type=int, default=10_000,
                    help="shortest secondary alignment counted as a duplicated copy")
    ap.add_argument("runs", nargs="+", metavar="METHOD:BAM:PAF")
    args = ap.parse_args()

    truth = {}
    for name, flag, pos0, _mapq, cigar in read_sam(args.truth):
        if flag & 4:
            continue
        truth[(name, flag & 0xC0)] = mid_of(pos0, cigar)   # 0xC0 = mate 1/2 (paired-end)
    if not truth:
        sys.exit("ERROR: no true positions read from --truth")
    print(f"[truth] {len(truth)} reads with a true position", file=sys.stderr)

    lifters = {}
    cols = ["method", "reads", "truth_lifted", "no_truth", "mapped", "correct",
            "misplaced", "pct_misplaced", "misplaced_q30", "misplaced_anycopy"]
    print("\t".join(cols))
    for run in args.runs:
        method, bam, paf = run.split(":")
        if paf not in lifters:
            lifters[paf] = Lifter(paf, args.min_sec_len)
        lifter = lifters[paf]
        c = dict.fromkeys(cols[1:], 0)
        missing = 0
        for name, flag, pos0, mapq, cigar in read_sam(bam):
            c["reads"] += 1
            key = (name, flag & 0xC0)
            if key not in truth:
                missing += 1
                continue
            pri, every = lifter.lift(truth[key])
            if not pri:
                c["no_truth"] += 1
                continue
            c["truth_lifted"] += 1
            if flag & 4:
                continue
            c["mapped"] += 1
            m = mid_of(pos0, cigar)
            if any(abs(m - t) <= args.tol for t in pri):
                c["correct"] += 1
                continue
            c["misplaced"] += 1
            if mapq >= 30:
                c["misplaced_q30"] += 1
            if not any(abs(m - t) <= args.tol for t in every):
                c["misplaced_anycopy"] += 1
        if missing:
            print(f"[warn] {method}: {missing} reads not in the truth file", file=sys.stderr)
        c["pct_misplaced"] = f"{100 * c['misplaced'] / c['mapped']:.3f}" if c["mapped"] else "NA"
        print("\t".join([method] + [str(c[k]) for k in cols[1:]]))


if __name__ == "__main__":
    main()
