"""
Bioinformatics Data Processor
==============================
Scripting Workshop Project

Features:
  1. FASTA file parser (with validation)
  2. GC content calculation + sliding window + matplotlib plot
  3. Reverse complement
  4. ORF (Open Reading Frame) finder
  5. Codon usage table
  6. Sequence alignment — Needleman-Wunsch (global) & Smith-Waterman (local)
  7. Mutation analysis (SNP detection, Ti/Tv ratio, Hamming distance)
  8. Output report saved to file
  9. CLI with argparse
"""

import re
import os
import sys
import csv
import argparse
import statistics
from collections import Counter

# ── Optional: matplotlib (for GC plot) ──────────────────────────────────────
try:
    import matplotlib.pyplot as plt
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False

# ─────────────────────────────────────────────────────────────────────────────
# CONSTANTS
# ─────────────────────────────────────────────────────────────────────────────

VALID_DNA_BASES   = set("ATGCN")
VALID_RNA_BASES   = set("AUGCN")
COMPLEMENT_MAP    = str.maketrans("ATGCatgc", "TACGtacg")
TRANSITION_PAIRS  = {frozenset({"A", "G"}), frozenset({"C", "T"})}

CODON_TABLE = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "Stop","TAG": "Stop",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "Stop","TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}

STOP_CODONS = {"TAA", "TAG", "TGA"}


# ─────────────────────────────────────────────────────────────────────────────
# 1. FASTA FILE PARSER
# ─────────────────────────────────────────────────────────────────────────────

def is_dna_sequence(sequence: str) -> bool:
    """Return True if every base in the sequence is a valid DNA base."""
    return set(sequence.upper()).issubset(VALID_DNA_BASES)


def is_rna_sequence(sequence: str) -> bool:
    """Return True if the sequence looks like RNA (contains U, no T)."""
    upper = sequence.upper()
    return "U" in upper and "T" not in upper and set(upper).issubset(VALID_RNA_BASES)


def parse_fasta(filepath: str) -> list[tuple[str, str]]:
    """
    Parse a FASTA file and return a list of (header, sequence) tuples.

    Raises:
        FileNotFoundError: If the file path does not exist.
        ValueError: If the file contains no valid FASTA entries.
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"FASTA file not found: {filepath}")

    with open(filepath, "r") as fh:
        content = fh.read()

    pattern = re.compile(r">(.*?)\n([^>]+)", re.DOTALL)
    matches = pattern.findall(content)

    if not matches:
        raise ValueError("No valid FASTA entries found. Check your file format.")

    sequences = []
    for header, seq in matches:
        clean_seq = re.sub(r"\s+", "", seq).upper()

        # Validate: warn about unknown characters but still include the sequence
        if is_dna_sequence(clean_seq):
            seq_type = "DNA"
        elif is_rna_sequence(clean_seq):
            seq_type = "RNA"
        else:
            seq_type = "Protein"

        sequences.append((header.strip(), clean_seq, seq_type))

    return sequences


def display_fasta_summary(sequences: list) -> None:
    """Print a formatted summary of all parsed FASTA sequences."""
    print("\n" + "=" * 60)
    print("  FASTA FILE PARSER RESULTS")
    print("=" * 60)
    for i, (header, seq, seq_type) in enumerate(sequences, 1):
        display_seq = seq if len(seq) <= 60 else seq[:57] + "..."
        print(f"\n  [{i}] >{header}")
        print(f"      Type    : {seq_type}")
        print(f"      Length  : {len(seq)} bp/aa")
        print(f"      Sequence: {display_seq}")


# ─────────────────────────────────────────────────────────────────────────────
# 2. GC CONTENT CALCULATION
# ─────────────────────────────────────────────────────────────────────────────

def calculate_gc_content(sequence: str) -> tuple[float, Counter]:
    """
    Calculate GC content percentage and nucleotide composition.

    Returns:
        (gc_percent, Counter of bases)
    """
    seq = sequence.upper()
    counts = Counter(seq)
    total = len(seq)
    if total == 0:
        return 0.0, counts
    gc_count = counts.get("G", 0) + counts.get("C", 0)
    return round((gc_count / total) * 100, 2), counts


def sliding_window_gc(sequence: str, window_size: int = 10) -> list[tuple[int, int, float]]:
    """
    Calculate GC content over a sliding window across the sequence.

    Returns:
        List of (start, end, gc_percent) tuples.
    """
    results = []
    for i in range(len(sequence) - window_size + 1):
        window = sequence[i : i + window_size]
        gc, _ = calculate_gc_content(window)
        results.append((i, i + window_size - 1, gc))
    return results


def plot_gc_content(sequence: str, header: str, window_size: int = 10,
                    save_path: str = None) -> None:
    """
    Plot sliding-window GC content using matplotlib.

    Args:
        sequence   : DNA sequence string.
        header     : Sequence name for the plot title.
        window_size: Size of the sliding window.
        save_path  : If provided, save the plot to this file path.
    """
    if not MATPLOTLIB_AVAILABLE:
        print("  [Plot] matplotlib not installed — skipping plot. "
              "Install with: pip install matplotlib")
        return

    windows = sliding_window_gc(sequence, window_size)
    positions = [w[0] for w in windows]
    gc_values = [w[2] for w in windows]

    fig, ax = plt.subplots(figsize=(12, 4))
    ax.plot(positions, gc_values, color="#2196F3", linewidth=1.5, label=f"GC% (w={window_size})")
    ax.axhline(y=50, color="#F44336", linestyle="--", linewidth=1, alpha=0.7, label="50% line")
    ax.fill_between(positions, gc_values, 50, alpha=0.15, color="#2196F3")
    ax.set_xlabel("Position (bp)")
    ax.set_ylabel("GC Content (%)")
    ax.set_title(f"Sliding Window GC Content — {header}")
    ax.legend()
    ax.set_ylim(0, 100)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=150)
        print(f"  [Plot] GC content plot saved → {save_path}")
    else:
        plt.show()
    plt.close()


def display_gc_results(sequences: list, window_size: int = 10,
                        save_plots: bool = False) -> None:
    """Print GC content analysis for all DNA/RNA sequences."""
    print("\n" + "=" * 60)
    print("  GC CONTENT ANALYSIS")
    print("=" * 60)

    gc_values = []
    for header, seq, seq_type in sequences:
        gc, counts = calculate_gc_content(seq)
        gc_values.append(gc)

        label = ("AT-rich (low GC)" if gc < 40
                 else "GC-rich" if gc > 60
                 else "Balanced")

        print(f"\n  Sequence      : {header}")
        print(f"  GC Content    : {gc}%  [{label}]")
        print(f"  Composition   : "
              f"A={counts.get('A',0)}  T={counts.get('T',0)}  "
              f"G={counts.get('G',0)}  C={counts.get('C',0)}")

        # Sliding window summary
        windows = sliding_window_gc(seq, window_size)
        if windows:
            wgc = [w[2] for w in windows]
            print(f"  Sliding GC    : min={min(wgc)}%  max={max(wgc)}%  "
                  f"mean={round(statistics.mean(wgc), 2)}%  (window={window_size})")

        # Plot
        plot_path = f"gc_plot_{re.sub(r'[^a-zA-Z0-9]','_', header)}.png" if save_plots else None
        plot_gc_content(seq, header, window_size, save_path=plot_path)

    if len(gc_values) > 1:
        print(f"\n  Dataset GC Mean   : {round(statistics.mean(gc_values), 2)}%")
        print(f"  Dataset GC StdDev : {round(statistics.stdev(gc_values), 2)}%")


# ─────────────────────────────────────────────────────────────────────────────
# 3. REVERSE COMPLEMENT
# ─────────────────────────────────────────────────────────────────────────────

def reverse_complement(sequence: str) -> str:
    """
    Return the reverse complement of a DNA sequence.

    Example: ATGC -> GCAT
    """
    return sequence.upper().translate(COMPLEMENT_MAP)[::-1]


def display_reverse_complements(sequences: list) -> None:
    """Print reverse complement for each DNA sequence."""
    print("\n" + "=" * 60)
    print("  REVERSE COMPLEMENT")
    print("=" * 60)
    for header, seq, seq_type in sequences:
        rc = reverse_complement(seq)
        print(f"\n  Sequence : {header}")
        print(f"  5'→3'    : {seq[:60]}{'...' if len(seq)>60 else ''}")
        print(f"  RevComp  : {rc[:60]}{'...' if len(rc)>60 else ''}")


# ─────────────────────────────────────────────────────────────────────────────
# 4. ORF FINDER
# ─────────────────────────────────────────────────────────────────────────────

def find_orfs(sequence: str, min_length: int = 30) -> list[dict]:
    """
    Find all Open Reading Frames (ORFs) in a DNA sequence.
    Searches all 6 reading frames (3 forward + 3 reverse complement).

    Args:
        sequence  : DNA sequence.
        min_length: Minimum ORF length in nucleotides (default 30).

    Returns:
        List of dicts with keys: frame, start, end, length, protein.
    """
    orfs = []
    seq = sequence.upper()
    rc  = reverse_complement(seq)

    for strand_label, strand_seq in [("+", seq), ("-", rc)]:
        for frame in range(3):
            i = frame
            while i <= len(strand_seq) - 3:
                codon = strand_seq[i:i+3]
                if codon == "ATG":
                    # Found start codon — scan for stop codon
                    protein = []
                    j = i
                    while j <= len(strand_seq) - 3:
                        c = strand_seq[j:j+3]
                        aa = CODON_TABLE.get(c, "?")
                        if aa == "Stop":
                            orf_len = j + 3 - i
                            if orf_len >= min_length:
                                orfs.append({
                                    "strand": strand_label,
                                    "frame" : frame + 1,
                                    "start" : i + 1,
                                    "end"   : j + 3,
                                    "length": orf_len,
                                    "protein": "".join(protein),
                                })
                            break
                        protein.append(aa)
                        j += 3
                i += 3

    # Sort by length descending
    orfs.sort(key=lambda x: x["length"], reverse=True)
    return orfs


def display_orfs(sequences: list, min_orf_len: int = 30) -> None:
    """Print ORF finder results for each DNA sequence."""
    print("\n" + "=" * 60)
    print("  OPEN READING FRAME (ORF) FINDER")
    print("=" * 60)
    for header, seq, seq_type in sequences:
        print(f"\n  Sequence : {header}  ({len(seq)} bp)")
        orfs = find_orfs(seq, min_length=min_orf_len)
        if not orfs:
            print(f"  No ORFs ≥ {min_orf_len} bp found.")
            continue
        print(f"  Found {len(orfs)} ORF(s) ≥ {min_orf_len} bp\n")
        print(f"  {'#':<4} {'Strand':<7} {'Frame':<6} {'Start':<7} "
              f"{'End':<7} {'Length':<8} Protein (preview)")
        print("  " + "-" * 65)
        for k, orf in enumerate(orfs[:10], 1):   # show top 10
            prot_preview = orf["protein"][:20] + ("..." if len(orf["protein"]) > 20 else "")
            print(f"  {k:<4} {orf['strand']:<7} {orf['frame']:<6} "
                  f"{orf['start']:<7} {orf['end']:<7} {orf['length']:<8} {prot_preview}")


# ─────────────────────────────────────────────────────────────────────────────
# 5. CODON USAGE TABLE
# ─────────────────────────────────────────────────────────────────────────────

def codon_usage(sequence: str) -> dict[str, dict]:
    """
    Calculate codon usage frequency from a DNA sequence.

    Returns:
        Dict mapping each codon to its count, amino acid, and frequency (%).
    """
    seq = sequence.upper()
    codon_counts: Counter = Counter()

    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        if len(codon) == 3 and set(codon).issubset(VALID_DNA_BASES):
            codon_counts[codon] += 1

    total = sum(codon_counts.values())
    result = {}
    for codon, count in sorted(codon_counts.items()):
        aa = CODON_TABLE.get(codon, "?")
        result[codon] = {
            "amino_acid": aa,
            "count"     : count,
            "frequency" : round((count / total) * 100, 2) if total > 0 else 0.0,
        }
    return result


def display_codon_usage(sequences: list) -> None:
    """Print codon usage table for each DNA sequence."""
    print("\n" + "=" * 60)
    print("  CODON USAGE TABLE")
    print("=" * 60)
    for header, seq, seq_type in sequences:
        usage = codon_usage(seq)
        if not usage:
            continue
        print(f"\n  Sequence : {header}")
        print(f"  {'Codon':<8} {'Amino Acid':<12} {'Count':<8} Frequency")
        print("  " + "-" * 40)
        for codon, data in usage.items():
            print(f"  {codon:<8} {data['amino_acid']:<12} "
                  f"{data['count']:<8} {data['frequency']}%")


# ─────────────────────────────────────────────────────────────────────────────
# 6. SEQUENCE ALIGNMENT
# ─────────────────────────────────────────────────────────────────────────────

def needleman_wunsch(seq1: str, seq2: str,
                     match: int = 1, mismatch: int = -1,
                     gap: int = -2) -> tuple:
    """
    Global sequence alignment using the Needleman-Wunsch algorithm.

    Returns:
        (aligned_seq1, aligned_seq2, match_line, score, identity_percent)
    """
    m, n = len(seq1), len(seq2)
    score_matrix = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        score_matrix[i][0] = i * gap
    for j in range(n + 1):
        score_matrix[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = score_matrix[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
            up   = score_matrix[i-1][j] + gap
            left = score_matrix[i][j-1] + gap
            score_matrix[i][j] = max(diag, up, left)

    # Traceback
    aligned1, aligned2 = "", ""
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            diag_score = score_matrix[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
        if i > 0 and j > 0 and score_matrix[i][j] == diag_score:
            aligned1 = seq1[i-1] + aligned1
            aligned2 = seq2[j-1] + aligned2
            i -= 1; j -= 1
        elif i > 0 and score_matrix[i][j] == score_matrix[i-1][j] + gap:
            aligned1 = seq1[i-1] + aligned1
            aligned2 = "-" + aligned2
            i -= 1
        else:
            aligned1 = "-" + aligned1
            aligned2 = seq2[j-1] + aligned2
            j -= 1

    match_line = "".join(
        "|" if a == b else (" " if "-" in (a, b) else ".")
        for a, b in zip(aligned1, aligned2)
    )
    identity = match_line.count("|") / len(aligned1) * 100 if aligned1 else 0
    return aligned1, aligned2, match_line, score_matrix[m][n], round(identity, 2)


def smith_waterman(seq1: str, seq2: str,
                   match: int = 2, mismatch: int = -1,
                   gap: int = -2) -> tuple:
    """
    Local sequence alignment using the Smith-Waterman algorithm.

    Returns:
        (aligned_seq1, aligned_seq2, match_line, score, identity_percent)
    """
    m, n = len(seq1), len(seq2)
    score_matrix = [[0] * (n + 1) for _ in range(m + 1)]
    max_score, max_pos = 0, (0, 0)

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = score_matrix[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
            up   = score_matrix[i-1][j] + gap
            left = score_matrix[i][j-1] + gap
            score_matrix[i][j] = max(0, diag, up, left)
            if score_matrix[i][j] > max_score:
                max_score = score_matrix[i][j]
                max_pos   = (i, j)

    # Traceback from max position
    aligned1, aligned2 = "", ""
    i, j = max_pos
    while i > 0 and j > 0 and score_matrix[i][j] > 0:
        diag_score = score_matrix[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
        if score_matrix[i][j] == diag_score:
            aligned1 = seq1[i-1] + aligned1
            aligned2 = seq2[j-1] + aligned2
            i -= 1; j -= 1
        elif score_matrix[i][j] == score_matrix[i-1][j] + gap:
            aligned1 = seq1[i-1] + aligned1
            aligned2 = "-" + aligned2
            i -= 1
        else:
            aligned1 = "-" + aligned1
            aligned2 = seq2[j-1] + aligned2
            j -= 1

    match_line = "".join(
        "|" if a == b else (" " if "-" in (a, b) else ".")
        for a, b in zip(aligned1, aligned2)
    )
    identity = match_line.count("|") / len(aligned1) * 100 if aligned1 else 0
    return aligned1, aligned2, match_line, max_score, round(identity, 2)


def display_alignment(seq1_name: str, seq2_name: str,
                      seq1: str, seq2: str) -> None:
    """Print both global (NW) and local (SW) alignment results."""
    print("\n" + "=" * 60)
    print("  SEQUENCE ALIGNMENT")
    print("=" * 60)

    for algo_name, algo_fn in [
        ("Needleman-Wunsch (Global)", needleman_wunsch),
        ("Smith-Waterman  (Local) ", smith_waterman),
    ]:
        a1, a2, mline, score, identity = algo_fn(seq1, seq2)
        print(f"\n  ── {algo_name} ──")
        print(f"  Aligning : '{seq1_name}'  vs  '{seq2_name}'")
        print(f"\n  Seq1 : {a1}")
        print(f"         {mline}")
        print(f"  Seq2 : {a2}")
        print(f"\n  Score    : {score}")
        print(f"  Identity : {identity}%")
        print(f"  Gaps(S1) : {a1.count('-')}   Gaps(S2) : {a2.count('-')}")


# ─────────────────────────────────────────────────────────────────────────────
# 7. MUTATION ANALYSIS
# ─────────────────────────────────────────────────────────────────────────────

def hamming_distance(seq1: str, seq2: str) -> int:
    """
    Calculate Hamming distance between two equal-length sequences.
    Raises ValueError if lengths differ.
    """
    if len(seq1) != len(seq2):
        raise ValueError(f"Hamming distance requires equal-length sequences "
                         f"(got {len(seq1)} vs {len(seq2)}).")
    return sum(a != b for a, b in zip(seq1, seq2))


def classify_mutation(ref_base: str, alt_base: str) -> str:
    """Classify a SNP as Transition (Ti) or Transversion (Tv)."""
    pair = frozenset({ref_base.upper(), alt_base.upper()})
    return "Transition (Ti)" if pair in TRANSITION_PAIRS else "Transversion (Tv)"


def analyze_mutations(reference: str, query: str) -> tuple[list[dict], str, str]:
    """
    Detect all point mutations (SNPs), insertions, and deletions
    between a reference and a query sequence.

    Returns:
        (mutations_list, aligned_reference, aligned_query)
    """
    if len(reference) != len(query):
        ref_al, qry_al, _, _, _ = needleman_wunsch(reference, query)
    else:
        ref_al, qry_al = reference, query

    mutations = []
    for i, (r, q) in enumerate(zip(ref_al, qry_al)):
        if r == q:
            continue
        if r == "-":
            mut_type = "Insertion"
        elif q == "-":
            mut_type = "Deletion"
        else:
            mut_type = classify_mutation(r, q)
        mutations.append({"position": i + 1, "ref": r, "alt": q, "type": mut_type})

    return mutations, ref_al, qry_al


def mutation_statistics(mutations: list[dict]) -> dict:
    """Generate summary statistics for a list of detected mutations."""
    if not mutations:
        return {}
    type_counts = Counter(m["type"] for m in mutations)
    ti_count = sum(v for k, v in type_counts.items() if "Transition" in k)
    tv_count = sum(v for k, v in type_counts.items() if "Transversion" in k)
    return {
        "total"    : len(mutations),
        "types"    : dict(type_counts),
        "Ti/Tv"    : round(ti_count / tv_count, 2) if tv_count > 0 else "N/A",
    }


def display_mutation_analysis(ref_name: str, qry_name: str,
                               reference: str, query: str) -> None:
    """Print full mutation analysis between reference and query."""
    print("\n" + "=" * 60)
    print("  MUTATION ANALYSIS")
    print("=" * 60)

    mutations, ref_al, qry_al = analyze_mutations(reference, query)
    stats = mutation_statistics(mutations)

    print(f"\n  Reference : {ref_name}")
    print(f"  Query     : {qry_name}")

    # Hamming distance (only if same length)
    if len(reference) == len(query):
        hd = hamming_distance(reference, query)
        print(f"  Hamming Distance : {hd}  "
              f"({round(hd/len(reference)*100, 2)}% of positions differ)")

    if not mutations:
        print("\n  ✓ Sequences are identical — no mutations detected.")
        return

    print(f"\n  {'POS':<6} {'REF':<6} {'ALT':<6} TYPE")
    print("  " + "-" * 42)
    for m in mutations:
        print(f"  {m['position']:<6} {m['ref']:<6} {m['alt']:<6} {m['type']}")

    print(f"\n  Summary:")
    print(f"    Total Mutations : {stats['total']}")
    for mtype, count in stats["types"].items():
        print(f"    {mtype:<32}: {count}")
    print(f"    Ti/Tv Ratio     : {stats['Ti/Tv']}")


# ─────────────────────────────────────────────────────────────────────────────
# 8. REPORT WRITER
# ─────────────────────────────────────────────────────────────────────────────

def write_report(sequences: list, dna_seqs: list, output_path: str = "report.txt") -> None:
    """
    Write a plain-text summary report to disk.

    Args:
        sequences  : Full list of parsed (header, seq, type) tuples.
        dna_seqs   : Filtered list of DNA sequences only.
        output_path: File path for the report.
    """
    with open(output_path, "w") as fh:
        fh.write("BIOINFORMATICS DATA PROCESSOR — REPORT\n")
        fh.write("=" * 60 + "\n\n")

        fh.write("SEQUENCES PARSED\n")
        fh.write("-" * 40 + "\n")
        for header, seq, seq_type in sequences:
            fh.write(f"  {header}  |  {seq_type}  |  {len(seq)} bp\n")

        fh.write("\nGC CONTENT\n")
        fh.write("-" * 40 + "\n")
        for header, seq, seq_type in dna_seqs:
            gc, _ = calculate_gc_content(seq)
            fh.write(f"  {header}: {gc}%\n")

        if len(dna_seqs) >= 2:
            h1, s1, _ = dna_seqs[0]
            h2, s2, _ = dna_seqs[1]
            fh.write("\nALIGNMENT (first two DNA sequences)\n")
            fh.write("-" * 40 + "\n")
            a1, a2, mline, score, identity = needleman_wunsch(s1[:80], s2[:80])
            fh.write(f"  Score: {score}  Identity: {identity}%\n")
            fh.write(f"  {a1}\n  {mline}\n  {a2}\n")

            fh.write("\nMUTATION ANALYSIS\n")
            fh.write("-" * 40 + "\n")
            mutations, _, _ = analyze_mutations(s1[:80], s2[:80])
            stats = mutation_statistics(mutations)
            fh.write(f"  Total mutations: {stats.get('total', 0)}\n")
            fh.write(f"  Ti/Tv ratio    : {stats.get('Ti/Tv', 'N/A')}\n")

        fh.write("\n" + "=" * 60 + "\n")
        fh.write("END OF REPORT\n")

    print(f"\n  [Report] Saved → {output_path}")


def write_mutations_csv(ref_name: str, qry_name: str,
                        reference: str, query: str,
                        output_path: str = "mutations.csv") -> None:
    """
    Export mutation data to a CSV file for downstream analysis.

    Args:
        ref_name   : Label for reference sequence.
        qry_name   : Label for query sequence.
        reference  : Reference sequence string.
        query      : Query sequence string.
        output_path: Output CSV file path.
    """
    mutations, _, _ = analyze_mutations(reference, query)
    with open(output_path, "w", newline="") as csvfile:
        fieldnames = ["position", "ref", "alt", "type"]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(mutations)
    print(f"  [CSV]    Mutations exported → {output_path}")


# ─────────────────────────────────────────────────────────────────────────────
# SAMPLE FASTA CREATOR
# ─────────────────────────────────────────────────────────────────────────────

def create_sample_fasta(filepath: str = "sample.fasta") -> str:
    """Write a sample multi-entry FASTA file for demo/testing."""
    content = """\
>Seq1_Human_BRCA1
ATGCGATCGATCGATCGGCATCGATCGATCGTAGCTAGCTAGCTAGCGATCGATCGATCG
GCATCGATCGATCGTAGCTAGCTAGCTAGCGATCGATCGATCGGCATCGATCGATCGTAG
>Seq2_Mouse_BRCA1
ATGCGATCGATCGAACGGCATCGATCGATCGTAGCTAGCTAGCTAGCGATCGATCGATCG
GCATCGATCGATCGAAGCTAGCTAGCTAGCGATCGATCGATCGGCATCGATCGATCGTAG
>Seq3_Chimp_BRCA1
ATGCGATCGATCGATCGGCATCGATCGATCGTAGCTAGCTAGCTAGCGATCGATCGATCG
GCATCGATCGATCGTAGCTAGCTAGCTAGCGATCGATCGATCGGCATCGATCGATCGAAG
"""
    with open(filepath, "w") as fh:
        fh.write(content)
    print(f"  Sample FASTA created → {filepath}")
    return filepath


# ─────────────────────────────────────────────────────────────────────────────
# MAIN PIPELINE
# ─────────────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Bioinformatics Data Processor — Scripting Workshop"
    )
    parser.add_argument(
        "fasta", nargs="?", default=None,
        help="Path to input FASTA file (omit to use built-in sample)"
    )
    parser.add_argument(
        "--window", type=int, default=10,
        help="Sliding window size for GC content (default: 10)"
    )
    parser.add_argument(
        "--min-orf", type=int, default=30,
        help="Minimum ORF length in bp to report (default: 30)"
    )
    parser.add_argument(
        "--save-plots", action="store_true",
        help="Save GC content plots as PNG files instead of displaying them"
    )
    parser.add_argument(
        "--report", type=str, default="report.txt",
        help="Output path for the text report (default: report.txt)"
    )
    parser.add_argument(
        "--csv", type=str, default="mutations.csv",
        help="Output path for mutations CSV (default: mutations.csv)"
    )
    args = parser.parse_args()

    print("\n" + "█" * 60)
    print("  BIOINFORMATICS DATA PROCESSOR")
    print("  Scripting Workshop Project")
    print("█" * 60)

    # ── Input ────────────────────────────────────────────────────────────────
    if args.fasta:
        fasta_path = args.fasta
    else:
        print("\n  No FASTA file provided. Creating sample file...")
        fasta_path = create_sample_fasta("sample.fasta")

    # ── Step 1 : Parse FASTA ─────────────────────────────────────────────────
    sequences = parse_fasta(fasta_path)
    display_fasta_summary(sequences)

    # Split into DNA vs other
    dna_seqs  = [(h, s, t) for h, s, t in sequences if t == "DNA"]
    prot_seqs = [(h, s, t) for h, s, t in sequences if t == "Protein"]

    # ── Step 2 : GC Content ──────────────────────────────────────────────────
    if dna_seqs:
        display_gc_results(dna_seqs, window_size=args.window,
                           save_plots=args.save_plots)
    else:
        print("\n  [GC Content] No DNA sequences detected — skipping.")

    # ── Step 3 : Reverse Complement ──────────────────────────────────────────
    if dna_seqs:
        display_reverse_complements(dna_seqs)

    # ── Step 4 : ORF Finder ──────────────────────────────────────────────────
    if dna_seqs:
        display_orfs(dna_seqs, min_orf_len=args.min_orf)

    # ── Step 5 : Codon Usage ─────────────────────────────────────────────────
    if dna_seqs:
        display_codon_usage(dna_seqs)

    # ── Step 6 : Alignment ───────────────────────────────────────────────────
    if len(dna_seqs) >= 2:
        h1, s1, _ = dna_seqs[0]
        h2, s2, _ = dna_seqs[1]
        display_alignment(h1, h2, s1[:80], s2[:80])
    else:
        print("\n  [Alignment] Need ≥ 2 DNA sequences to align — skipping.")

    # ── Step 7 : Mutation Analysis ───────────────────────────────────────────
    if len(dna_seqs) >= 2:
        h1, s1, _ = dna_seqs[0]
        h2, s2, _ = dna_seqs[1]
        display_mutation_analysis(h1, h2, s1[:80], s2[:80])

    # ── Step 8 : Save outputs ────────────────────────────────────────────────
    write_report(sequences, dna_seqs, output_path=args.report)
    if len(dna_seqs) >= 2:
        h1, s1, _ = dna_seqs[0]
        h2, s2, _ = dna_seqs[1]
        write_mutations_csv(h1, h2, s1[:80], s2[:80], output_path=args.csv)

    print("\n" + "=" * 60)
    print("  PROCESSING COMPLETE")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()