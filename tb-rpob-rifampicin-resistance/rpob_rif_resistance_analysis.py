"""
Rifampicin resistance mutation analysis for Mycobacterium tuberculosis rpoB.

Fetches the H37Rv rpoB reference (NP_215181.1 / Rv0667) and a batch of
real clinical rpoB partial-CDS sequences from NCBI, aligns each isolate to
the reference, screens the Rifampicin Resistance Determining Region (RRDR,
H37Rv codons 507-533) for amino-acid changes, cross-references them against
known resistance mutations, and writes CSV reports, a full alignment
report, and a set of summary figures.

Usage
-----
    python rpob_rif_resistance_analysis.py [--n-isolates N] [--refetch]

Sequences are cached under data/ after the first run; pass --refetch (or
delete data/isolates_rpoB.fasta) to pull a fresh batch from NCBI.
"""

import argparse
import os
import re
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Align, Entrez, SeqIO
from Bio.Seq import Seq

# Entrez requires a contact email. Override with your own address via the
# NCBI_ENTREZ_EMAIL environment variable rather than editing this file.
Entrez.email = os.environ.get("NCBI_ENTREZ_EMAIL", "kashyapabhirama@gmail.com")
if os.environ.get("NCBI_API_KEY"):
    Entrez.api_key = os.environ["NCBI_API_KEY"]

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUTPUT_DIR = os.path.join(BASE_DIR, "output")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(OUTPUT_DIR, exist_ok=True)

REFERENCE_PROTEIN_ACCESSION = "NP_215181.1"  # RpoB, M. tuberculosis H37Rv, locus tag Rv0667
N_ISOLATES = 30

CLASSIC_TO_REFSEQ_OFFSET = 81
RRDR_START_CODON = 507  # classic (Telenti et al. 1993) numbering, used for all reporting/labels
RRDR_END_CODON = 533
CLASSIC_PROTEIN_LENGTH = 1178  # UniProt P9WGY9 (RPOB_MYCTU) length, classic numbering

# Well-documented RRDR resistance mutations (WHO mutation catalogue / literature).
# Keyed by H37Rv codon position -> set of resistance-associated substituted amino acids.
KNOWN_RRDR_MUTATIONS = {
    511: {"P"},
    513: {"K", "L"},
    516: {"V", "Y", "G"},
    518: {"D"},
    522: {"L", "P"},
    526: {"Y", "D", "R", "L", "C", "N", "P", "S"},
    531: {"L", "W", "F"},
    533: {"P"},
}

# Simplified amino-acid physicochemical property groups, used only to summarise
# the *character* of observed substitutions (Fig. "property transitions"), not
# for mutation calling itself.
AA_PROPERTY_GROUPS = {
    "Nonpolar / hydrophobic": set("AVLIMFWPGC"),
    "Polar, uncharged": set("STNQY"),
    "Acidic (-)": set("DE"),
    "Basic (+)": set("KRH"),
}

# ---------------------------------------------------------------------------
# Plot styling
# ---------------------------------------------------------------------------
PALETTE = {
    "resistance": "#B3282D",   # deep red - resistance / mutant
    "wildtype": "#3E7CB1",     # slate blue - wild type / reference
    "accent": "#D98E04",       # amber accent
    "neutral_dark": "#2B2D42", # near-black text / axes
    "neutral_light": "#EDF1F5",
    "grid": "#D9D9D9",
    "known": "#B3282D",
    "undocumented": "#8E9AAF",
}


def _set_plot_style():
    plt.style.use("seaborn-v0_8-whitegrid")
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 200,
        "font.family": "sans-serif",
        "font.size": 11,
        "axes.titlesize": 13,
        "axes.titleweight": "bold",
        "axes.edgecolor": PALETTE["neutral_dark"],
        "axes.labelcolor": PALETTE["neutral_dark"],
        "text.color": PALETTE["neutral_dark"],
        "xtick.color": PALETTE["neutral_dark"],
        "ytick.color": PALETTE["neutral_dark"],
        "grid.color": PALETTE["grid"],
        "grid.linewidth": 0.6,
        "axes.grid.axis": "y",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


# ---------------------------------------------------------------------------
# Data acquisition
# ---------------------------------------------------------------------------

def fetch_reference():
    cds_path = os.path.join(DATA_DIR, "reference_rpoB_H37Rv_cds.fasta")
    prot_path = os.path.join(DATA_DIR, "reference_rpoB_H37Rv_protein.fasta")

    if not os.path.exists(cds_path):
        handle = Entrez.efetch(db="protein", id=REFERENCE_PROTEIN_ACCESSION,
                                rettype="fasta_cds_na", retmode="text")
        with open(cds_path, "w") as f:
            f.write(handle.read())
        handle.close()

    if not os.path.exists(prot_path):
        handle = Entrez.efetch(db="protein", id=REFERENCE_PROTEIN_ACCESSION,
                                rettype="fasta", retmode="text")
        with open(prot_path, "w") as f:
            f.write(handle.read())
        handle.close()

    ref_cds_record = SeqIO.read(cds_path, "fasta")
    ref_protein_record = SeqIO.read(prot_path, "fasta")

    translated = str(ref_cds_record.seq.translate(table=11, cds=True))
    if translated != str(ref_protein_record.seq):
        raise ValueError("Reference CDS translation does not match reference protein sequence")

    return ref_cds_record, ref_protein_record


def fetch_isolates(n=N_ISOLATES, force_refetch=False):
    fasta_path = os.path.join(DATA_DIR, "isolates_rpoB.fasta")
    if os.path.exists(fasta_path) and not force_refetch:
        return list(SeqIO.parse(fasta_path, "fasta"))

    query = ('"rpoB gene"[Title] AND partial cds[Title] '
             'AND "Mycobacterium tuberculosis"[Organism] AND 200:800[SLEN]')
    search_handle = Entrez.esearch(db="nuccore", term=query, retmax=n)
    search_result = Entrez.read(search_handle)
    search_handle.close()
    ids = search_result["IdList"]

    fetch_handle = Entrez.efetch(db="nuccore", id=ids, rettype="fasta", retmode="text")
    data = fetch_handle.read()
    fetch_handle.close()
    with open(fasta_path, "w") as f:
        f.write(data)

    return list(SeqIO.parse(fasta_path, "fasta"))


# ---------------------------------------------------------------------------
# Alignment and mutation calling
# ---------------------------------------------------------------------------

def make_aligner():
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    return aligner


def best_alignment(aligner, ref_seq, isolate_seq):
    forward = aligner.align(ref_seq, isolate_seq)[0]
    rc_seq = isolate_seq.reverse_complement()
    reverse = aligner.align(ref_seq, rc_seq)[0]
    if reverse.score > forward.score:
        return reverse, rc_seq, True
    return forward, isolate_seq, False


def analyze_isolate(record, ref_seq, aligner):
    alignment, used_seq, was_revcomp = best_alignment(aligner, ref_seq, record.seq)

    target_blocks, query_blocks = alignment.aligned
    rrdr_start_refseq_codon = RRDR_START_CODON - CLASSIC_TO_REFSEQ_OFFSET
    rrdr_end_refseq_codon = RRDR_END_CODON - CLASSIC_TO_REFSEQ_OFFSET
    rrdr_nt_start = (rrdr_start_refseq_codon - 1) * 3
    rrdr_nt_end = rrdr_end_refseq_codon * 3

    nt_mismatches_total = 0
    rrdr_isolate_bases = {}

    for (t_start, t_end), (q_start, q_end) in zip(target_blocks, query_blocks):
        ref_block = str(ref_seq[t_start:t_end])
        query_block = str(used_seq[q_start:q_end])
        for i, (r_base, q_base) in enumerate(zip(ref_block, query_block)):
            ref_pos = t_start + i
            if r_base.upper() != q_base.upper():
                nt_mismatches_total += 1
            if rrdr_nt_start <= ref_pos < rrdr_nt_end:
                rrdr_isolate_bases[ref_pos] = q_base

    covers_rrdr = len(rrdr_isolate_bases) == (rrdr_nt_end - rrdr_nt_start)

    mutations = []
    known_mutations = []
    rrdr_ref_aa = None
    rrdr_isolate_aa = None

    if covers_rrdr:
        rrdr_isolate_nt = "".join(rrdr_isolate_bases[p] for p in range(rrdr_nt_start, rrdr_nt_end))
        rrdr_ref_nt = str(ref_seq[rrdr_nt_start:rrdr_nt_end])
        rrdr_ref_aa = str(Seq(rrdr_ref_nt).translate())
        try:
            rrdr_isolate_aa = str(Seq(rrdr_isolate_nt).translate())
        except Exception:
            rrdr_isolate_aa = "X" * len(rrdr_ref_aa)

        for i, (ref_aa, iso_aa) in enumerate(zip(rrdr_ref_aa, rrdr_isolate_aa)):
            codon_pos = RRDR_START_CODON + i
            if ref_aa != iso_aa:
                mut_label = f"{ref_aa}{codon_pos}{iso_aa}"
                mutations.append(mut_label)
                if iso_aa in KNOWN_RRDR_MUTATIONS.get(codon_pos, set()):
                    known_mutations.append(mut_label)

    return {
        "accession": record.id,
        "description": record.description,
        "covers_rrdr": covers_rrdr,
        "reverse_complement": was_revcomp,
        "alignment_score": alignment.score,
        "alignment_text": str(alignment),
        "nt_mismatches_total": nt_mismatches_total,
        "mutations": mutations,
        "known_mutations": known_mutations,
        "rrdr_ref_aa": rrdr_ref_aa,
        "rrdr_isolate_aa": rrdr_isolate_aa,
    }


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def build_report(records, ref_cds_record, aligner):
    ref_seq = ref_cds_record.seq
    results = [analyze_isolate(r, ref_seq, aligner) for r in records]

    rows = []
    for res in results:
        rows.append({
            "accession": res["accession"],
            "description": res["description"],
            "covers_rrdr": res["covers_rrdr"],
            "reverse_complement": res["reverse_complement"],
            "alignment_score": res["alignment_score"],
            "nt_mismatches_total": res["nt_mismatches_total"],
            "rrdr_ref_aa": res["rrdr_ref_aa"],
            "rrdr_isolate_aa": res["rrdr_isolate_aa"],
            "mutations": ";".join(res["mutations"]),
            "known_resistance_mutations": ";".join(res["known_mutations"]),
            "num_mutations": len(res["mutations"]),
            "num_known_resistance_mutations": len(res["known_mutations"]),
        })

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUTPUT_DIR, "mutation_report.csv"), index=False)

    covering = [r for r in results if r["covers_rrdr"]]
    n_covering = len(covering)

    mutation_counter = Counter()
    for res in covering:
        for mut in res["mutations"]:
            mutation_counter[mut] += 1

    freq_rows = []
    for mut, count in mutation_counter.most_common():
        codon_pos = int(re.search(r"\d+", mut).group())
        mutant_aa = mut[-1]
        freq_rows.append({
            "mutation": mut,
            "codon_position": codon_pos,
            "count": count,
            "frequency": count / n_covering if n_covering else 0.0,
            "known_resistance_mutation": mutant_aa in KNOWN_RRDR_MUTATIONS.get(codon_pos, set()),
        })
    freq_df = pd.DataFrame(freq_rows)
    freq_df.to_csv(os.path.join(OUTPUT_DIR, "mutation_frequency.csv"), index=False)

    return df, freq_df, results, n_covering


def write_full_alignment_report(results):
    path = os.path.join(OUTPUT_DIR, "full_alignment_report.txt")
    with open(path, "w", encoding="utf-8") as f:
        for res in results:
            f.write(f"=== {res['accession']} | {res['description']} ===\n")
            f.write(f"Alignment score: {res['alignment_score']:.1f} | "
                    f"Reverse complement used: {res['reverse_complement']} | "
                    f"Nucleotide mismatches (aligned region): {res['nt_mismatches_total']}\n")
            f.write(f"RRDR covered: {res['covers_rrdr']}\n")
            if res["covers_rrdr"]:
                f.write(f"RRDR mutations: {', '.join(res['mutations']) or 'none'}\n")
                f.write(f"Known resistance mutations: {', '.join(res['known_mutations']) or 'none'}\n")
            f.write(res["alignment_text"])
            f.write("\n\n")


# ---------------------------------------------------------------------------
# Visualisation
# ---------------------------------------------------------------------------

def plot_mutation_frequency(freq_df, n_covering):
    """Stacked bar chart of mutation counts by RRDR codon position (507-533),
    split into documented-resistance vs. undocumented substitution counts."""
    positions = list(range(RRDR_START_CODON, RRDR_END_CODON + 1))
    known_counts = Counter()
    undoc_counts = Counter()
    for _, row in freq_df.iterrows():
        if bool(row["known_resistance_mutation"]):
            known_counts[row["codon_position"]] += row["count"]
        else:
            undoc_counts[row["codon_position"]] += row["count"]

    known_vals = [known_counts.get(p, 0) for p in positions]
    undoc_vals = [undoc_counts.get(p, 0) for p in positions]
    totals = [k + u for k, u in zip(known_vals, undoc_vals)]

    fig, ax = plt.subplots(figsize=(11, 4.5))
    ax.bar(positions, known_vals, color=PALETTE["resistance"], edgecolor="white",
           linewidth=0.6, zorder=3, label="Documented resistance mutation")
    ax.bar(positions, undoc_vals, bottom=known_vals, color=PALETTE["accent"], edgecolor="white",
           linewidth=0.6, zorder=3, label="Undocumented substitution")
    for p, t in zip(positions, totals):
        if t > 0:
            ax.text(p, t + 0.15, int(t), ha="center", va="bottom", fontsize=8,
                    color=PALETTE["neutral_dark"])

    ax.set_xlabel("RpoB codon position (H37Rv classic numbering)")
    ax.set_ylabel(f"Isolates with substitution (n={n_covering} spanning RRDR)")
    ax.set_title("Rifampicin-resistance mutation frequency across the RRDR")
    ax.set_xticks(positions)
    ax.tick_params(axis="x", rotation=90)
    ax.set_ylim(0, max(totals + [1]) * 1.18)
    ax.margins(x=0.01)
    ax.legend(loc="upper left", frameon=False, fontsize=9)

    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "rrdr_mutation_frequency.png"))
    plt.close(fig)


def plot_mismatch_map(df):
    """Heatmap: one row per isolate, one column per RRDR codon, mismatches labeled."""
    positions = list(range(RRDR_START_CODON, RRDR_END_CODON + 1))
    covering_df = df[df["covers_rrdr"]].reset_index(drop=True)
    if covering_df.empty:
        return

    ref_aa = covering_df.iloc[0]["rrdr_ref_aa"]
    n_isolates = len(covering_df)
    matrix = np.array([
        [0 if a == b else (2 if b in KNOWN_RRDR_MUTATIONS.get(RRDR_START_CODON + j, set()) else 1)
         for j, (a, b) in enumerate(zip(ref_aa, row["rrdr_isolate_aa"]))]
        for _, row in covering_df.iterrows()
    ])
    labels = list(covering_df["accession"])

    from matplotlib.colors import ListedColormap
    cmap = ListedColormap([PALETTE["neutral_light"], PALETTE["accent"], PALETTE["resistance"]])

    fig_h = max(4.5, 0.26 * n_isolates + 1.4)
    fig, ax = plt.subplots(figsize=(10.5, fig_h))
    ax.imshow(matrix, aspect="auto", cmap=cmap, vmin=0, vmax=2)
    ax.set_yticks(range(n_isolates))
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xticks(range(len(ref_aa)))
    ax.set_xticklabels(positions, fontsize=7.5, rotation=90)
    ax.set_xlabel("RpoB codon position (H37Rv classic numbering)")
    ax.set_title("RRDR mismatch map \u2014 reference vs. isolate")
    ax.set_xticks(np.arange(-0.5, len(ref_aa), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_isolates, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.grid(which="major", visible=False)

    for i, (_, row) in enumerate(covering_df.iterrows()):
        for j, (a, b) in enumerate(zip(ref_aa, row["rrdr_isolate_aa"])):
            if a != b:
                ax.text(j, i, b, ha="center", va="center", fontsize=6,
                         color="white", fontweight="bold")

    from matplotlib.patches import Patch
    legend_elems = [
        Patch(facecolor=PALETTE["neutral_light"], edgecolor=PALETTE["grid"], label="Matches reference"),
        Patch(facecolor=PALETTE["accent"], label="Undocumented substitution"),
        Patch(facecolor=PALETTE["resistance"], label="Documented resistance mutation"),
    ]
    ax.legend(handles=legend_elems, loc="upper center", bbox_to_anchor=(0.5, -0.12),
              ncol=3, frameon=False, fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "rrdr_mismatch_map.png"))
    plt.close(fig)


def plot_protein_domain_map(freq_df):
    """Full-length RpoB schematic with the RRDR highlighted, plus a zoomed-in
    lollipop plot of RRDR substitutions sized by how many isolates carried them."""
    positions = list(range(RRDR_START_CODON, RRDR_END_CODON + 1))
    counts_by_pos = Counter()
    known_by_pos = {}
    for _, row in freq_df.iterrows():
        counts_by_pos[row["codon_position"]] += row["count"]
        known_by_pos[row["codon_position"]] = known_by_pos.get(row["codon_position"], False) or bool(
            row["known_resistance_mutation"])

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(11, 5.6), gridspec_kw={"height_ratios": [1, 2.6], "hspace": 0.55})

    # --- Top: full-length protein bar ---------------------------------
    ax_top.set_xlim(0, CLASSIC_PROTEIN_LENGTH)
    ax_top.set_ylim(0, 1)
    ax_top.add_patch(plt.Rectangle((1, 0.3), CLASSIC_PROTEIN_LENGTH - 1, 0.4,
                                    facecolor=PALETTE["wildtype"], edgecolor=PALETTE["neutral_dark"],
                                    linewidth=0.8, zorder=2))
    ax_top.add_patch(plt.Rectangle((RRDR_START_CODON, 0.22), RRDR_END_CODON - RRDR_START_CODON, 0.56,
                                    facecolor=PALETTE["resistance"], edgecolor=PALETTE["neutral_dark"],
                                    linewidth=1.0, zorder=3))
    ax_top.annotate(f"RRDR\n{RRDR_START_CODON}\u2013{RRDR_END_CODON}",
                     xy=((RRDR_START_CODON + RRDR_END_CODON) / 2, 0.78),
                     xytext=((RRDR_START_CODON + RRDR_END_CODON) / 2, 1.35),
                     ha="center", fontsize=8.5, fontweight="bold", color=PALETTE["resistance"],
                     arrowprops=dict(arrowstyle="-", color=PALETTE["resistance"], lw=0.8))
    ax_top.text(1, -0.55, "1 (N-terminus)", fontsize=7.5, ha="left")
    ax_top.text(CLASSIC_PROTEIN_LENGTH, -0.55, f"{CLASSIC_PROTEIN_LENGTH} (C-terminus)",
                fontsize=7.5, ha="right")
    ax_top.set_title("RpoB (\u03b2 subunit of RNA polymerase, locus Rv0667) \u2014 classic clinical numbering",
                      fontsize=11)
    ax_top.axis("off")

    # --- Bottom: zoomed lollipop plot of the RRDR ----------------------
    max_count = max(counts_by_pos.values()) if counts_by_pos else 1
    ax_bot.axhline(0, color=PALETTE["neutral_dark"], linewidth=1.2, zorder=1)
    for p in positions:
        c = counts_by_pos.get(p, 0)
        color = PALETTE["resistance"] if known_by_pos.get(p, False) else PALETTE["accent"]
        if c > 0:
            ax_bot.plot([p, p], [0, c], color=color, linewidth=1.6, zorder=2)
            ax_bot.scatter([p], [c], s=90 + 40 * c, color=color, edgecolor="white",
                            linewidth=1.0, zorder=3)
            ax_bot.text(p, c + max_count * 0.09, str(c), ha="center", fontsize=8)
        else:
            ax_bot.scatter([p], [0], s=18, color=PALETTE["grid"], zorder=2)

    ax_bot.set_xlim(RRDR_START_CODON - 1, RRDR_END_CODON + 1)
    ax_bot.set_ylim(-max_count * 0.15, max_count * 1.3)
    ax_bot.set_xticks(positions)
    ax_bot.tick_params(axis="x", rotation=90, labelsize=8)
    ax_bot.set_yticks(range(0, max_count + 1, max(1, max_count // 5)))
    ax_bot.set_xlabel("RRDR codon position")
    ax_bot.set_ylabel("Isolates carrying substitution")
    ax_bot.set_title("RRDR substitution hotspots (lollipop plot)", fontsize=11)
    ax_bot.grid(axis="x", visible=False)

    from matplotlib.patches import Patch
    legend_elems = [
        Patch(facecolor=PALETTE["resistance"], label="Documented resistance mutation"),
        Patch(facecolor=PALETTE["accent"], label="Undocumented substitution"),
    ]
    ax_bot.legend(handles=legend_elems, loc="upper left", frameon=False, fontsize=8.5)

    fig.savefig(os.path.join(OUTPUT_DIR, "rrdr_protein_domain_map.png"))
    plt.close(fig)


def _aa_group(aa):
    for group, members in AA_PROPERTY_GROUPS.items():
        if aa in members:
            return group
    return "Other"


def plot_property_transition(freq_df):
    """Heatmap of physicochemical property-group transitions among observed
    RRDR substitutions (reference amino acid group -> mutant amino acid group),
    weighted by the number of isolates carrying each substitution."""
    groups = list(AA_PROPERTY_GROUPS.keys())
    matrix = pd.DataFrame(0, index=groups, columns=groups, dtype=int)

    for _, row in freq_df.iterrows():
        m = re.match(r"([A-Z])(\d+)([A-Z])", row["mutation"])
        if not m:
            continue
        ref_aa, _, mut_aa = m.groups()
        matrix.loc[_aa_group(ref_aa), _aa_group(mut_aa)] += int(row["count"])

    fig, ax = plt.subplots(figsize=(6.6, 5.4))
    im = ax.imshow(matrix.values, cmap="Reds", vmin=0)
    ax.set_xticks(range(len(groups)))
    ax.set_yticks(range(len(groups)))
    wrapped = [g.replace(" / ", "/\n").replace(", ", ",\n") for g in groups]
    ax.set_xticklabels(wrapped, fontsize=8.5)
    ax.set_yticklabels(groups, fontsize=8.5)
    ax.set_xlabel("Mutant residue property")
    ax.set_ylabel("Reference (H37Rv) residue property")
    ax.set_title("Physicochemical property shifts\nin observed RRDR substitutions", fontsize=11)

    for i in range(len(groups)):
        for j in range(len(groups)):
            v = matrix.values[i, j]
            if v > 0:
                ax.text(j, i, str(v), ha="center", va="center", fontsize=11,
                         color="white" if v > matrix.values.max() / 2 else PALETTE["neutral_dark"],
                         fontweight="bold")

    ax.set_xticks(np.arange(-0.5, len(groups), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(groups), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.grid(which="major", visible=False)
    ax.tick_params(which="both", bottom=False, left=False)

    cbar = fig.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label("Isolates (count)", fontsize=9)

    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "aa_property_transition_heatmap.png"))
    plt.close(fig)


def plot_mutation_summary_donuts(df, freq_df, n_covering):
    """Two donut charts: (left) wild-type vs. mutant RRDR isolates, (right)
    documented vs. undocumented resistance-mutation instances."""
    covering_df = df[df["covers_rrdr"]]
    n_mutant = int((covering_df["num_mutations"] > 0).sum())
    n_wt = n_covering - n_mutant

    known_count = int(freq_df.loc[freq_df["known_resistance_mutation"], "count"].sum()) if not freq_df.empty else 0
    undoc_count = int(freq_df.loc[~freq_df["known_resistance_mutation"], "count"].sum()) if not freq_df.empty else 0

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5))

    def _donut(ax, values, labels, colors, title, center_label):
        wedges, _ = ax.pie(values, colors=colors, startangle=90,
                            wedgeprops=dict(width=0.42, edgecolor="white", linewidth=2))
        ax.set_title(title, fontsize=11, pad=14)
        ax.text(0, 0, center_label, ha="center", va="center", fontsize=15, fontweight="bold",
                color=PALETTE["neutral_dark"])
        ax.legend(wedges, [f"{l} (n={v})" for l, v in zip(labels, values)],
                   loc="upper center", bbox_to_anchor=(0.5, -0.02), frameon=False, fontsize=9)

    _donut(axes[0], [n_wt, n_mutant], ["Wild type across RRDR", "\u22651 RRDR substitution"],
           [PALETTE["wildtype"], PALETTE["resistance"]],
           "RRDR-covering isolates by mutation status", f"n={n_covering}")

    if known_count + undoc_count > 0:
        _donut(axes[1], [known_count, undoc_count],
               ["Documented resistance mutation", "Undocumented substitution"],
               [PALETTE["known"], PALETTE["undocumented"]],
               "RRDR substitution instances by\nresistance-catalogue status",
               f"n={known_count + undoc_count}")
    else:
        axes[1].axis("off")

    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "mutation_summary_donuts.png"))
    plt.close(fig)


def plot_pipeline_workflow():
    """Static schematic of the analysis pipeline stages (Methods overview figure)."""
    stages = [
        ("1. Fetch reference", "NCBI efetch\nNP_215181.1 CDS + protein\n(validated by translation)"),
        ("2. Fetch isolates", "NCBI esearch/efetch\nnuccore, live rpoB\npartial-CDS query"),
        ("3. Pairwise alignment", "Bio.Align.PairwiseAligner\nlocal mode, both\norientations tested"),
        ("4. RRDR extraction", "Map aligned region to\ncodons 507\u2013533,\ntranslate in-frame"),
        ("5. Mutation calling", "Codon-by-codon AA diff\nvs. H37Rv reference"),
        ("6. Resistance flagging", "Cross-reference curated\nRRDR resistance table"),
        ("7. Reporting", "CSV tables +\nfull alignment report"),
        ("8. Visualisation", "Frequency, heatmap,\ndomain map, property\nand summary figures"),
    ]

    ncols = 4
    nrows = 2
    fig, ax = plt.subplots(figsize=(12, 5.2))
    ax.set_xlim(0, ncols)
    ax.set_ylim(0, nrows)
    ax.axis("off")

    box_w, box_h = 0.86, 0.62
    positions_grid = []
    for row in range(nrows):
        for col in range(ncols):
            positions_grid.append((col, nrows - 1 - row))

    from matplotlib.patches import FancyBboxPatch
    for (title, subtitle), (col, row) in zip(stages, positions_grid):
        x, y = col + 0.5, row + 0.5
        color = PALETTE["resistance"] if title.startswith(("5", "6")) else PALETTE["wildtype"]
        box = FancyBboxPatch((x - box_w / 2, y - box_h / 2), box_w, box_h,
                              boxstyle="round,pad=0.02,rounding_size=0.06",
                              facecolor=color, edgecolor="white", linewidth=1.2, zorder=2)
        ax.add_patch(box)
        ax.text(x, y + 0.11, title, ha="center", va="center", fontsize=9.2,
                 fontweight="bold", color="white", zorder=3)
        ax.text(x, y - 0.16, subtitle, ha="center", va="center", fontsize=7.3,
                 color="white", zorder=3, linespacing=1.35)

        if col < ncols - 1:
            ax.annotate("", xy=(x + 0.5 + (box_w / 2 - 0.43), y), xytext=(x + box_w / 2, y),
                         arrowprops=dict(arrowstyle="-|>", color=PALETTE["neutral_dark"], lw=1.3))

    ax.set_title("Pipeline overview: rpob_rif_resistance_analysis.py", fontsize=12.5,
                  fontweight="bold", color=PALETTE["neutral_dark"], pad=6)
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT_DIR, "pipeline_workflow_diagram.png"))
    plt.close(fig)


def plot_results(freq_df, df, n_covering):
    """Generate the full set of summary figures into OUTPUT_DIR."""
    _set_plot_style()
    plot_mutation_frequency(freq_df, n_covering)
    plot_mismatch_map(df)
    plot_protein_domain_map(freq_df)
    plot_property_transition(freq_df)
    plot_mutation_summary_donuts(df, freq_df, n_covering)
    plot_pipeline_workflow()


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-isolates", type=int, default=N_ISOLATES,
                         help=f"Number of isolate sequences to fetch (default: {N_ISOLATES}).")
    parser.add_argument("--refetch", action="store_true",
                         help="Ignore any cached data/isolates_rpoB.fasta and pull a fresh batch.")
    return parser.parse_args()


def main():
    args = parse_args()

    print("Fetching reference rpoB (H37Rv, NP_215181.1)...")
    ref_cds_record, ref_protein_record = fetch_reference()
    print(f"Reference CDS length: {len(ref_cds_record.seq)} nt, "
          f"protein length: {len(ref_protein_record.seq)} aa")

    print(f"Fetching up to {args.n_isolates} clinical rpoB isolate sequences from NCBI...")
    isolate_records = fetch_isolates(args.n_isolates, force_refetch=args.refetch)
    print(f"Retrieved {len(isolate_records)} isolate sequences")

    aligner = make_aligner()
    print("Aligning isolates to reference and calling RRDR mutations...")
    df, freq_df, results, n_covering = build_report(isolate_records, ref_cds_record, aligner)
    print(f"{n_covering}/{len(isolate_records)} isolates covered the full RRDR")

    write_full_alignment_report(results)

    print("Generating figures...")
    plot_results(freq_df, df, n_covering)

    print("Done. See the 'data' and 'output' directories.")


if __name__ == "__main__":
    main()
