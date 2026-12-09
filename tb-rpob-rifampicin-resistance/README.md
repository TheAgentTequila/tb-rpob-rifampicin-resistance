# Rifampicin Resistance Mutation Analysis in Mycobacterial *rpoB*

A Biopython pipeline that screens *Mycobacterium tuberculosis* `rpoB` sequences for
rifampicin-resistance mutations in the **Rifampicin Resistance Determining Region (RRDR)**,
using sequences fetched live from NCBI.

![RRDR mutation frequency](output/rrdr_mutation_frequency.png)

## Background

Rifampicin resistance in *M. tuberculosis* is caused almost exclusively by mutations in an
81-bp "core region" of `rpoB` — the RRDR — spanning codons **507–533** in the classic clinical
numbering introduced by Telenti et al. (1993) and used throughout the diagnostic and clinical
literature (Sanger sequencing assays, GeneXpert probes, WHO mutation catalogues, etc.).

`rpoB` encodes the β subunit of RNA polymerase (locus tag `Rv0667`). Rifampicin binds this
subunit; RRDR mutations distort the binding pocket and block drug action.

## Numbering gotcha (important)

The current NCBI RefSeq reference protein, **NP_215181.1** (1172 aa), uses a different codon
numbering than the classic clinical convention: NP_215181.1 has an N-terminal extension not
present in the sequence the classic numbering was defined against.

**Classic codon N = NP_215181.1 codon (N − 81).** For example, classic S531L is codon 450 in
NP_215181.1.

This offset was derived empirically (not assumed) by locating the conserved
`GLTHKRRLSALGPGGL` RRDR-flanking motif in NP_215181.1 and cross-checking its position against
UniProt **P9WGY9** (RPOB_MYCTU, 1178 aa), which has curated resistance-associated variant
annotations at positions 451(H)/456(S)/458(L) — i.e. classic H526/S531/L533 offset by +75 from
UniProt numbering, and +81 from NP_215181.1 numbering. All output in this project is reported in
**classic clinical numbering** (507–533); the offset is applied internally when slicing the
reference CDS (`CLASSIC_TO_REFSEQ_OFFSET` in the script).

## Pipeline (`rpob_rif_resistance_analysis.py`)

1. **Fetch reference** — `NP_215181.1` protein + its CDS nucleotide sequence
   (`efetch(db="protein", rettype="fasta_cds_na")`), validated by translating the CDS
   (`transl_table=11`, alternate start codon handling) and confirming it matches the fetched
   protein.
2. **Fetch isolates** — a live NCBI `esearch` on `nuccore` for real, GenBank-submitted
   `rpoB` partial-CDS sequences from clinical isolates
   (`"rpoB gene"[Title] AND partial cds[Title] AND "Mycobacterium tuberculosis"[Organism] AND
   200:800[SLEN]`), default batch of 30.
3. **Align** each isolate to the full reference CDS with `Bio.Align.PairwiseAligner` (local
   mode), trying both orientations and keeping the higher-scoring one.
4. **Call RRDR mutations** — map the aligned region onto reference codons 507–533, translate,
   and diff isolate vs. reference amino acids codon-by-codon.
5. **Flag known resistance mutations** against a curated table of well-documented RRDR
   substitutions (S531L/W/F, H526Y/D/R/L/C/N, D516V/Y, L533P, Q513K/L, L511P, etc.).
6. **Report** — per-isolate CSV, aggregated mutation-frequency CSV, full pairwise alignment /
   nucleotide-diff text report.
7. **Visualize** — six summary figures (see [Output files](#output-files) below).

Sequences are cached under `data/` after the first run, so re-running the script does not
re-hit NCBI unless the cache is deleted.

![Pipeline overview](output/pipeline_workflow_diagram.png)

## Running it

```bash
pip install -r requirements.txt
python rpob_rif_resistance_analysis.py
```

Optional flags:

```bash
python rpob_rif_resistance_analysis.py --n-isolates 50   # pull a bigger batch
python rpob_rif_resistance_analysis.py --refetch          # ignore the isolate cache, pull fresh
```

By default the script uses the maintainer's NCBI contact e-mail. To use your own (recommended
if you fork this project and re-run against NCBI), set it via an environment variable instead of
editing the script:

```bash
export NCBI_ENTREZ_EMAIL="you@example.com"
export NCBI_API_KEY="..."   # optional, raises the NCBI rate limit
```

Delete `data/isolates_rpoB.fasta` to pull a fresh batch of isolates on the next run; delete the
whole `data/` folder to also re-fetch the reference.

## Directory structure

```
.
├── rpob_rif_resistance_analysis.py   # the pipeline
├── requirements.txt
├── data/                             # cached NCBI FASTA (regenerated if deleted)
│   ├── reference_rpoB_H37Rv_cds.fasta
│   ├── reference_rpoB_H37Rv_protein.fasta
│   └── isolates_rpoB.fasta
├── output/                           # generated reports and figures
│   ├── mutation_report.csv
│   ├── mutation_frequency.csv
│   ├── full_alignment_report.txt
│   ├── rrdr_mutation_frequency.png
│   ├── rrdr_mismatch_map.png
│   ├── rrdr_protein_domain_map.png
│   ├── aa_property_transition_heatmap.png
│   ├── mutation_summary_donuts.png
│   └── pipeline_workflow_diagram.png
└── report_rpoB_rifampicin_resistance.{docx,pdf}   # write-up of the analysis
```

## Output files

### `output/mutation_report.csv`
One row per isolate:

| Column | Meaning |
|---|---|
| `accession` | GenBank accession of the isolate sequence |
| `description` | GenBank record title |
| `covers_rrdr` | whether the isolate's aligned region spans the full 27-codon RRDR |
| `reverse_complement` | whether the reverse complement gave the better alignment |
| `alignment_score` | `PairwiseAligner` local alignment score |
| `nt_mismatches_total` | nucleotide mismatches across the whole aligned (not just RRDR) region |
| `rrdr_ref_aa` / `rrdr_isolate_aa` | 27-aa RRDR peptide, reference vs. isolate |
| `mutations` | all RRDR amino-acid changes found, e.g. `S531L` |
| `known_resistance_mutations` | subset of `mutations` matching the curated resistance table |
| `num_mutations` / `num_known_resistance_mutations` | counts of the above |

### `output/mutation_frequency.csv`
Aggregated across all isolates that covered the RRDR: mutation, codon position, count,
frequency, and whether it's a documented resistance mutation. From the last run (30 isolates,
30/30 covering the RRDR, 26/30 carrying at least one RRDR substitution):

| Mutation | Count | Frequency | Known resistance mutation |
|---|---|---|---|
| S531L | 14 | 46.7% | ✅ |
| H526Y | 2 | 6.7% | ✅ |
| H526L | 2 | 6.7% | ✅ |
| L533P | 2 | 6.7% | ✅ |
| L511P | 1 | 3.3% | ✅ |
| Q513K | 1 | 3.3% | ✅ |
| H526S | 1 | 3.3% | ✅ |
| S531W | 1 | 3.3% | ✅ |
| L511R | 1 | 3.3% | ❌ (not in the curated table) |
| Q513P | 1 | 3.3% | ❌ (not in the curated table) |
| H526G | 1 | 3.3% | ❌ (not in the curated table) |

S531L dominating and H526 being the second-most-affected codon matches the real-world
epidemiology of rifampicin resistance reported in the TB literature — a good sanity check that
the pipeline's numbering and mutation-calling logic are correct. `❌` entries aren't necessarily
wrong/benign — they're simply substitutions not in this project's curated shortlist; consult the
WHO mutation catalogue for authoritative resistance classification of any variant not listed
here.

### `output/full_alignment_report.txt`
Per isolate: alignment score, orientation used, total nucleotide mismatches, RRDR coverage and
mutations, followed by the full `Bio.Align` pairwise alignment text (reference vs. isolate,
covering the isolate's entire sequenced region — typically ~400 bp centered on the RRDR, not
the full 3.5 kb gene, since these are targeted amplicon submissions).

### Figures

| File | Description |
|---|---|
| `rrdr_mutation_frequency.png` | Stacked bar chart of substitution counts by RRDR codon, split into documented-resistance vs. undocumented. Peaks at 531 and 526. |
| `rrdr_mismatch_map.png` | Heatmap: one row per isolate, one column per RRDR codon; shaded cells mark a mismatch (colour-coded documented/undocumented) and are labeled with the substituted amino acid. |
| `rrdr_protein_domain_map.png` | Full-length RpoB schematic with the RRDR highlighted in context, plus a zoomed lollipop plot of mutation hotspots. |
| `aa_property_transition_heatmap.png` | Physicochemical property-group shifts (nonpolar / polar / acidic / basic) among the observed substitutions — most changes lose a polar or basic side chain in favour of a bulkier hydrophobic one, consistent with disruption of hydrogen-bonding contacts in the rifampicin-binding pocket. |
| `mutation_summary_donuts.png` | Two donut charts: isolates by wild-type/mutant status, and mutation instances by documented/undocumented status. |
| `pipeline_workflow_diagram.png` | Schematic of the eight pipeline stages, for quick reference in the Methods write-up. |

## Report

`report_rpoB_rifampicin_resistance.docx` / `.pdf` is a short write-up of the methodology and
findings, including all figures above, intended as a standalone summary of the project.

## Limitations

- Isolate sequences are pulled live from NCBI, so re-running with a fresh cache can return a
  different set of isolates and thus different mutation-frequency numbers than shown above.
- The curated known-mutation table is illustrative, not exhaustive or clinically authoritative —
  for real variant classification use the current WHO catalogue of mutations associated with
  drug resistance.
- Isolates whose sequenced fragment doesn't fully span codons 507–533 are excluded from RRDR
  calling (`covers_rrdr = False`) rather than partially scored.
- The physicochemical property groupings used in `aa_property_transition_heatmap.png` are a
  simplified four-bucket classification for descriptive purposes, not a substitute for a proper
  substitution-matrix (e.g. BLOSUM/Grantham distance) analysis.
- This is a research/educational demonstration, not a validated clinical diagnostic tool.

## License

MIT — see [LICENSE](LICENSE).

## Regenerating the Word report

The report is generated from scratch (not hand-edited) by
`scripts/generate_report_docx.js`, using the `docx` npm package and the
figures in `output/`. To rebuild it after re-running the analysis:

```bash
cd scripts
npm install
node generate_report_docx.js
```

This overwrites `report_rpoB_rifampicin_resistance.docx` in the repo root.
Export to PDF with LibreOffice if needed: `soffice --headless --convert-to pdf report_rpoB_rifampicin_resistance.docx`.
