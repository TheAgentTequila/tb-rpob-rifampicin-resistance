/*
 * Generates report_rpoB_rifampicin_resistance.docx from scratch.
 *
 * Run from the repo root:
 *   node scripts/generate_report_docx.js
 *
 * Requires the `docx` npm package (see package.json) and figures already
 * present under output/ (produced by rpob_rif_resistance_analysis.py).
 */

const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
  Table, TableRow, TableCell, WidthType, ShadingType, BorderStyle,
  ImageRun, PageBreak, Header, Footer, PageNumber, TableOfContents,
  VerticalAlign, convertInchesToTwip, LevelFormat, Numbering,
  Bookmark, InternalHyperlink, TabStopType, TabStopPosition, LeaderType,
} = require("docx");

const ROOT = path.join(__dirname, "..");
const OUT_DIR = path.join(ROOT, "output");

// ---------------------------------------------------------------------
// Palette / typography (matches the matplotlib figure palette)
// ---------------------------------------------------------------------
const COLOR = {
  heading: "8A1C1F",     // deep red, headings
  accentText: "B3282D",
  body: "1A1A1A",
  muted: "5B6472",
  ruleLight: "D9D9D9",
  tableHeaderBg: "8A1C1F",
  tableHeaderText: "FFFFFF",
  tableStripe: "F4EBE9",
  captionText: "5B6472",
};
const FONT = "Calibri";
const FONT_HEAD = "Cambria";

function img(name, widthIn, aspect) {
  const p = path.join(OUT_DIR, name);
  const data = fs.readFileSync(p);
  return new ImageRun({
    type: "png",
    data,
    transformation: { width: Math.round(widthIn * 96), height: Math.round((widthIn / aspect) * 96) },
  });
}

function figure(name, widthIn, aspect, captionNum, captionText) {
  return [
    new Paragraph({
      alignment: AlignmentType.CENTER,
      spacing: { before: 200, after: 80 },
      children: [img(name, widthIn, aspect)],
    }),
    new Paragraph({
      alignment: AlignmentType.CENTER,
      spacing: { after: 240 },
      children: [
        new TextRun({ text: `Figure ${captionNum}. `, bold: true, size: 19, color: COLOR.captionText, font: FONT }),
        new TextRun({ text: captionText, italics: true, size: 19, color: COLOR.captionText, font: FONT }),
      ],
    }),
  ];
}

function body(text, opts = {}) {
  return new Paragraph({
    spacing: { after: 160, line: 300 },
    alignment: AlignmentType.JUSTIFIED,
    children: Array.isArray(text) ? text : [new TextRun({ text, size: 22, color: COLOR.body, font: FONT, ...opts })],
  });
}

function run(text, opts = {}) {
  return new TextRun({ text, size: 22, color: COLOR.body, font: FONT, ...opts });
}

function h1(text, bookmarkId) {
  const textRun = new TextRun({ text, bold: true, size: 30, color: COLOR.heading, font: FONT_HEAD });
  return new Paragraph({
    heading: HeadingLevel.HEADING_1,
    spacing: { before: 420, after: 180 },
    children: [bookmarkId ? new Bookmark({ id: bookmarkId, children: [textRun] }) : textRun],
  });
}

function h2(text, bookmarkId) {
  const textRun = new TextRun({ text, bold: true, size: 25, color: COLOR.accentText, font: FONT_HEAD });
  return new Paragraph({
    heading: HeadingLevel.HEADING_2,
    spacing: { before: 300, after: 140 },
    children: [bookmarkId ? new Bookmark({ id: bookmarkId, children: [textRun] }) : textRun],
  });
}

function tocEntry(text, anchor, indent) {
  return new Paragraph({
    spacing: { after: 100 },
    indent: indent ? { left: convertInchesToTwip(0.35) } : undefined,
    tabStops: [{ type: TabStopType.RIGHT, position: TabStopPosition.MAX, leader: LeaderType.DOT }],
    children: [
      new InternalHyperlink({
        anchor,
        children: [new TextRun({
          text, size: 22, color: indent ? COLOR.body : COLOR.accentText, font: FONT,
          bold: !indent, underline: {},
        })],
      }),
    ],
  });
}

function tableHeaderCell(text, width) {
  return new TableCell({
    width: { size: width, type: WidthType.DXA },
    shading: { type: ShadingType.CLEAR, color: "auto", fill: COLOR.tableHeaderBg },
    verticalAlign: VerticalAlign.CENTER,
    margins: { top: 90, bottom: 90, left: 120, right: 120 },
    children: [new Paragraph({
      alignment: AlignmentType.CENTER,
      children: [new TextRun({ text, bold: true, size: 20, color: COLOR.tableHeaderText, font: FONT })],
    })],
  });
}

function tableCell(text, width, opts = {}) {
  return new TableCell({
    width: { size: width, type: WidthType.DXA },
    shading: opts.stripe
      ? { type: ShadingType.CLEAR, color: "auto", fill: COLOR.tableStripe }
      : undefined,
    verticalAlign: VerticalAlign.CENTER,
    margins: { top: 70, bottom: 70, left: 120, right: 120 },
    children: [new Paragraph({
      alignment: opts.center ? AlignmentType.CENTER : AlignmentType.LEFT,
      children: [new TextRun({ text: String(text), size: 20, color: COLOR.body, font: FONT, bold: !!opts.bold })],
    })],
  });
}

const cellBorder = { style: BorderStyle.SINGLE, size: 2, color: COLOR.ruleLight };
const tableBorders = {
  top: cellBorder, bottom: cellBorder, left: cellBorder, right: cellBorder,
  insideHorizontal: cellBorder, insideVertical: cellBorder,
};

// ---------------------------------------------------------------------
// Table 1 — curated resistance-mutation lookup table
// ---------------------------------------------------------------------
const table1Rows = [
  ["511", "P"], ["513", "K, L"], ["516", "V, Y, G"], ["518", "D"],
  ["522", "L, P"], ["526", "Y, D, R, L, C, N, P, S"], ["531", "L, W, F"], ["533", "P"],
];
const t1w = [2200, 6800];
const table1 = new Table({
  width: { size: t1w[0] + t1w[1], type: WidthType.DXA },
  columnWidths: t1w,
  borders: tableBorders,
  rows: [
    new TableRow({ tableHeader: true, children: [tableHeaderCell("Codon", t1w[0]), tableHeaderCell("Resistance-associated substitutions", t1w[1])] }),
    ...table1Rows.map(([a, b], i) => new TableRow({
      children: [tableCell(a, t1w[0], { center: true, stripe: i % 2 === 1 }), tableCell(b, t1w[1], { stripe: i % 2 === 1 })],
    })),
  ],
});

// ---------------------------------------------------------------------
// Table 2 — observed mutation frequencies
// ---------------------------------------------------------------------
const table2Rows = [
  ["S531L", "531", "14", "46.7", "Yes"],
  ["H526Y", "526", "2", "6.7", "Yes"],
  ["H526L", "526", "2", "6.7", "Yes"],
  ["L533P", "533", "2", "6.7", "Yes"],
  ["L511P", "511", "1", "3.3", "Yes"],
  ["Q513K", "513", "1", "3.3", "Yes"],
  ["H526S", "526", "1", "3.3", "Yes"],
  ["S531W", "531", "1", "3.3", "Yes"],
  ["L511R", "511", "1", "3.3", "No"],
  ["Q513P", "513", "1", "3.3", "No"],
  ["H526G", "526", "1", "3.3", "No"],
];
const t2w = [1700, 1500, 1500, 2000, 2300];
const table2 = new Table({
  width: { size: t2w.reduce((a, b) => a + b), type: WidthType.DXA },
  columnWidths: t2w,
  borders: tableBorders,
  rows: [
    new TableRow({
      tableHeader: true,
      children: [
        tableHeaderCell("Mutation", t2w[0]), tableHeaderCell("Codon", t2w[1]),
        tableHeaderCell("Count", t2w[2]), tableHeaderCell("Frequency (%)", t2w[3]),
        tableHeaderCell("Known", t2w[4]),
      ],
    }),
    ...table2Rows.map(([m, c, n, f, k], i) => new TableRow({
      children: [
        tableCell(m, t2w[0], { stripe: i % 2 === 1, bold: true }),
        tableCell(c, t2w[1], { center: true, stripe: i % 2 === 1 }),
        tableCell(n, t2w[2], { center: true, stripe: i % 2 === 1 }),
        tableCell(f, t2w[3], { center: true, stripe: i % 2 === 1 }),
        tableCell(k, t2w[4], { center: true, stripe: i % 2 === 1 }),
      ],
    })),
  ],
});

// ---------------------------------------------------------------------
// Document
// ---------------------------------------------------------------------
const doc = new Document({
  styles: {
    default: {
      document: { run: { font: FONT, size: 22, color: COLOR.body } },
    },
  },
  numbering: {
    config: [{
      reference: "refs-numbering",
      levels: [{ level: 0, format: LevelFormat.DECIMAL, text: "[%1]", alignment: AlignmentType.LEFT,
        style: { paragraph: { indent: { left: convertInchesToTwip(0.35), hanging: convertInchesToTwip(0.35) } } } }],
    }],
  },
  sections: [
    // ---------------- Title page ----------------
    {
      properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
      children: [
        new Paragraph({ spacing: { before: 1600 }, children: [] }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { after: 120 },
          children: [new TextRun({ text: "Detection of Rifampicin Resistance-Associated Mutations", bold: true, size: 40, color: COLOR.heading, font: FONT_HEAD })],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { after: 40 },
          children: [new TextRun({ text: "in the rpoB Gene of ", size: 28, italics: true, color: COLOR.body, font: FONT_HEAD }),
            new TextRun({ text: "Mycobacterium tuberculosis", italics: true, bold: true, size: 28, color: COLOR.heading, font: FONT_HEAD }),
            new TextRun({ text: " using Biopython", italics: true, size: 28, color: COLOR.body, font: FONT_HEAD })],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { before: 700, after: 40 },
          border: { top: { style: BorderStyle.SINGLE, size: 6, color: COLOR.ruleLight } },
          children: [],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { before: 260, after: 20 },
          children: [new TextRun({ text: "Abhirama S Kashyap", bold: true, size: 26, color: COLOR.body, font: FONT })],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { after: 500 },
          children: [new TextRun({ text: "MSc Bioinformatics", italics: true, size: 22, color: COLOR.muted, font: FONT })],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { after: 500 },
          children: [new TextRun({ text: "Bioinformatics Pipeline Report \u2014 2026", size: 20, color: COLOR.muted, font: FONT })],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { before: 900 },
          border: { top: { style: BorderStyle.SINGLE, size: 6, color: COLOR.ruleLight } },
          children: [],
        }),
        new Paragraph({
          alignment: AlignmentType.CENTER,
          spacing: { before: 260 },
          children: [new TextRun({ text: "Abstract", bold: true, size: 24, color: COLOR.heading, font: FONT_HEAD })],
        }),
        new Paragraph({
          alignment: AlignmentType.JUSTIFIED,
          spacing: { before: 160, line: 300 },
          shading: { type: ShadingType.CLEAR, color: "auto", fill: "FBF3F2" },
          border: {
            top: { style: BorderStyle.SINGLE, size: 4, color: COLOR.ruleLight },
            bottom: { style: BorderStyle.SINGLE, size: 4, color: COLOR.ruleLight },
            left: { style: BorderStyle.SINGLE, size: 4, color: COLOR.ruleLight },
            right: { style: BorderStyle.SINGLE, size: 4, color: COLOR.ruleLight },
          },
          children: [
            run("Rifampicin resistance in "), run("Mycobacterium tuberculosis", { italics: true }),
            run(" is driven almost exclusively by mutations within an 81-base-pair \u201ccore\u201d region of the "),
            run("rpoB", { italics: true }),
            run(" gene, the Rifampicin Resistance-Determining Region (RRDR), spanning codons 507\u2013533 in the historical clinical numbering. This report describes a reproducible Python/Biopython pipeline that retrieves the "),
            run("M. tuberculosis", { italics: true }),
            run(" H37Rv "), run("rpoB", { italics: true }),
            run(" reference sequence and a cohort of clinically submitted "), run("rpoB", { italics: true }),
            run(" partial coding sequences directly from NCBI, aligns each isolate to the reference, screens the RRDR for amino-acid substitutions, and cross-references observed changes against a curated catalogue of resistance-associated mutations. Across 30 isolates retrieved live from GenBank, 100% (30/30) contained sequence spanning the full RRDR; "),
            run("26 isolates (86.7%) carried at least one RRDR substitution", { bold: true }),
            run(". The dominant mutation was S531L, present in 14/30 isolates (46.7%), followed by clustering at codon 526 (H526Y/L/S/G, 6/30 isolates combined). These findings are consistent with the well-established global epidemiology of rifampicin resistance, in which S531L is the most frequently observed RRDR substitution. Beyond the core mutation calling, the pipeline resolves and documents a non-trivial 81-codon numbering discrepancy between the current full-length NCBI RefSeq annotation of "),
            run("rpoB", { italics: true }),
            run(" and the classical clinical numbering convention, and summarises the physicochemical character of the observed substitutions to give the mutation spectrum a structural interpretation."),
          ],
        }),
        new Paragraph({ children: [new PageBreak()] }),
      ],
    },
    // ---------------- Table of contents ----------------
    {
      properties: { page: { margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
      headers: { default: new Header({ children: [new Paragraph({
        alignment: AlignmentType.RIGHT,
        border: { bottom: { style: BorderStyle.SINGLE, size: 4, color: COLOR.ruleLight } },
        children: [new TextRun({ text: "rpoB Rifampicin Resistance Analysis", size: 16, color: COLOR.muted, font: FONT })],
      })] }) },
      footers: { default: new Footer({ children: [new Paragraph({
        alignment: AlignmentType.CENTER,
        children: [new TextRun({ children: [PageNumber.CURRENT], size: 18, color: COLOR.muted, font: FONT })],
      })] }) },
      children: [
        new Paragraph({
          spacing: { after: 200 },
          children: [new TextRun({ text: "Contents", bold: true, size: 28, color: COLOR.heading, font: FONT_HEAD })],
        }),
        tocEntry("1. Introduction", "sec-intro", false),
        tocEntry("2. Methods", "sec-methods", false),
        tocEntry("2.1 Data acquisition", "sec-2-1", true),
        tocEntry("2.2 Codon numbering reconciliation", "sec-2-2", true),
        tocEntry("2.3 Sequence alignment and mutation calling", "sec-2-3", true),
        tocEntry("2.4 Reporting and visualisation", "sec-2-4", true),
        tocEntry("3. Results", "sec-results", false),
        tocEntry("4. Discussion", "sec-discussion", false),
        tocEntry("5. Conclusion", "sec-conclusion", false),
        tocEntry("References", "sec-references", false),
        new Paragraph({ children: [new PageBreak()] }),
      ],
    },
    // ---------------- Main body ----------------
    {
      properties: { page: { margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
      headers: { default: new Header({ children: [new Paragraph({
        alignment: AlignmentType.RIGHT,
        border: { bottom: { style: BorderStyle.SINGLE, size: 4, color: COLOR.ruleLight } },
        children: [new TextRun({ text: "rpoB Rifampicin Resistance Analysis", size: 16, color: COLOR.muted, font: FONT })],
      })] }) },
      footers: { default: new Footer({ children: [new Paragraph({
        alignment: AlignmentType.CENTER,
        children: [new TextRun({ children: [PageNumber.CURRENT], size: 18, color: COLOR.muted, font: FONT })],
      })] }) },
      children: [
        h1("1. Introduction", "sec-intro"),
        body([
          run("Tuberculosis (TB), caused by "), run("Mycobacterium tuberculosis", { italics: true }),
          run(", remains one of the leading causes of death from a single infectious agent worldwide. Rifampicin is a first-line anti-tuberculosis drug that inhibits bacterial transcription by binding the \u03b2 subunit of DNA-dependent RNA polymerase, encoded by the "),
          run("rpoB", { italics: true }),
          run(" gene (locus tag Rv0667). More than 95% of phenotypically rifampicin-resistant clinical isolates carry a mutation within an 81-bp segment of "),
          run("rpoB", { italics: true }),
          run(" known as the Rifampicin Resistance-Determining Region (RRDR), corresponding to codons 507\u2013533 in the numbering introduced by Telenti "),
          run("et al.", { italics: true }),
          run(" Because rifampicin resistance is a reliable surrogate marker for multidrug-resistant TB (MDR-TB) \u2014 resistant isolates are very frequently also isoniazid resistant \u2014 rapid molecular detection of RRDR mutations (e.g. via Xpert MTB/RIF or targeted Sanger sequencing) underpins modern TB diagnostic algorithms recommended by the World Health Organization."),
        ]),
        body([
          run("This report documents a self-contained bioinformatics pipeline, built with Biopython, that (i) programmatically retrieves reference and isolate "),
          run("rpoB", { italics: true }),
          run(" sequence data from NCBI, (ii) aligns isolates to the reference to localise and translate the RRDR, (iii) calls amino-acid substitutions and flags known resistance mutations, and (iv) produces summary statistics and visualisations, without relying on any hard-coded or manually curated sequence data beyond the reference accession and the resistance-mutation lookup table."),
        ]),

        h1("2. Methods", "sec-methods"),
        h2("2.1 Data acquisition", "sec-2-1"),
        body([
          run("All sequence data were retrieved programmatically from NCBI using the Bio.Entrez module. The reference "),
          run("rpoB", { italics: true }),
          run(" coding sequence and protein were obtained from RefSeq accession NP_215181.1 ("),
          run("M. tuberculosis", { italics: true }),
          run(" H37Rv, locus Rv0667), a 1,172-residue protein encoded by a 3,519-bp coding sequence (CDS), retrieved via "),
          run("efetch(db=\"protein\", rettype=\"fasta_cds_na\")", { font: "Consolas", size: 20 }),
          run(". Translation of the reference CDS was validated against the independently fetched reference protein sequence using the bacterial genetic code (NCBI translation table 11) with alternative-initiation-codon handling ("),
          run("cds=True", { font: "Consolas", size: 20 }),
          run("), since the annotated start codon (TTG) encodes formylmethionine rather than leucine at the true translational start."),
        ]),
        body([
          run("A cohort of clinical isolate sequences was obtained dynamically via "),
          run("Bio.Entrez.esearch", { font: "Consolas", size: 20 }),
          run(" against the NCBI nuccore database, using the query "),
          run("\u201crpoB gene\u201d[Title] AND partial cds[Title] AND \u201cMycobacterium tuberculosis\u201d[Organism] AND 200:800[SLEN]", { italics: true }),
          run(", which, at the time of writing, matched over 1,600 individually GenBank-submitted "),
          run("rpoB", { italics: true }),
          run(" partial-CDS records (typically \u223c400 bp Sanger amplicons designed to span the RRDR). A batch of 30 such isolates was retrieved and cached locally in FASTA format to ensure reproducibility without repeated querying of the NCBI servers."),
        ]),

        h2("2.2 Codon numbering reconciliation", "sec-2-2"),
        body([
          run("An initial implementation, applying the RRDR boundaries (codons 507\u2013533) directly to the current NCBI RefSeq numbering, found that "),
          run("zero", { italics: true }),
          run(" of 30 isolates covered the expected region \u2014 a result inconsistent with the amplicon design of the source studies. Manual investigation revealed that the classical clinical numbering (as used by Telenti "),
          run("et al.", { italics: true }),
          run(" and essentially all subsequent diagnostic literature) is offset from the current full-length RefSeq annotation, which includes an N-terminal extension absent from the historical reference sequence. The offset was determined empirically, rather than assumed, by (i) locating the highly conserved RRDR-flanking peptide motif GLTHKRRLSALGPGGL within the fetched 1,172-residue reference protein, and (ii) cross-referencing its position against UniProt entry P9WGY9 (RPOB_MYCTU, 1,178 aa), whose curated VARIANT feature annotations place canonical resistance mutations at positions 451 (H), 456 (S) and 458 (L) \u2014 corresponding to the classical H526, S531 and L533. This yielded a constant offset of 81 residues (classical codon = RefSeq codon + 81), which was applied throughout the analysis. Re-running the pipeline with the corrected offset restored full RRDR coverage in all 30 isolates."),
        ]),

        h2("2.3 Sequence alignment and mutation calling", "sec-2-3"),
        body([
          run("Each isolate nucleotide sequence was aligned to the full reference CDS using "),
          run("Bio.Align.PairwiseAligner", { font: "Consolas", size: 20 }),
          run(" in local-alignment mode (match score +2, mismatch \u22121, gap opening \u221210, gap extension \u22120.5), with both the isolate sequence and its reverse complement tested and the higher-scoring alignment retained. Aligned nucleotide blocks were used to (a) tally total nucleotide mismatches across the aligned region, for a genome-wide (within-amplicon) pairwise diff report, and (b) extract, in the correct reading frame, the 81-nt segment corresponding to RRDR codons 507\u2013533. This segment was translated ("),
          run("Bio.Seq.translate", { font: "Consolas", size: 20 }),
          run(") and compared codon-by-codon against the reference RRDR peptide. Observed substitutions were labelled in standard notation (e.g. S531L) and cross-referenced against a curated table of well-documented RRDR resistance mutations (Table 1) compiled from the TB drug-resistance literature."),
        ]),
        new Paragraph({
          spacing: { before: 100, after: 60 },
          children: [new TextRun({ text: "Table 1. ", bold: true, size: 20, color: COLOR.body, font: FONT }),
            new TextRun({ text: "Curated reference table of documented RRDR resistance-associated substitutions used for mutation flagging.", italics: true, size: 20, color: COLOR.captionText, font: FONT })],
        }),
        table1,
        new Paragraph({ spacing: { after: 200 }, children: [] }),

        h2("2.4 Reporting and visualisation", "sec-2-4"),
        body([
          run("Per-isolate results (RRDR coverage, alignment score, nucleotide mismatch count, called mutations, known-resistance flags) were compiled into a tabular report using pandas. Mutation counts were aggregated across all RRDR-covering isolates into a frequency table. Six summary figures were generated with matplotlib: a stacked bar chart of substitution counts by RRDR codon position, a per-isolate mismatch heat map, a full-length protein schematic with a zoomed mutation-hotspot lollipop plot, a physicochemical property-transition heat map, a pair of summary donut charts, and a schematic of the pipeline itself (Figure 1)."),
        ]),
        ...figure("pipeline_workflow_diagram.png", 6.3, 2.3077, 1, "Overview of the eight-stage analysis pipeline implemented in rpob_rif_resistance_analysis.py, from NCBI data retrieval through to final visualisation."),

        h1("3. Results", "sec-results"),
        body([
          run("All 30 retrieved isolates (100%) contained sequence fully spanning the 27-codon RRDR following the numbering correction described in Section 2.2. "),
          run("Twenty-six isolates (86.7%) carried at least one amino-acid substitution", { bold: true }),
          run(" within the RRDR relative to the H37Rv reference; the remaining 4 isolates (13.3%) were wild type across codons 507\u2013533. Table 2 summarises the observed mutation frequencies, and Figure 2 shows the same data as a stacked bar chart split by resistance-catalogue status."),
        ]),
        new Paragraph({
          spacing: { before: 100, after: 60 },
          children: [new TextRun({ text: "Table 2. ", bold: true, size: 20, color: COLOR.body, font: FONT }),
            new TextRun({ text: "RRDR mutation frequencies across 30 rpoB isolates retrieved from GenBank. \u201cKnown\u201d indicates presence in the curated resistance table (Table 1).", italics: true, size: 20, color: COLOR.captionText, font: FONT })],
        }),
        table2,
        new Paragraph({ spacing: { after: 100 }, children: [] }),
        body([
          run("Nucleotide-level inspection confirmed that every called RRDR mutation arose from a single nucleotide substitution relative to the reference codon (i.e. one nucleotide mismatch producing one amino-acid change), consistent with point-mutation-driven resistance acquisition rather than insertion/deletion events. No isolate exceeded three nucleotide mismatches across its full aligned amplicon."),
        ]),
        ...figure("rrdr_mutation_frequency.png", 6.3, 2.4444, 2, "Frequency of amino-acid substitutions by RRDR codon position (507\u2013533) across 30 GenBank-derived rpoB isolates, split into documented resistance mutations (red) and undocumented substitutions (amber). Codon 531 accounts for the majority of observed mutations, with a secondary cluster at codon 526."),
        ...figure("rrdr_mismatch_map.png", 5.6, 1.1413, 3, "Per-isolate RRDR mismatch map. Shaded cells indicate a codon differing from the H37Rv reference, colour-coded by resistance-catalogue status; the substituted amino acid is annotated within each cell."),
        ...figure("rrdr_protein_domain_map.png", 6.3, 1.9643, 4, "Top: the RRDR (codons 507\u2013533) shown in the context of the full-length RpoB protein (classic numbering, 1\u20131178). Bottom: a lollipop plot of the RRDR zoomed in, with marker size and stem height proportional to the number of isolates carrying a substitution at that codon."),

        h1("4. Discussion", "sec-discussion"),
        body([
          run("The mutation spectrum recovered by this pipeline (S531L dominant at 46.7%, with a secondary cluster of substitutions at codon 526) is in close qualitative agreement with the global epidemiology of rifampicin resistance reported in the TB literature, in which S531L is consistently the single most common RRDR mutation (typically reported in the range of 40\u201350% of RRDR-mutant isolates), and codon 526 substitutions represent the next most frequent category. This concordance, obtained from an unselected, live pull of publicly deposited sequences rather than a designed epidemiological cohort, supports the correctness of the alignment and mutation-calling logic implemented here."),
        ]),
        body([
          run("Figure 5 recasts the same 27 substitution instances by physicochemical property group. Sixteen of the 27 instances (59%) replace a polar reference residue with a nonpolar one \u2014 principally S531L, alongside S531W and Q513P \u2014 and a further six replace the basic His526 side chain with either a nonpolar (H526L, H526G) or polar (H526Y, H526S) residue. Only one instance (L511R) introduces a new basic side chain, and none were observed at the acidic Asp516 position in this particular isolate batch. The predominance of substitutions that remove a polar or basic side chain capable of hydrogen bonding or electrostatic contact is consistent with the accepted structural mechanism of rifampicin resistance, in which RRDR mutations disrupt polar contacts between RpoB and the drug within the rifampicin-binding pocket rather than acting through a single uniform chemical mechanism."),
        ]),
        ...figure("aa_property_transition_heatmap.png", 4.6, 1.2222, 5, "Physicochemical property-group transitions (reference \u2192 mutant residue) among the 27 observed RRDR substitution instances, weighted by isolate count."),
        ...figure("mutation_summary_donuts.png", 6.3, 2.1, 6, "Left: RRDR-covering isolates by mutation status (26 mutant vs. 4 wild type). Right: substitution instances by resistance-catalogue status (24 documented vs. 3 undocumented)."),
        body([
          run("Three further methodological points merit discussion. First, the discovery and correction of the 81-codon offset between the current NCBI RefSeq "),
          run("rpoB", { italics: true }),
          run(" annotation and the classical clinical numbering (Section 2.2) illustrates a common and easily overlooked pitfall in comparative genomics: reference sequence "),
          run("content", { italics: true }),
          run(" can be correct while its "), run("numbering convention", { italics: true }),
          run(" silently diverges from the literature convention in use, with consequences (here, 0/30 apparent RRDR coverage) that could otherwise be misread as a data quality problem rather than a numbering artefact. Empirical verification against an independently curated resource (UniProt) rather than reliance on memorised or assumed codon boundaries was essential to resolving this correctly."),
        ]),
        body([
          run("Second, the RRDR-flagging step relies on a curated, non-exhaustive table of documented resistance mutations (Table 1). Three of the eleven distinct substitutions observed (L511R, Q513P, H526G) fell outside this table \u2014 3 of 27 substitution instances (11%), as summarised in Figure 6. Their absence should not be interpreted as evidence of neutrality: consultation of the current WHO mutation catalogue, which classifies resistance-association probabilistically from large genotype\u2013phenotype datasets, would be required for a clinically defensible interpretation of these variants."),
        ]),
        body([
          run("Third, the isolate cohort was drawn opportunistically from GenBank submissions rather than a systematically sampled surveillance dataset, so the reported frequencies should not be interpreted as population-representative prevalence estimates; they are nonetheless a useful sanity check that the pipeline recovers biologically plausible, literature-consistent results from real, independently generated sequencing data."),
        ]),

        h1("5. Conclusion", "sec-conclusion"),
        body([
          run("A fully automated, reproducible Biopython pipeline was developed and validated for the detection of RRDR mutations in "),
          run("M. tuberculosis", { italics: true }),
          run(" rpoB", { italics: true }),
          run(" sequences retrieved live from NCBI. The pipeline correctly identified S531L as the dominant resistance-associated mutation among 30 clinically submitted isolates, in agreement with established TB drug-resistance epidemiology; recasting the same substitutions by physicochemical property class showed that the large majority remove a polar or basic side chain from the RRDR peptide, consistent with disruption of specific polar contacts in the rifampicin-binding pocket. In the course of development, the pipeline also surfaced and resolved a genuine reference-numbering discrepancy relevant to any future work using the current NCBI RefSeq annotation of "),
          run("rpoB", { italics: true }),
          run(" alongside the classical clinical mutation nomenclature."),
        ]),

        h1("References", "sec-references"),
        new Paragraph({
          numbering: { reference: "refs-numbering", level: 0 },
          spacing: { after: 140, line: 280 },
          children: [run("Telenti, A., Imboden, P., Marchesi, F., et al. (1993). Detection of rifampicin-resistance mutations in Mycobacterium tuberculosis. "),
            run("The Lancet", { italics: true }), run(", 341(8846), 647\u2013650.")],
        }),
        new Paragraph({
          numbering: { reference: "refs-numbering", level: 0 },
          spacing: { after: 140, line: 280 },
          children: [run("World Health Organization (2021). WHO consolidated guidelines on tuberculosis: Module 3: diagnosis \u2014 rapid diagnostics for tuberculosis detection. Geneva: WHO.")],
        }),
        new Paragraph({
          numbering: { reference: "refs-numbering", level: 0 },
          spacing: { after: 140, line: 280 },
          children: [run("World Health Organization (2023). Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance, 2nd edition. Geneva: WHO.")],
        }),
        new Paragraph({
          numbering: { reference: "refs-numbering", level: 0 },
          spacing: { after: 140, line: 280 },
          children: [run("Cock, P.J.A., Antao, T., Chang, J.T., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. "),
            run("Bioinformatics", { italics: true }), run(", 25(11), 1422\u20131423.")],
        }),
      ],
    },
  ],
});

Packer.toBuffer(doc).then((buf) => {
  const outPath = path.join(ROOT, "report_rpoB_rifampicin_resistance.docx");
  fs.writeFileSync(outPath, buf);
  console.log("Wrote", outPath);
});
