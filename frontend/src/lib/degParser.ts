export interface ParsedDegTable {
  headers: string[];
  rows: string[][];
  delimiter: ',' | '\t' | ';';
  detectedGeneCol: number;
  detectedLfcCol: number;
  detectedPCol: number; // -1 if none detected
}

export interface DegSplitResult {
  up: string[];
  down: string[];
  totalRows: number;
  skippedInvalid: number;
}

function splitDelimitedLine(line: string, delimiter: string): string[] {
  const fields: string[] = [];
  let cur = '';
  let inQuotes = false;
  for (let i = 0; i < line.length; i++) {
    const ch = line[i];
    if (inQuotes) {
      if (ch === '"') {
        if (line[i + 1] === '"') {
          cur += '"';
          i += 1;
        } else {
          inQuotes = false;
        }
      } else {
        cur += ch;
      }
    } else if (ch === '"') {
      inQuotes = true;
    } else if (ch === delimiter) {
      fields.push(cur.trim());
      cur = '';
    } else {
      cur += ch;
    }
  }
  fields.push(cur.trim());
  return fields;
}

function detectDelimiter(headerLine: string): ',' | '\t' | ';' {
  const tabs = (headerLine.match(/\t/g) ?? []).length;
  const commas = (headerLine.match(/,/g) ?? []).length;
  const semis = (headerLine.match(/;/g) ?? []).length;
  if (tabs >= commas && tabs >= semis && tabs > 0) return '\t';
  if (semis > commas && semis > 0) return ';';
  return ',';
}

function normalizeHeader(h: string): string {
  return h.trim().toLowerCase().replace(/[^a-z0-9]+/g, '_').replace(/^_|_$/g, '');
}

const GENE_COL_PATTERNS = [
  'gene_symbol', 'symbol', 'hgnc_symbol', 'gene_name', 'gene', 'genes', 'names', 'feature', 'gene_id', 'entrez', 'id',
];
const LFC_COL_PATTERNS = [
  'log2foldchange', 'log2fc', 'log2_fc', 'log2_fold_change', 'logfc', 'log_fc', 'logfoldchanges', 'lfc', 'foldchange', 'beta', 'coef', 'score', 'stat',
];
const P_COL_PATTERNS = [
  'padj', 'p_adj', 'fdr', 'adj_p_val', 'adjp', 'pvals_adj', 'qval', 'q_val', 'qvalue', 'q_value', 'bh_fdr', 'pvalue', 'p_value', 'pval', 'p_val',
];

function matchHeader(headers: string[], patterns: string[]): number {
  const normalized = headers.map(normalizeHeader);
  for (const pat of patterns) {
    const exact = normalized.indexOf(pat);
    if (exact >= 0) return exact;
  }
  for (const pat of patterns) {
    const partial = normalized.findIndex(h => h.includes(pat));
    if (partial >= 0) return partial;
  }
  return -1;
}

export function parseDegTable(rawText: string): ParsedDegTable | { error: string } {
  const lines = rawText
    .replace(/^\uFEFF/, '')
    .split(/\r?\n/)
    .filter(l => l.trim().length > 0 && !l.trimStart().startsWith('#'));

  if (lines.length < 2) {
    return { error: 'File must contain a header row and at least one data row.' };
  }

  const delimiter = detectDelimiter(lines[0]);
  const rawHeaders = splitDelimitedLine(lines[0], delimiter);
  const rows: string[][] = [];
  for (let i = 1; i < lines.length; i++) {
    const cols = splitDelimitedLine(lines[i], delimiter);
    if (cols.some(c => c.length > 0)) rows.push(cols);
  }
  if (!rows.length) return { error: 'No data rows found below the header.' };

  // R write.csv(deseq2_res) sometimes omits the header for row names (first column has one extra field per data row).
  let headers = [...rawHeaders];
  if (rows[0].length === headers.length + 1) {
    headers = ['gene', ...headers];
  } else {
    headers = headers.map((h, idx) => (h.trim() ? h.trim() : idx === 0 ? 'gene' : `col_${idx + 1}`));
  }

  let detectedGeneCol = matchHeader(headers, GENE_COL_PATTERNS);
  if (detectedGeneCol < 0) detectedGeneCol = 0;

  let detectedLfcCol = matchHeader(headers, LFC_COL_PATTERNS);
  if (detectedLfcCol < 0) {
    // Fallback: pick first numeric column after gene col
    for (let c = 0; c < headers.length; c++) {
      if (c === detectedGeneCol) continue;
      const sampleVal = Number(rows[0][c]);
      if (Number.isFinite(sampleVal)) {
        detectedLfcCol = c;
        break;
      }
    }
  }
  if (detectedLfcCol < 0) {
    return { error: 'Could not detect a numeric fold-change column (e.g. log2FoldChange, logFC, or logfoldchanges).' };
  }

  const detectedPCol = matchHeader(headers, P_COL_PATTERNS);

  return {
    headers,
    rows,
    delimiter,
    detectedGeneCol,
    detectedLfcCol,
    detectedPCol,
  };
}

export function splitDegSignature(
  table: ParsedDegTable,
  opts: { geneCol: number; lfcCol: number; pCol: number; minAbsLfc: number; maxPadj: number },
): DegSplitResult {
  const upRanked: { gene: string; lfc: number }[] = [];
  const downRanked: { gene: string; lfc: number }[] = [];
  let skippedInvalid = 0;

  for (const row of table.rows) {
    const rawGene = (row[opts.geneCol] ?? '').trim();
    if (!rawGene || rawGene.toUpperCase() === 'NA') {
      skippedInvalid += 1;
      continue;
    }
    const lfcRaw = (row[opts.lfcCol] ?? '').trim();
    const lfc = lfcRaw === '' || lfcRaw.toUpperCase() === 'NA' ? Number.NaN : Number(lfcRaw);
    if (!Number.isFinite(lfc)) {
      skippedInvalid += 1;
      continue;
    }
    if (opts.pCol >= 0) {
      const pRaw = (row[opts.pCol] ?? '').trim();
      const pVal = pRaw === '' || pRaw.toUpperCase() === 'NA' ? Number.NaN : Number(pRaw);
      if (!Number.isFinite(pVal) || pVal > opts.maxPadj) continue;
    }
    if (lfc >= opts.minAbsLfc) {
      upRanked.push({ gene: rawGene, lfc });
    } else if (lfc <= -opts.minAbsLfc) {
      downRanked.push({ gene: rawGene, lfc });
    }
  }

  upRanked.sort((a, b) => b.lfc - a.lfc || a.gene.localeCompare(b.gene));
  downRanked.sort((a, b) => a.lfc - b.lfc || a.gene.localeCompare(b.gene));

  const seenUp = new Set<string>();
  const up: string[] = [];
  for (const item of upRanked) {
    const k = item.gene.toUpperCase();
    if (!seenUp.has(k)) {
      seenUp.add(k);
      up.push(item.gene);
    }
  }
  const seenDown = new Set<string>();
  const down: string[] = [];
  for (const item of downRanked) {
    const k = item.gene.toUpperCase();
    if (!seenDown.has(k) && !seenUp.has(k)) {
      seenDown.add(k);
      down.push(item.gene);
    }
  }

  return {
    up,
    down,
    totalRows: table.rows.length,
    skippedInvalid,
  };
}

export const SAMPLE_DESEQ2_CSV = [
  'gene,baseMean,log2FoldChange,lfcSE,stat,pvalue,padj',
  'CDKN2A,412.4,2.84,0.24,11.83,2.7e-32,1.1e-29',
  'CDKN1A,1820.1,2.31,0.19,12.16,5.1e-34,4.2e-31',
  'IL6,285.9,3.12,0.31,10.06,8.2e-24,1.9e-21',
  'SERPINE1,1240.3,2.05,0.22,9.32,1.1e-20,1.7e-18',
  'TNF,194.2,1.94,0.25,7.76,8.5e-15,6.4e-13',
  'MTOR,945.8,1.18,0.17,6.94,3.9e-12,2.1e-10',
  'RPS6KB1,610.5,1.04,0.18,5.78,7.4e-9,2.8e-7',
  'AKT1,1520.0,0.92,0.16,5.75,8.9e-9,3.1e-7',
  'STAT3,1104.2,1.35,0.20,6.75,1.5e-11,7.3e-10',
  'NFKB1,890.6,1.41,0.21,6.71,1.9e-11,8.8e-10',
  'ULK1,520.4,-1.48,0.21,-7.05,1.8e-12,1.0e-10',
  'BECN1,780.1,-1.26,0.19,-6.63,3.3e-11,1.4e-9',
  'FOXO3,645.7,-1.62,0.22,-7.36,1.8e-13,1.2e-11',
  'SIRT1,532.9,-1.39,0.20,-6.95,3.6e-12,2.0e-10',
  'PRKAA2,415.0,-1.15,0.19,-6.05,1.4e-9,5.8e-8',
  'ATG5,690.2,-1.08,0.18,-6.00,1.9e-9,7.6e-8',
  'ATG7,610.8,-0.96,0.17,-5.65,1.6e-8,5.4e-7',
  'PPARGC1A,320.4,-1.88,0.25,-7.52,5.4e-14,3.8e-12',
  'GAPDH,18420.0,0.08,0.09,0.89,0.37,0.68',
  'ACTB,22190.5,-0.04,0.08,-0.50,0.62,0.81',
].join('\n');
