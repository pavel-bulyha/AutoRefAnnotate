# AutoRefAnnotate

Reference-based auto-annotator for mitochondrial genomes using pairwise local alignment (Smith-Waterman algorithm). Searches for reference genes in target genomes and exports annotations in GenBank or GFF3 format.

## Features

- Local pairwise alignment with both forward and reverse-complement strand search
- Support for protein-coding genes (CDS) and RNA genes (rRNA, tRNA)
- Invertebrate mitochondrial genetic code (transl_table=5) by default
- Output in GenBank (.gb) or GFF3 (.gff) format
- Configurable alignment score threshold
- CLI interface

## Installation

```bash
git clone https://github.com/yourusername/AutoRefAnnotate.git
cd AutoRefAnnotate
python -m venv venv

# Windows
venv\Scripts\activate
# Linux/macOS
source venv/bin/activate

pip install -r requirements.txt
```

### requirements.txt

```
biopython>=1.80
```

## Usage

Basic usage:

```bash
python auto_annotator.py -g path/to/genomes -G path/to/genes
```

With custom output format and folder:

```bash
python auto_annotator.py -g path/to/genomes -G path/to/genes -f gff -o results
```

With adjusted score threshold:

```bash
python auto_annotator.py -g path/to/genomes -G path/to/genes -t 800
```

## Input

- `-g / --genomes` — folder with target genome files in FASTA format (`.fas`)
- `-G / --genes` — folder with reference gene files in FASTA format (`.fas`)

Each reference gene should be a single FASTA file named after the gene (e.g., `COX-1.fas`, `NAD1.fas`, `12S.fas`).

## Output

| Format | Flag | Description |
|--------|------|-------------|
| GenBank | `-f gb` (default) | Standard `.gb` files with `gene` and `CDS` features |
| GFF3 | `-f gff` | Standard `.gff` files compatible with IGV, JBrowse, etc. |

Files are written to the output folder specified with `-o` (default: `annotated/`).

## CLI Arguments

| Argument | Short | Required | Default | Description |
|----------|-------|----------|---------|-------------|
| `--genomes` | `-g` | Yes | — | Path to folder with genome files |
| `--genes` | `-G` | Yes | — | Path to folder with reference gene files |
| `--output-dir` | `-o` | No | `annotated` | Output folder |
| `--format` | `-f` | No | `gb` | Output format: `gb` or `gff` |
| `--threshold` | `-t` | No | `500` | Minimum alignment score |

## Alignment Parameters

Default scoring scheme (Smith-Waterman local alignment):

- Match: +2
- Mismatch: -3
- Gap open: -10
- Gap extend: -1

These can be modified in the `setup_aligner()` function.

## Notes

- Intended for mitochondrial genome annotation of invertebrates
- For publication-quality annotation, results should be manually verified and refined (start/stop codons, introns, tRNA secondary structures)
- For large-scale or production annotation, consider specialized tools such as MITOS2, MitoZ, or MitoFi
