import os
import glob
import argparse
from datetime import datetime
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.Align import PairwiseAligner

def setup_aligner():
    """Configure pairwise alignment parameters for local alignment (Smith-Waterman)."""
    aligner = PairwiseAligner()
    aligner.mode = 'local'
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -1
    return aligner

def get_best_hit(aligner, genome_seq, gene_seq, gene_name, genome_name):
    """Find the best alignment hit for both forward and reverse-complement strands."""
    best_result = None
    max_score = -1
    
    for strand, seq_to_align in [('+', gene_seq), ('-', gene_seq.reverse_complement())]:
        try:
            alignments = aligner.align(genome_seq, seq_to_align)
            best_aln = next(iter(alignments), None)
            if best_aln is None:
                continue
            
            score = best_aln.score
            
            if score > max_score and score >= MIN_SCORE_THRESHOLD:
                max_score = score
                # Convert numpy int64 to native Python int for Biopython compatibility
                target_start = int(best_aln.aligned[0][0][0])
                target_end = int(best_aln.aligned[0][-1][1])
                length = target_end - target_start
                
                best_result = {
                    'genome': genome_name,
                    'gene': gene_name,
                    'start': target_start,
                    'end': target_end,
                    'strand': strand,
                    'length': length,
                    'score': int(score)
                }
        except OverflowError:
            continue
        except Exception:
            continue
    
    return best_result

def export_to_genbank(genome_file, genome_hits, output_dir):
    """Export annotations to GenBank (.gb) format."""
    genome_record = next(SeqIO.parse(genome_file, "fasta"))
    
    annotated_record = SeqRecord(
        genome_record.seq,
        id=genome_record.id,
        name=genome_record.id,
        description=f"Annotated mitochondrial genome",
        annotations={
            "molecule_type": "DNA",
            "topology": "circular",
            "date": datetime.now().strftime("%d-%b-%Y").upper()
        }
    )
    
    for hit in sorted(genome_hits, key=lambda x: x['start']):
        strand = 1 if hit['strand'] == '+' else -1
        
        # Ensure native Python int types for Biopython compatibility
        start = int(hit['start'])
        end = int(hit['end'])
        score = int(hit['score'])
        
        gene_feature = SeqFeature(
            FeatureLocation(start, end, strand=strand),
            type="gene",
            qualifiers={"gene": hit['gene'], "note": f"score: {score}"}
        )
        annotated_record.features.append(gene_feature)
        
        # Add CDS feature for protein-coding genes
        protein_genes = ['COX-1', 'COX-2', 'COX-3', 'NAD1', 'NAD2', 'NAD3', 
                        'NAD4', 'NAD4L', 'NAD5', 'NAD6', 'ATP-6', 'ATP-8', 'CYTB']
        if hit['gene'] in protein_genes:
            cds_feature = SeqFeature(
                FeatureLocation(start, end, strand=strand),
                type="CDS",
                qualifiers={
                    "gene": hit['gene'],
                    "codon_start": 1,
                    "transl_table": 5,  # Invertebrate mitochondrial genetic code
                    "product": f"{hit['gene']} protein"
                }
            )
            annotated_record.features.append(cds_feature)
    
    output_file = os.path.join(output_dir, f"{os.path.splitext(os.path.basename(genome_file))[0]}.gb")
    SeqIO.write(annotated_record, output_file, "genbank")
    return output_file

def export_to_gff3(genome_file, genome_hits, output_dir):
    """Export annotations to GFF3 (.gff) format."""
    genome_record = next(SeqIO.parse(genome_file, "fasta"))
    genome_name = os.path.splitext(os.path.basename(genome_file))[0]
    
    output_file = os.path.join(output_dir, f"{genome_name}.gff")
    
    with open(output_file, 'w', encoding='utf-8') as gff:
        gff.write("##gff-version 3\n")
        
        for hit in sorted(genome_hits, key=lambda x: x['start']):
            # GFF3 uses 1-based coordinates
            start = int(hit['start']) + 1
            end = int(hit['end'])
            strand = hit['strand']
            score = int(hit['score'])
            
            gff.write(f"{genome_name}\tauto_annotator\tgene\t{start}\t{end}\t{score}\t{strand}\t.\tID={hit['gene']};Name={hit['gene']};Note=score:{score}\n")
            
            protein_genes = ['COX-1', 'COX-2', 'COX-3', 'NAD1', 'NAD2', 'NAD3', 
                            'NAD4', 'NAD4L', 'NAD5', 'NAD6', 'ATP-6', 'ATP-8', 'CYTB']
            if hit['gene'] in protein_genes:
                gff.write(f"{genome_name}\tauto_annotator\tCDS\t{start}\t{end}\t{score}\t{strand}\t0\tID={hit['gene']}_cds;Parent={hit['gene']};Name={hit['gene']};codon_start=1;transl_table=5\n")
    
    return output_file

def main():
    parser = argparse.ArgumentParser(
        description='Reference-based genome auto-annotator using pairwise local alignment',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python auto_annotator.py -g genomes -G genes
  python auto_annotator.py -g genomes -G genes -f gff
  python auto_annotator.py -g genomes -G genes -f gb -o annotated_genomes -t 800
        """
    )
    
    parser.add_argument('-g', '--genomes', required=True, help='Path to folder with genome files (.fas)')
    parser.add_argument('-G', '--genes', required=True, help='Path to folder with reference gene files (.fas)')
    parser.add_argument('-o', '--output-dir', default='annotated', help='Output folder (default: annotated)')
    parser.add_argument('-f', '--format', choices=['gb', 'gff'], default='gb', help='Output format: gb (GenBank) or gff (GFF3), default: gb')
    parser.add_argument('-t', '--threshold', type=int, default=500, help='Minimum alignment score threshold (default: 500)')
    
    args = parser.parse_args()
    
    global MIN_SCORE_THRESHOLD
    MIN_SCORE_THRESHOLD = args.threshold
    
    print("="*60)
    print(" GENOME AUTO-ANNOTATOR")
    print("="*60)
    print(f"Genomes folder:  {args.genomes}")
    print(f"Genes folder:    {args.genes}")
    print(f"Output folder:   {args.output_dir}")
    print(f"Output format:   {args.format.upper()}")
    print(f"Score threshold: {args.threshold}")
    print("="*60)
    
    if not os.path.isdir(args.genomes):
        print(f"\n❌ Error: Folder '{args.genomes}' does not exist!")
        return
    
    if not os.path.isdir(args.genes):
        print(f"\n❌ Error: Folder '{args.genes}' does not exist!")
        return
    
    aligner = setup_aligner()
    
    if not os.path.exists(args.output_dir):
        os.makedirs(args.output_dir)

    genome_files = sorted(glob.glob(os.path.join(args.genomes, "*.fas")))
    gene_files = sorted(glob.glob(os.path.join(args.genes, "*.fas")))
    
    if not genome_files:
        print(f"\n❌ Error: No .fas files found in '{args.genomes}'")
        return
    
    if not gene_files:
        print(f"\n❌ Error: No .fas files found in '{args.genes}'")
        return

    print(f"\n✅ Genomes found: {len(genome_files)}")
    print(f"✅ Genes found:   {len(gene_files)}")
    print("-" * 60)

    # Load reference genes into memory
    genes = {}
    for gf in gene_files:
        gene_name = os.path.splitext(os.path.basename(gf))[0]
        gene_record = next(SeqIO.parse(gf, "fasta"))
        genes[gene_name] = gene_record.seq.upper()

    total_tasks = len(genome_files) * len(genes)
    current_task = 0
    exported_files = []

    for genome_file in genome_files:
        genome_name = os.path.splitext(os.path.basename(genome_file))[0]
        print(f"\n🔬 Analyzing genome: {genome_name}")
        
        genome_record = next(SeqIO.parse(genome_file, "fasta"))
        genome_seq = genome_record.seq.upper()
        
        genome_hits = []

        for gene_name, gene_seq in genes.items():
            current_task += 1
            progress = (current_task / total_tasks) * 100
            print(f"  → {gene_name} [{progress:.1f}%]", end='\r')
            
            hit = get_best_hit(aligner, genome_seq, gene_seq, gene_name, genome_name)
            
            if hit:
                genome_hits.append(hit)
        
        # Export to the selected format
        if args.format == 'gb':
            output_file = export_to_genbank(genome_file, genome_hits, args.output_dir)
        else:
            output_file = export_to_gff3(genome_file, genome_hits, args.output_dir)
        
        exported_files.append(output_file)
        print(f"  → {gene_name} [{progress:.1f}%] ✅ Genes found: {len(genome_hits)}")

    print("\n" + "="*60)
    print("✅ ANNOTATION COMPLETED!")
    print(f"📁 Files exported: {len(exported_files)}")
    print(f"📂 Output folder:  {os.path.abspath(args.output_dir)}")
    print("\nCreated files:")
    for f in exported_files:
        print(f"  • {os.path.basename(f)}")
    print("="*60)

if __name__ == "__main__":
    main()