#!/usr/bin/env bash
# Run once from the example working directory with Samtools 1.25 on PATH.
set -euo pipefail
export LC_ALL=C
mkdir data
cd data
base=https://raw.githubusercontent.com/nf-core/test-datasets/1714059f55170f2958e63979145c105ed0457acb/data/genomics/homo_sapiens
profile=https://www.bcgsc.ca/downloads/morinlab/hmftools-references/cobalt/GC_profile.1000bp.38.cnp
curl -fsSL --retry 3 "$base/genome/chr21/sequence/genome.fasta" -o chr21.fa
for sample in test test2; do
    curl -fsSL --retry 3 "$base/illumina/cram/$sample.paired_end.markduplicates.sorted.cram" -o "$sample.cram"
done
curl -fsSL --retry 3 "$profile" | awk '$1=="chr21"' > chr21.cnp
shasum -a 256 -c - <<'SUMS'
634829fe7eba3074f481818a448f7e504e19bdcb992d3388aad4de034739e0b2  chr21.fa
7937aa5ce4af5c9ab129744c0b1d1a7fd3a7cb7580330bd8a926e3eb302753f2  test.cram
2e0bf2bcef95cbbef52b3817b955a869920c63253d89d28bfdbdf85aa1c62c8e  test2.cram
08ce46a8812d080994be9b519737640c133a777a1c6de2c83f6b33a56cd733a8  chr21.cnp
SUMS
samtools faidx chr21.fa
samtools dict -o chr21.dict chr21.fa
prepare_sample() {
    samtools view -T chr21.fa -O cram,version=3.0,store_nm=1 -o "$2.cram" "$1.cram"
    samtools index "$2.cram"
}
prepare_sample test normal
prepare_sample test2 tumour

# PURPLE looks up all 24 chromosomes, even for this chr21-only fixture.
# These invented genes and transcripts are for the simulated example only.
python3 - <<'PYTHON'
from pathlib import Path
genes = ['GeneId,GeneName,Chromosome,Strand,GeneStart,GeneEnd,KaryotypeBand,Synonyms']
exons = ['GeneId,CanonicalTranscriptId,Strand,TransId,TransName,BioType,TransStart,TransEnd,'
         'ExonRank,ExonStart,ExonEnd,ExonPhase,ExonEndPhase,CodingStart,CodingEnd']
for index, chrom in enumerate((*range(1, 23), 'X', 'Y'), 1):
    gene = f'ENSGTEST{index}'
    genes.append(f'{gene},TEST{chrom},{chrom},1,33599150,33599349,q22,')
    exons.append(f'{gene},{index},1,{index},ENSTTEST{index},protein_coding,'
                 '33599150,33599349,1,33599150,33599349,0,0,33599150,33599347')
Path('ensembl_gene_data.csv').write_text('\n'.join(genes) + '\n')
Path('ensembl_trans_exon_data.csv').write_text('\n'.join(exons) + '\n')
PYTHON

# Example intervals and hotspot lists only. The simulated pair may yield empty VCFs.
printf 'chr21\t25763000\t46120000\n' > panel.bed
printf 'chr21\t25000000\t46200000\n' > confidence.bed
head -n 6 ../chr21.test.vcf > somatic.vcf
sed '3,6d' ../chr21.test.vcf > germline.vcf

# Synthetic panel of normals for testing only.
cat > pon.tsv <<'PON'
Chromosome	Position	Ref	Alt	SampleCount	MaxSampleReadCount	TotalReadCount
chr21	50100	T	C	11	8	55
PON

# Invented gene panel for the synthetic cache only.
cat > drivers.tsv <<'PANEL'
gene	reportMissense	reportNonsense	reportSplice	reportDeletion	reportHetDeletion	hetDeletionThreshold	reportLoh	reportDisruption	reportAmplification	amplificationRatio	reportSomaticHotspot	likelihoodType	reportGermlineVariant	reportGermlineHotspot	reportGermlineDisruption	reportGermlineDeletion	reportGermlineAmplification	additionalReportedTranscripts	reportPGX	reportHighExpression	reportNovelSpliceJunction
TEST21	TRUE	TRUE	TRUE	TRUE	FALSE	0.6	FALSE	TRUE	FALSE	3	TRUE	TSG	NONE	NONE	NONE	NONE	FALSE		FALSE	FALSE	FALSE
PANEL

# Additional invented annotation tables for LINX.
cat > ensembl_protein_features.csv <<'CSV'
TranscriptId,TranslationId,ProteinFeatureId,SeqStart,SeqEnd,HitDescription
21,21,21,1,25,Test
CSV
cat > ensembl_trans_splice_data.csv <<'CSV'
TransId,PreSpliceAcceptorPosition
21,33599149
CSV
cat > fusions.csv <<'CSV'
Type,FiveGene,ThreeGene,PubMedId,CancerTypes,KnownExonTranscript,KnownExonUpRange,KnownExonDownRange,HighImpactPromiscuous,Overrides
KNOWN_PAIR,TEST21,TEST22,,,,,,FALSE,
CSV

# Derive example-only microsatellites and synthetic annotation records.
python3 - <<'PYTHON'
import gzip
import re
from pathlib import Path

sequence = ''.join(Path("chr21.fa").read_text().splitlines()[1:])
with gzip.open("sites.tsv.gz", "wt") as stream:
    print("chromosome", "start", "end", "unit", sep="\t", file=stream)
    for match in re.finditer(r"([ACGT]{1,4}?)\1{4,}", sequence):
        print("chr21", match.start() + 1, match.end(), match[1], sep="\t", file=stream)
data = Path(".")
(data / "gnomad.csv").write_text("Chromosome,Position,Ref,Alt,Frequency\nchr21,50100,T,C,0.00001\n")
(data / "map.bed").write_text("chr21\t0\t46709983\t0.99\n")
(data / "block.bed").write_text("chr21\t1000\t1100\n")
header = ("##fileformat=VCFv4.2\n##contig=<ID=chr21,length=46709983>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
(data / "block.vcf").write_text(header + "chr21\t500\t.\tT\tC\t.\tPASS\t.\n")
(data / "clinvar.vcf").write_text(header)
(data / "pon.bed").write_text("chr21\t500\t501\t.\t5\t+\n")
(data / "pon.bedpe").write_text("chr21\t500\t501\tchr21\t800\t801\t.\t5\t+\t-\n")
(data / "hotspots.bedpe").write_text("chr21\t500\t501\tchr21\t800\t801\tTEST1_TEST2\t0\t+\t-\n")
(data / "unmap.tsv").write_text("Chromosome\tPosStart\tPosEnd\tMaxDepth\nchr21\t2000\t2100\t500\n")
(data / "repeats.fa").write_text("SW\nscore\n\n100 0 0 0 chr21 3000 3050 (0) + TEST LINE 1 50 (0) 1\n")
PYTHON
