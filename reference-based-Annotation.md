# Aligning Transcripts to the *A. carolinensis* transcriptome
For the reference based annotation I will keep things simple, and align reads to the *Anolis carolinsis* transcriptome. This is the best annotated transcriptome for the genus, and is based on the first, and possibility still best, assembled squamate genome.

## [BLAT](https://genome.ucsc.edu/FAQ/FAQblat.html#blat3)
I attempted to align all transcripts from the *Anolis distichus* transcriptome - which we assembled with the Oyster River Protocol to the *Anolis carolinensis* cDNA that I downloaded from ENSEMBL's latest version (2020-07-01).

Noticed that I did two alignment runs, one against the Amino Acid Sequence, and a second against the cDNA. I aligned the *A. distichus* transcripts against the *A. carolinensis* Amino Acids as I was concerned that these two species might have diverged too much, and that I would thus not be able to align transcripts to the cDNA. Luckily, I was wrong, and I got very good mapping to the cDNA, which I kept for downstream analyses.

```shell
zcat $carolinensis_cdna_path/Anolis_carolinensis.AnoCar2.0.cdna.all.fa.gz > $annotation_path/A_carolinensis_cdna.fa
zcat $transcriptome_path/10840_assembly.ORP.fasta.gz > $annotation_path/A_distichus_cdna.fa

$blat_path/blat $annotation_path/A_carolinensis_cdna.fa $annotation_path/A_distichus_cdna.fa -out=blast8 $annotation_path/A_distichus_cdna.tab

# Here I will keep the best score (first per kit) and I will use it to grep the sequences from cdna data. Notice that here I'm also making a multifasta to a single line
awk '! a[$1]++' $annotation_path/A_distichus_cdna.tab | awk '{print $1}' | grep -A1 -wFf - <(awk '/^>/ {printf("\n%s\n" $0);next; } { printf("%s" $0);}  END {printf("\n");}' $annotation_path/A_distichus_cdna.fa) | sed '/--/d' \
> $annotation_path/A_distichus_cdna_aligned.fa

awk '! a[$1]++' $annotation_path/A_distichus_cdna.tab | awk '{print $1}' > $annotation_path/A_distichus_cdna_top.tab
```

Now that I have the best hit per transcript, I will use a a hash table to match the transcripts in A_dist_2_A_carol_tx.tab to *A. carolinensis* genes.
Notice that I will use the ensembl2namedgene.tab file that I obtained from Uniprot and that has the genotype to transcript to gene name link for *A carolinensis*. You can easily find a file like this for your favorite critter at ENSEMBL's [BioMart](https://uswest.ensembl.org/info/data/biomart/index.html).

```shell
awk 'BEGIN { OFS = "\t"} { print $1,$2}' $annotation_path/ref_based/A_distichus_cdna_top.tab | sed 's/\.[0-9]$//' > $annotation_path/ref_based/A_dist_tx_2_A_carol_tx.tab 

awk -F "\t" 'BEGIN {OFS = "\t"} FNR==NR {h[$1] = $2; h[$2] = $1; next} ($3 in h) {print h[$2] $1 $2 $3 ; next}' $annotation_path/ref_based/A_dist_tx_2_A_carol_tx.tab $annotation_path/ensembl2namedgene.tab > $annotation_path/A_dist_2_A_carol_cdna_ket.tab
wc -l $annotation_path/ref_based/A_dist_2_A_carol_cdna_ket.tab
# 8799 out of 10491 linked to gene names
```

# Now that we have both of these rough annotations, I will merge them together to obtain the final assembly.