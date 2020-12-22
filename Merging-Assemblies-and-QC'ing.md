# Merging the *de novo* sma3s annotation and the aligned transcripts to *A. carolinensis*

I will make a 'hybrid' annotation of the transcriptome which include the transcripts from *A. distichus* that align to the *A. carolinensis* transcriptome and have open reading frames, complemented by the transcripts annotated *de novo* with sma3s that which did not align to the *A. carolinensis* transcriptome. Then, I will run this file with concatenated transcripts through CD-HIT to reduce redundancy.

## Identifying Open Reading Frames

There are a few software out there that can help you identify open reading frames in your transcripts. [Transdecoder](https://github.com/TransDecoder/TransDecoder/wiki) is one such software. I particularly like [genemark](http://exon.gatech.edu/GeneMark/), which is brought to us by the same folks that developed BRAKER, AUGUSTUS, and other such software that are widely used in genome annotation. I use GeneMarkS-T, the software from the GeneMark suite that is specially geared toward identifying protein coding regions from RNA transcripts. Check out their [GitHub](https://github.com/Magdoll/SQANTI2/tree/master/utilities/gmst) page and the publication if you want to learn more. As so many things in our field, the answer to identifying coding regions in transcripts seems to rely on Hidden Markov Models.

```shell
genemark_path=/panfs/pfs.local/work/glor/p470d241/Programs/gmst_linux_64

mkdir $annotation_path/ref_based/genemark
cd $annotation_path/ref_based/genemark
$genemark_path/gmst.pl --fnn --faa --clean 1 --output $annotation_path/ref_based/genemark/A_distichus_cdna_aligned $annotation_path/ref_based/A_distichus_cdna_aligned.fa
# 25261 transcripts

# I will make a file that is basically a list with the transcripts that have ORFs
grep '>' $annotation_path/ref_based/genemark/A_distichus_cdna_aligned.fnn | awk '{print $1}' | sed 's/>//g' > $annotation_path/ref_based/genemark/A_distichus_cdna_aligned_orf.tab

# And make a file with a simpler header (without genemarker's headers)
awk '{print $1}' $annotation_path/ref_based/genemark/A_distichus_cdna_aligned.fnn | sed '/^[[:space:]]*$/d' | awk '/^>/ {printf("\n%s\n" $0);next; } { printf("%s" $0);}  END {printf("\n");}' > $annotation_path/ref_based/hybrid/A_distichus_cdna_aligned.fa

# Get those transcripts that have annotation and are in sma3s
awk 'BEGIN {FS = OFS = "\t"} FNR==NR {h[$1] = $1; next} ($1 in h == 0) {print $1; next}' $annotation_path/ref_based/genemark/A_distichus_cdna_aligned_orf.tab $annotation_path/sma3s/10840_assembly.ORP_uniref90_go_goslim_orf.tsv | grep -A1 -wFf - $annotation_path/sma3s/10840_assembly.ORP.sma3s.gene.fasta | sed '/--/d' > $annotation_path/ref_based/hybrid/A_distichus_sma3s_orf.fa

# Then I will concatenate the assemblies
cat $annotation_path/ref_based/hybrid/A_distichus_sma3s_orf.fa $annotation_path/ref_based/hybrid/A_distichus_cdna_aligned.fa > $annotation_path/ref_based/hybrid/A_distichus_hybrid.fa
```

## Merging Transcripts with CD-HIT

By now you have a fasta file with a few thousand transcripts. Given the way we approached things, it could be that some of the transcripts that we obtained when looking at the sma3s annotation could be very similar to those in the transcripts that we annotated based on the alignment to the *A. carolinensis* transcriptome. One way to deal with this is to run a program that cluster similar reads together. There are a few such programs out there, with the most widely used being [CD-HIT](https://github.com/weizhongli/cdhit). I tried a few different programs, but at the end of the day I liked CD-HIT most. One of the key things when running this program, and most other programs honestly, is to play with the program's parameters. In my case, I tried a few different clustering percentages, and the one that made the most sense to me was a clustering of 0.8. Basically, I didn't see much clustering around 0.95 or 0.9, and I noticed a big jump in clustering once I went lower than 0.8. This suggested to me that maybe transcripts that were too different were being clustered together once I became too lenient with clustering, so that's why I ended up sticking with 0.8.

```shell
# And run through CD-HIT
cd-hit-est -i $annotation_path/ref_based/hybrid/A_distichus_hybrid.fa -o $annotation_path/ref_based/hybrid/A_distichus_hybrid_clust.fa -c 0.8 -M 800 -T 24

mv $annotation_path/ref_based/hybrid/A_distichus_hybrid_clust.fa ${assembly_path}/hybrid/A_distichus_hyb.fa
```

## QC'ing the Transcriptome

Theoretically now you have a set of annotated transcripts which represent well the transcriptome that you are interested in. The next thing to do is to do a few QCs to see what you have in your hands. The hope here is that the set of transcripts you have at the end of this process represent well the transcriptome of the tissue you're interested in. As I am making a transcriptome that is based in a single organ, I don't expect to have assembled all of the transcripts of *A. distichus*. However, I do hope to have been able to have assembled a transcriptome that does encompass a large proportion of the known transcripts.

As we did for the 'raw' transcriptome, let's run a this annotated skin transcriptome through QC.

```shell
cd $assembly_path/qc

busco --in ${assembly_path}/hybrid/A_distichus_hyb.fa \
-o busco_10840_orp_carol_full -l $assembly_path/qc/busco_downloads/lineages/vertebrata_odb10 -m transcriptome -c 4

# I will also run kallisto with the reads used to make the transcriptome.

assembly_path=/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/ref_based
dewlap_path=/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color

# Build kallisto.ref index (program path in bashrc)
mkdir ${assembly_path}/hybrid/kallisto
kallisto index -i ${assembly_path}/hybrid/kallisto/10840.ref.ORP.idx \
${assembly_path}/hybrid/A_distichus_hyb.fa

# And run kallisto
kallisto quant -i ${assembly_path}/qc/kallisto/10840.ref.ORP.idx \
-o ${assembly_path}/qc/kallisto/kallisto.ref_10840_b.10840.orp.ref -b 1000 --bias --rf-stranded -t 12 \
<(zcat ${dewlap_path}/full_filter/40_b_S11_R1_clean_trim_p5.cor.fq.gz) \
<(zcat ${dewlap_path}/full_filter/40_b_S11_R2_clean_trim_p5.cor.fq.gz)
```

Now I will make some files that will help me link gene name to the names of transcripts and genes following the ENSEMBL format

```shell
# I will also make a file that links each transcript to its respective gene
# I am downloading from Ensembl using BioMart all A. distichus genes and their respective transcripts (A_dist_T2G.tab).

# First I will make a transcript to top ENSACT hit
awk '{ OFS = "\t"} {print $1 $2}' $assembly_path/A_distichus_cdna_top.tab | sed 's/\.[0-9]$//' > $assembly_path/A_distichus_tx2ENSACT.tab

# Then I will join it to the ENSACAG to ENSACAT file
join -1 2 -2 3 <(sort -k2 $assembly_path/A_distichus_tx2ENSACT.tab) <(sort -k3 $assembly_path/A_dist_T2G.tab) | awk 'BEGIN {OFS = "\t"} {print $2 $3}' > $assembly_path/A_dist_tx2_A_carol_ENSACAG.tab

# And lastly a transcript to sma3s gene file which I will make lowercase to avoid mixing
grep '>' $assembly_path/hybrid/A_distichus_sma3s.fa | sed 's/>//' | grep -wFf - $dewlap_path/annotation/sma3s/10840_assembly.ORP_uniref90_go_goslim.tsv | awk 'BEGIN {FS = OFS = "\t"} { print $1 tolower($2)}' > $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab

# There are a few sma3s genes that do not have an actual gene name so I will use
# It's description instead
awk '{if ($2 == "") print $1}' $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab | grep -wFf -  $dewlap_path/annotation/sma3s/10840_assembly.ORP_uniref90_go_goslim.tsv | awk '{FS = OFS = "\t"} {print $1 $3}' > $assembly_path/A_dist_tx2_A_carol_gene_sma3s_long.tab

# I will delete those without a gene name and add their description'
awk 'BEGIN {OFS = FS = "\t" } {if ($2 != "") print $1 $2}' $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab > temp && mv temp $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab
cat $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab $assembly_path/A_dist_tx2_A_carol_gene_sma3s_long.tab > temp && mv temp $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab

# And lastly let's get a full tx2gene file
cat $assembly_path/A_dist_tx2_A_carol_ENSACAG.tab $assembly_path/A_dist_tx2_A_carol_gene_sma3s.tab > $assembly_path/A_dist_tx2_A_carol.tab
```