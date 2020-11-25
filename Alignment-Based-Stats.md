## The 'Trinity' stats

* Heads up #1: Prior to running these stats on the consistency of your samples, you actually need to have quantified the number of reads mapping to each transcript. Check the section on read count estimation before you run these.

* Heads up #2: If you are running these analyses on your ORP output, you will have a per transcript statistic. In my case, I am showing the code to go all the through, and check the E90N50 on the annotated transcriptome.
** In my case, I used both a *de novo* and a reference based annotation, which means that I ended up with gene level estimates of E90N50. If you never 
get to this point, that's still fine, as you can get an E90N50 on a transcript rather than a gene basis.

* Heads up #3: I will assume that your main source of information will be the actual Trinity page for these stats. That said, I just wanted to remind you that the file experimental_design_kallisto.txt is a file that I made myself, and that you will have to do it for your work.

### Consistency in Expression Across Replicates

Two stats from Trinity that I do like from Trinity are their comparison of biological replicates within samples (if you happen to have those), and the comparison of replicates across samples. Now, I have to say that these stats threw me off a bit. In my case, I have three samples from the same tissue (skin) at times collected from the same specimen, from regions with different colors. It turns out that the expression of the majority of the transcripts of the skin are pretty consistent within a specimen, when compared to a different specimen. If you like ANOVAs, all I'm saying that the variation between groups is larger than that within groups, where I'm calling a 'group' the set of tissues that come from an organism.

Therefore, even though when I ran the code for the comparison of biological replicates within samples things made sense:

\* In particular, pigmented regions showed expression profiles that were closer to each other than either regions with non-pigmented regions.

``` shell
# Once I've obtained count estimates for kallisto, I can check for consistencies
# across biological replicates. The only thing you'll need to produce, in addition
# to the counts.matrix file that was produced during the kallisto run, is
# a samples.txt file that is tab separated. Use the experimental design text file
# as a template, since naming must be consistent.

cd ${assembly_path}/drap_trinity_QC/BioRep

# Load R

module load R/3.5

# Be sure to use Rscript -e to install all the necessary packages
# First, run PtR to compare the biological replicates. These should be fairly consistent
# across.

${trinity_path}/Analysis/DifferentialExpression/PtR \
--matrix ${assembly_path}/trinity_full_p5_cor/kallisto_matrix.gene.counts.matrix \
--samples ${assembly_path}/experimental_design_kallisto.txt --log2 \
--min_rowSums 10 \
--compare_replicates
```

When I compared replicates **across** specimens, then tissues from the same specimen (when not accounting for specimen id. as a co-factor) resulted in biological replicates from the same specimens being closer together regardless of their color:

``` shell
# Next, compare across all samples

${trinity_path}/Analysis/DifferentialExpression/PtR \
--matrix ${assembly_path}/trinity_full_p5_cor/kallisto_matrix.gene.counts.matrix \
--samples ${assembly_path}/experimental_design_kallisto.txt --log2 \
--min_rowSums 10 \
--CPM --sample_cor_matrix
```

Obviously, being a graduate student, the first thing I thought when I saw this was: I screwed everything up. But, spoiler alert, it turned out that this was not true. Later on I will show that, yes, most of the variation when we are comparing regions of the same tissue across specimens (all things being equal - e.g. no disease) can be accounted for differences in expression between the organisms themselves. However, once we account for that between specimen variation, the differences in expression between tissue regions (in my case, regions of the skin with different colors) sort themselves in their own groups nicely.

### The [E90N50](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Transcriptome-Contig-Nx-and-ExN50-stats) Stats

My actual favorite statistic from Trinity is their E90N50 stat. Now, the first thing to get this, is to know the [N50](https://en.wikipedia.org/wiki/N50,_L50,_and_related_statistics#:~:text=Given%20a%20set%20of%20contigs,of%20the%20total%20genome%20length.&text=N50%20can%20be%20described%20as,or%20larger%20than%20this%20value.) stat. If you don't know what it is, go read it. The E90N50 is computed like the N50 stat "but limited to the top most highly expressed genes that represent 90% of the total normalized expression data. The gene expression is take as the sum of the transcript isoform expression and the gene length is computed as the expression-weighted mean of isoform lengths." Since the numbers 90 and 50 are as arbitrary as any other number, you can do the E73N57 stat if you want too. You're a free spirit. Do what you want.

There's a bunch of steps to this, but hopefully my script is well annotated enough:

```shell
# Prior to obtaining an E90N50 statistic, I'll simply get the N50 from the data using
# stats.sh from bbseq tools

mkdir ${out_path}/N50_E90N50_ref_08
cd ${out_path}/N50_E90N50_ref_08

# annotated assembly
stats.sh  ${annotation_path}/hybrid/A_distichus_hyb_clust_08.fa > ${out_path}/N50_E90N50_ref_08/N50_10840_bb_orp_ref_08.txt
${trinity_path}/TrinityStats.pl  ${annotation_path}/hybrid/A_distichus_hyb_clust_08.fa > ${out_path}/N50_E90N50_ref_08/N50_10840_ts_orp_ref_08.txt

# To obtain the E90N50 statistic I need to obtain an estimate of transcript
# abundance. I will do so using salmon in a separate run

# Notice that ORP, differently from TRINITY does not produce clusters of transcripts per gene
# However, I can use the tx2gene information I obtained from the annotation.

# Next, I will obtain a matrix of estimated and normalized counts.
# This perl function requires R to be installed. Install it locally and
# install required libraries.

# Notice that trinity requires a gene to transcript instead of transcript to gene map. So we need
# to switch columns for tx2gene
awk 'NR > 1 {print $2"\t"$1}' $annotation_path/A_dist_tx2_A_carol_08.tab > ${out_path}/N50_E90N50_ref_08/gene2tx.txt

# Also, we can use all samples that have had reads aligned to them, so we just need to provide a file with the paths
for a in $expression_path/*clean ; do
echo $a/quant.sf
done > ${out_path}/N50_E90N50_ref_08/quant_paths.txt

# Let's make a folder for the output
mkdir ${out_path}/N50_E90N50_ref_08/normalized_counts

module load R/3.6

${trinity_path}/abundance_estimates_to_matrix.pl --est_method salmon \
--gene_trans_map ${out_path}/N50_E90N50_ref_08/gene2tx.txt \
--out_prefix ${out_path}/N50_E90N50_ref_08/normalized_counts/salmon_matrix_10840_orp_ref_08 \
--name_sample_by_basedir --quant_files ${out_path}/N50_E90N50_ref_08/quant_paths.txt

# The trinity pipeline also allows the user to calculate the number of transcripts expressed
# abouve a minimum TPM expression threshold.
${trinity_path}/misc/count_matrix_features_given_MIN_TPM_threshold.pl \
${out_path}/N50_E90N50_ref_08/normalized_counts/salmon_matrix_10840_orp_ref_08.gene.TPM.not_cross_norm \
| tee ${out_path}/N50_E90N50_ref_08/normalized_counts/salmon_matrix_10840_orp_ref_08.gene.TPM.not_cross_norm.counts_by_min_TPM

# Finally, we can obtain the E90N50 stat with the following function for transcripts

${trinity_path}/misc/contig_ExN50_statistic.pl \
${out_path}/N50_E90N50_ref_08/normalized_counts/salmon_matrix_10840_orp_ref_08.isoform.counts.matrix \
${annotation_path}/hybrid/A_distichus_hyb_clust_08.fa \
| tee ${out_path}/N50_E90N50_ref_08/ExN50.salmon.isoform.stats

# And plot as a pdf.

${trinity_path}/misc/plot_ExN50_statistic.Rscript \
${out_path}/N50_E90N50_ref_08/ExN50.salmon.isoform.stats
```

A sweet suggestion from the Trinity developers is that you can subsample your reads and run the E90N50 statistic to see if you have saturated your full-length reconstructed transcripts.

Regarding using E90N50 on a per transcript basis, the Trinity developers warn that: 'there are some lowly expressed transcripts that can end up with small expression values among genes where other long isoforms are assigned most of the reads and have high expression levels. Such cases can bias a transcript-based ExN50 statistic.'

## Blast and see what sticks

Another approach that is based on mapping reads to your transcriptome or aligning your transcriptome to a assembled reference genome. This approach will make more sense for those who either work with something for which a genome is available, or those who are working with something which has a closely related species for which a genome was assembled. My case is the latter. There is a pretty well assembled [*Anolis carolinensis*](https://uswest.ensembl.org/Anolis_carolinensis/Info/Index) genome, which I will use as a reference here. You could implement this approach by aligning your transcripts to proteins from a reference database too, like SwissProt.

This particular QC verifies how many of your assembled transcripts are full-length transcripts. The fact that this stats exist, means that not all of your transcripts might be fully assembled. The reasons for this are manifold, and are associated with the quality of the mRNA you used for the assembly, the level of heterozigosity of your organism, etc.,etc.,etc..

```shell
mkdir -p ${out_path}/blastn_08
cd ${out_path}/blastn_08

# I will use the annotated transcriptome from A. carolinensis to check for 08-length transcripts
# zcat ${cdna_path}/Anolis_carolinensis.AnoCar2.0.cdna.all.fa.gz > ${annotation_path}/A_carolinensis_cdna.fa

# Prior to run blastn, you should have made a database using the following
# command:
makeblastdb -in ${annotation_path}/A_carolinensis_cdna.fa \
-dbtype nucl -out ${out_path}/blastn_08/A_carolinensis_cdna

# Running blastn

blastn -query ${annotation_path}/hybrid/A_distichus_hyb_clust_08.fa \
-db ${out_path}/blastn_08/A_carolinensis_cdna \
-out ${out_path}/blastn_08/blastn_10840.ORP.ref.outfmt6 \
-evalue 1e-20 -num_threads 24 -max_target_seqs 1 -outfmt 6

# Getting the summary stats with the trinity function. In particular, the best
# hit coverage.

trinity_path=/panfs/pfs.local/work/glor/p470d241/Programs/trinityrnaseq-v2.9.0/util

${trinity_path}/analyze_blastPlus_topHit_coverage.pl \
${out_path}/blastn_08/blastn_10840.ORP.ref.outfmt6 \
${annotation_path}/hybrid/A_distichus_hyb_clust_08.fa \
${annotation_path}/A_carolinensis_cdna.fa \
> ${out_path}/blastn_08/percent_length_coverage.txt

# We can also group the blast hits (when a single transcript matches multiple
# disjunct parts of a protein), and obtain the best hit coverage for these
# grouped hits.

${trinity_path}/misc/blast_outfmt6_group_segments.pl \
${out_path}/blastn_08/blastn_10840.ORP.ref.outfmt6 \
${annotation_path}/hybrid/A_distichus_hyb_clust_08.fa \
${annotation_path}/A_carolinensis_cdna.fa \
> ${out_path}/blastn_08/blastn_10840.ORP.outfmt6.ref.grouped

# And compute the percent coverage by length histogram.

${trinity_path}/misc/blast_outfmt6_group_segments.tophit_coverage.pl \
${out_path}/blastn_08/blastn_10840.ORP.outfmt6.ref.grouped \
> ${out_path}/blastn_08/blastn.outfmt6.ref.grouped.hist

```
Like the previous stats (E90N50), this approach requires quite a few steps: blasting against the reference, obtain best hit coverage for grouped hits, and obtain a percentage coverage histogram.

Here, the more complete your assembly, the best. You can also use this statistic to obtain a rarefaction curve, like the [Trinity folk suggest](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Counting-Full-Length-Trinity-Transcripts). I find this to be interesting, as it gives you an idea of whether or not you sequenced your sample deeply enough.