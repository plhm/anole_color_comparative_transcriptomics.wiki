# How To Align Reads to a Reference and Estimate Their Counts?
It turns out that aligning mRNA reads to a reference transcriptome isn't exactly the same as aligning DNA reads to a genome. The reasons for this are manifold, but issues include: the alignment of reads to multiple genes or isoforms (particularly in *de novo* transcriptome assemblies), the large variation in the number of reads within a sample for any given gene or isoform, the effect of read length in mapping, fragment GC-content bias, and the position of the read in the cDNA fragment that originated it (recall that when making an mRNA library prep you convert your mRNA into cDNA, and it is this cDNA that goes through the sequencing process). There are a few widely used aligners, and the aligner you will use will vary whether you are aligning reads to a genome or a transcriptome. Keep in mind that I aligned reads to a transcriptome, and thus I won't spend any time really talking about aligning reads to an annotated genome, even though there are some pretty good software out there for this, like [STAR](https://github.com/alexdobin/STAR).

I implemented two methods of read alignment across three approaches for my analyses. The two 'alignment' methods include a more traditional 'full' alignment approach, which I implemented through bowtie2 within RSEM (more on this below), and a 'pseudo' and a 'quasi' alignment approach, that I implemented with kallisto and salmon, respectively (also more below). [Here's](https://tinyheero.github.io/2015/09/02/pseudoalignments-kallisto.html) a blog post that does a good job explaining what the pseudo alignment process is. This won't be straightforward to understand if you're not used with some computational 'tricks' like hash tables, and some commonly used approaches for assembling genomes, like de Brujin graphs.

## A More 'Traditional' Approach

The first alignment approach that I used was the good and old [bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/). This will be a familiar method to you if you have joined the RNAseq world from a DNAseq world, as bowtie2 is very popular with DNA data. Now, why am I using bowtie2 to align RNAseq reads? Shouldn't I be using something specifically geared towards RNA data? The answer in part is yes, but it might not be strictly necessary given that I am aligning the mRNA reads **to the transcriptome and not the genome**. This is key, as the reads were sequenced from the transcripts, which should have been assembled as contiguous units in our transcriptome. This would not be true in the genome, as the transcripts are often the product of splicing, and could thus be 'split' into multiple smaller pieces separated by introns that could be at times thousands of kilobytes long. I ran bowtie2 from within [RSEM](https://github.com/deweylab/RSEM) which is a widely used software to estimate read counts from RNAseq data. As a reminder, there are many things that could bias the number of read counts that we obtain for RNAseq data, what RSEM and other read count estimate programs attempts to do is to statistically account for these biases. Here's the manuscript from [RSEM](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-12-323) which is open access.

Here's the code I used to run bowtie2 + RSEM. Notice that prior to running RSEM you make an index, and that then you run RSEM separately for each sample.

First, building the index:

```shell
# Path set with bashrc

module load anaconda/4.7

# I will build a reference from the transcriptome.
# rsem is already in the path. I am also building bowtie2 indices for the data
# as I will map the sequences to the transcriptome.

mkdir $out_path
cd ${out_path}

rsem-prepare-reference ${assembly_path}/annotation/ref_based/hybrid/A_distichus_hybrid.fa  $out_path/10840.ref.orp.annotated \
--bowtie2 --num-threads 12
```

Then, running RSEM:

```shell
# Set file paths

fq_path=/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/full_filter

fq_R1=${fq_path}/40_b_S11_R1_clean_trim_p5.cor.fq.gz
fq_R2=${fq_path}/40_b_S11_R2_clean_trim_p5.cor.fq.gz

# Herein I aim to quantify transcripts using RSEM.ref.

# First, I will build a reference from the transcriptome.
# rsem is already in the path. I am also building star indices for the data

cd ${out_path}

# To calculate the expression values, I will use the rsem-calculate-expression
# function.

rsem-calculate-expression --paired-end ${fq_R1} ${fq_R2} 10840.ref.orp.annotated 10840_b.10840.ref.orp.annotated \
--strandedness reverse --num-threads 12 --bowtie2 --calc-ci \
 --sort-bam-memory-per-thread 3G --time --calc-pme
```

Please don't assume that the parameters that I used will work for you. This will depend on the computational capacities of the machine that you are using.

RSEM will produce a bunch of files as outputs. They are fairly useful and you should spend some time looking at a few of them. I need to warn you that if you have many samples, this will be a few gigs in size, so make sure to make room for the outputs before you run the program.

## Pseudo/Quasi-Alignment and Read Count Estimation

The other two software I used implement both the alignment and the estimation software in an all-in-one fashion. [kallisto](https://pachterlab.github.io/kallisto/about) implements a pseudo-alignment approach, and [salmon](https://salmon.readthedocs.io/en/latest/salmon.html) implements a quasi-alignment approach. It is beyond my power to tell you which one is better and how they differ, but I can tell you that the rationale between both of these approaches is very similar. They are both very fast, to the point that they allow the user to bootstrap their count estimates, which proves to be useful down the road. At least on paper salmon is the approach that attempts to account for the most possible biases that could originate from RNAseq data.

Once again, like for the RSEM+bowtie2 bundle, you first make an index, and then you run salmon or kallisto to align and estimate read counts for each of your samples separately.

kallisto index:

``` shell
# Build kallisto.ref index (program path in bashrc)
mkdir ${assembly_path}/expression/kallisto.ref
kallisto index -i ${assembly_path}/expression/kallisto.ref/10840.ref.ORP.ref.idx \
${assembly_path}/annotation/ref_based/hybrid/A_distichus_hybrid.fa
```

kallisto run on a sample:

```shell
# Quantify

kallisto quant -i ${assembly_path}/expression/kallisto.ref/10840.ref.ORP.ref.idx \
-o ${assembly_path}/expression/kallisto.ref/kallisto.ref_10840_b.10840.orp.ref -b 1000 --bias --rf-stranded -t 12 \
<(zcat ${assembly_path}/full_filter/40_b_S11_R1_clean_trim_p5.cor.fq.gz) \
<(zcat ${assembly_path}/full_filter/40_b_S11_R2_clean_trim_p5.cor.fq.gz)
```

salmon index:

```shell
# I will build a reference from the transcriptome.

mkdir ${out_path}
cd ${out_path}

# To build a reference, we use the index function within salmon

${salmon_path}/salmon index --transcripts ${annotation_path}/A_distichus_hybrid.fa  \
-i ${out_path}/10840.orp.ref.salmon.index  --threads 12
```

salmon run on a sample:
```shell
salmon quant -i ${out_path}/10840.orp.ref.salmon.index -l ISR -1 ${fq_R1} -2 ${fq_R2} \
--validateMappings --seqBias --gcBias -o ${out_path}/10840_b.10840.orp.ref --threads 12
```

 In my experience, after running kallisto, salmon, and RSEM, I found out that the estimated read counts from my data were highly correlated (> 0.9). Because of that I actually chose to keep data from only salmon and kallisto for my downstream analyses. I originally thought of using only salmon for all analyses, but since kallisto dovetails so easily into sleuth (the differential expression software from the Pachter lab - more on that on a separate page in this wiki), I decided to keep kallisto and sleuth together.