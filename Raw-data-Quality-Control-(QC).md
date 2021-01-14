# Basic QC

First things first. Let's check if ~~we didn't waste thousands of dollars in sequencing~~ the data we got from the sequencing core looks good.

For the project that this Wiki is based on, I sampled 14 tissues from 7 specimens. This means that I sampled more than one tissue (pieces of skin from different parts of the body) from a handful of specimens. I got my samples [de-multiplexed](https://www.ebi.ac.uk/training/online/glossary/de-multiplex) (shout out to the [Genome Sequencing Core of the University of Kansas](https://gsc.ku.edu/)), thus I will skip the de-multiplexing step and dive straight into the quality control (QC) step.

## Raw data QC

This step is simple. Run your favorite QC software on each of your files. When I worked on this project I used [FastQC](https://github.com/s-andrews/FastQC) for QC'ing. It looks like [fastp](https://github.com/OpenGene/fastp) became popular lately (i.e. 2020s), and many of colleagues are now using fastp. fastp is easy to use and does multiple steps of the QC 'pipeline', including QC and trimming adapters.

Here's the awful FastQC code that I used:

``` shell

# First, I will move the  raw reads to scratch

for a in ${raw_read_path}/39* ${raw_read_path}/40*
do cp ${a} ${wd_path}
done

# Then, I will run the QC. I will not run it in a loop to run it in parallel.
# k stands for kmer length
# t stands for number of threads

${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/39_b_S8_R1_001_cat.fastq.gz &
${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/39_b_S8_R2_001_cat.fastq.gz &

${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/39_o_S6_R1_001_cat.fastq.gz &
${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/39_o_S6_R2_001_cat.fastq.gz &

${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/39_y_S7_R1_001_cat.fastq.gz &
${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/39_y_S7_R2_001_cat.fastq.gz &

${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/40_b_S11_R1_001_cat.fastq.gz &
${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/40_b_S11_R2_001_cat.fastq.gz &

${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/40_o_S9_R1_001_cat.fastq.gz &
${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/40_o_S9_R2_001_cat.fastq.gz &

${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/40_y_S10_R1_001_cat.fastq.gz &
${fastqc_path}/fastqc -k 6 -t 2 ${wd_path}/40_y_S10_R2_001_cat.fastq.gz &

wait
```

If you're not used to bash coding, let me try to help you. The computer interprets the words within dollar signs + curly brackets (${}) as variables. Before running the code that you see above, I assigned a separate full path to each of these variables.

Here's a command that tells the computer to assign a given path to a given variable:
```shell
fastqc_path=/path/to/fastqc
```

If you use these variables instead of paths in your code it will be cleaner and easier to follow. Also, even though the curly brackets are not completely necessary, using them is good practice.

Check again the block of code I used to run FastQC. Notice the '&' at the end of each line, and the 'wait' command at the end of block. This combination of '&'s and 'wait' tells the computer to run each program parallel in a separate CPU. This speeds up the process as the computer does not have to wait for one program to be done to start the next.

More recently, instead of using the '&'s and 'wait' as I did above I now submit each program as a separate job. This way I run programs in the more abundant machines that require less memory. This makes me dodge the 'line' of requests for computers with more computational power, and I finish the job faster.

Two more observations: I tend to stick with full paths, as opposed to [relative paths](https://en.wikipedia.org/wiki/Path_(computing)#Absolute_and_relative_paths); and I tend to not add programs that I will run to my $PATH. Not adding the program path to my $PATH keeps me on my toes, and helps me make sure that I am always using the latest version of the software. Instead of 'permanently' adding a program path to my $PATH, I choose to append the path to my $PATH only for that session.

The code for appending the path to your $PATH would look something like this:

```shell
export PATH=/path/to/FastQC:$PATH
```

Or this:

```shell
export PATH=$PATH:/path/to/FastQC
```

## MultiQC

Every FastQC run produces its own diagnose file that you should check. This can be a pain. You can get around this with [multiqc](https://multiqc.info/). multiqc is awesome. It compiles the information from all your html FastQC files into a single html file. This means that you are not only able to check all your your FastQC outputs at the same time, but that you are also able to compare them to each other. MultiQC, btw, can also be used to summarize outputs from other software. Check it out.

Here's how to run multiqc:
``` shell
# Multiqc only needs to be run in the folder where all the fastqc output files
# were produced.

mkdir ${wd_path}/fastqc_raw_reads
mv ${wd_path}/*fastqc* ${wd_path}/fastqc_raw_reads

source activate ${multiqc_path}

cd ${wd_path}/fastqc_raw_reads
multiqc ./ -o ${wd_path}/multiqc_raw_reads
```
Notice that I don't have a path variable before multiqc. This is because I installed multiqc using [conda](https://docs.conda.io/en/latest/index.html). Once I activate the conda environment in which I installed multiqc the computer will automatically 'look' for multiqc in the proper installation folder. Thus, the usage of a variable is not mandatory.

It is not my aim here to teach you how to check your QC file. There are better sources out there. One website that I really, really, really like is [qcfail](https://sequencing.qcfail.com/). This website teaches you not only what you should expect your QC file to look like, but also what are the problems that may have lead your QC to fail.

## Now, let's clean it!

I've put 'my' reads through a multiple cleaning steps. I performed a more stringent cleaning as I was concerned about RNA degradation and contamination. I wanted to have the cleanest data possible to assemble the transcriptome. At the end of the day: garbage in, garbage out.

### First, the good'n old trimming

Why trim your sequences? For one, you might have some [adapter contamination](https://www.ecseq.com/support/ngs/trimming-adapter-sequences-is-it-necessary), or some low quality reads. Whatever might be the case, be sure to use your favorite software to purge reads that do not meet your standards from your files. I used Trimmomatic. However, as I mentioned before, fastp seems to do both QC and trimming.

When running trimmomatic, you will submit one run per sample. Here's an example:

```shell

# Run trimmomatic for each tissue

java -jar ${trimmomatic_path}/trimmomatic-0.39.jar PE -threads 24 -phred33 \
${fasta_path}/39_b_S8_R1_001_cat.fastq.gz ${fasta_path}/39_b_S8_R2_001_cat.fastq.gz \
${fasta_path}/39_b_S8_R1_001_cat_pair_trim.fastq.gz ${fasta_path}/39_b_S8_R1_001_cat_unpair_trim.fastq.gz \
${fasta_path}/39_b_S8_R2_001_cat_pair_trim.fastq.gz ${fasta_path}/39_b_S8_R2_001_cat_unpair_trim.fastq.gz \
ILLUMINACLIP:${fasta_path}/AdapterSeq.fa:2:30:7:5:true \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:40

# Trimmomatic paramaters
# ILLUMINACLIP:fastaWithAdaptersEtc:seedMismatches:palindromeClipThreshold:palindromeClipThreshold:minAdapterLength:keepBothReads
# LEADING: Cut bases off the start of a read, if below a threshold quality
# TRAILING: Cut bases off the end of a read, if below a threshold quality
# SLIDINGWINDOW:  starts scanning at the 5' end and clips the read once the average quality
# within the window falls below a threshold
# MINLEN: Drop the read if it is below a specified length
```

I tend to populate my scripts with comments that explain what the parameters that I give a command mean. Its a useful 'refresher' if you come back to your code a few months later and want to know exactly what you did.

### Next, let's get rid of contaminants

As a first step, I downloaded from NCBI all putative contaminant genomes using [kblin's](https://github.com/kblin/ncbi-genome-download) code. I picked my contaminants based on where I extracted my sample's RNA and where I performed the RNA library prep.

``` shell
mkdir ${db_path}
cd ${db_path}

# To download the database, we will use a python script which downloads
# bacterial, archeal, viral, fungi and protozoa genomes.

# Install ncbi-genome-download

module load anaconda/4.7
source activate /panfs/pfs.local/work/glor/p470d241/Programs/conda/envs/py27

# conda install -c bioconda ncbi-genome-download

# And run ncbi-genome-download. I am downloading sequences for E.coli,
# A.thaliana, H.sapiens, D.melanogaster, S.cerivisiae, M.musculus, C.elegans,
# D. rerio, as well as reference genomes for virus, and representative
# assemblies for protozoa

ncbi-genome-download bacteria --genus Escherichia --format fasta \
--refseq-category reference --assembly-level complete

```

In addition to outside contamination, I was also concerned about rRNA. There are a few reasons for rRNA contamination to occur. [Here's](https://international.neb.com/tools-and-resources/usage-guidelines/avoiding-ribonuclease-contamination) a brief explanation on the topic. Long story short, rRNA contamination typically happens when you have low quality extractions; PolyA selection doesn't do as well in these extractions, which results on a larger amount of rRNA than mRNA. To play it safe, even though my samples' [RIN](https://bmcmolbiol.biomedcentral.com/articles/10.1186/1471-2199-7-3) looked good, I used a [k-mer](https://en.wikipedia.org/wiki/K-mer) based approach to identify rRNA contaminants.

I downloaded a file with multiple rRNA sequences (ribokmers.fa) compiled by Brian Bushnell, the developer of bbduk), from [here]((https://www.biostars.org/p/159959/)). These are sequences that Brian downloaded from the [Silva](https://www.arb-silva.de/) database for rRNA sequences.

Now that we have our databases of all things we believe might have contaminated our samples, we can use bbduk to find them and throw them out.

The code below sequentially matches my samples to each of the contaminant databases. I ran this code for each of my samples:

```shell

cd ${out_path}

COUNTER=1

bbduk.sh in1=${wd_path}/39_b_S8_R1_001_cat_pair_trim_p5.fastq.gz \
in2=${wd_path}/39_b_S8_R2_001_cat_pair_trim_p5.fastq.gz \
outu1=${out_path}/39_b_S8_clean_out.R1.fastq.gz \
outu2=${out_path}/39_b_S8_clean_out.R2.fastq.gz \
outm1=${out_path}/39_b_S8_contaminant_out.${COUNTER}.R1.fastq.gz outm2=${out_path}/39_b_S8_contaminant_out.${COUNTER}.R2.fastq.gz \
ref=${out_path}/contaminants/ribokmers.fa.gz -Xmx90g k=31 t=12 stats=${out_path}/39_b_S8_${COUNTER}.txt

for a in ${out_path}/contaminants/GCF*
do let COUNTER=COUNTER+1
cp ${out_path}/39_b_S8_clean_out.R1.fastq.gz ${out_path}/39_b_S8_clean_in.R1.fastq.gz
cp ${out_path}/39_b_S8_clean_out.R2.fastq.gz ${out_path}/39_b_S8_clean_in.R2.fastq.gz
bbduk.sh in1=${out_path}/39_b_S8_clean_in.R1.fastq.gz \
in2=${out_path}/39_b_S8_clean_in.R2.fastq.gz \
outu1=${out_path}/39_b_S8_clean_out.R1.fastq.gz \
outu2=${out_path}/39_b_S8_clean_out.R2.fastq.gz \
outm1=${out_path}/39_b_S8_contaminant_out.${COUNTER}.R1.fastq.gz outm2=${out_path}/39_b_S8_contaminant_out.${COUNTER}.R2.fastq.gz \
ref=${a} -Xmx90g k=31 t=12 stats=${out_path}/39_b_S8_${COUNTER}.txt
if [ -f 39_b_S8_${COUNTER}.txt ]
then continue
else break
fi
done

mv ${out_path}/39_b_S8_clean_out.R1.fastq.gz ${out_path}/39_b_S8_R1_clean_trim_p5.fastq.gz
mv ${out_path}/39_b_S8_clean_out.R2.fastq.gz ${out_path}/39_b_S8_R2_clean_trim_p5.fastq.gz

cat ${out_path}/39_b_S8_*.txt > ${out_path}/39_b_S8_stats.txt
rm ${out_path}/39_b_S8_[0-9]*.txt

cat ${out_path}/39_b_S8_contaminant_out.*.R1.fastq.gz > ${out_path}/39_b_S8_contaminant_out.R1.fastq.gz
rm ${out_path}/39_b_S8_contaminant_out.[0-9]*.R1.fastq.gz

cat ${out_path}/39_b_S8_contaminant_out.*.R2.fastq.gz > ${out_path}/39_b_S8_contaminant_out.R2.fastq.gz
rm ${out_path}/39_b_S8_contaminant_out.[0-9]*.R2.fastq.gz

rm ${out_path}/39_b_S8_clean_in.R1.fastq.gz
rm ${out_path}/39_b_S8_clean_in.R2.fastq.gz

```

### Next, RCorrector

I used RCorrector to correct for errors that are typical of Illumina RNA-seq reads. The software can be downloaded from [here](https://github.com/mourisl/Rcorrector), and the publication is [here](https://gigascience.biomedcentral.com/articles/10.1186/s13742-015-0089-y).

Yet again, I ran this for each tissue sample. Here's the code for one of them:

```shell

# Run rcorrector for each tissue

cd ${out_path}

perl ${rcorrector_path}/run_rcorrector.pl -p ${filtered_path}/39_b_S8_R1_clean_trim_p5.fastq.gz \
${filtered_path}/39_b_S8_R2_clean_trim_p5.fastq.gz -k 24 -od ${out_path} -t 24

```

RCorrector was ran in 'perl', and for some reason, perl was a PAIN (and still is) to run in the cluster that I work in.

That's it. I just wanted to share that pain. Let's move on.

### Is this better?

After doing all this filtering, trimming and correcting, I went back and looked at the data again.
I've shown how I did this before, so I won't do this a second time.

What I will say is that I ran fastq screen on the data too. [fastq screen](https://www.bioinformatics.babraham.ac.uk/projects/fastq_screen/) was developed by the Babraham Institute. I use it as a check for contamination. The program downloads a set of pre determined databases and it tells you which proportion of your reads map to them. In my case, I wanted to have cleaned my reads from any possible contaminant that could belong to these databases. So I was hoping for no matches here.

```shell
module load anaconda/4.7
source activate ${fastq_screen_path}

# Then, I will run the QC. I will not run it in a loop to run it in
# Recall that the db can be downloaded from the broad institutes website

cd ${out_path}
# fastq_screen --get_genomes

fastq_screen --conf ${out_path}/FastQ_Screen_Genomes/fastq_screen.conf --threads 2 --outdir ${out_path} ${wd_path}/39_b_S8_R1_clean_trim_p5.cor.fq.gz &
fastq_screen --conf ${out_path}/FastQ_Screen_Genomes/fastq_screen.conf --threads 2 --outdir ${out_path} ${wd_path}/39_b_S8_R2_clean_trim_p5.cor.fq.gz
```

Consider this a sanity check for contamination.

Ah, and, btw, you can use multiqc in the outputs from fastq screen.

If you've got all the way here with some of your reads (hopefully the majority of them, as was my case), we're ready to move on to the next step!