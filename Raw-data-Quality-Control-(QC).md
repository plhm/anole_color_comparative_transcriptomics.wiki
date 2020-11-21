# Basic QC

The first we want to do (in any project, really) is to see if ~~we didn't burn hundreds of dollars in sequencing for nothing~~ our data looks good.

In my case, for this project I sampled 14 tissues across 7 specimens. Since I already got the samples de-multiplexed (shout out to the [Genome Sequencing Core of the University of Kansas](https://gsc.ku.edu/)), I'll just jump directly into the quality control (QC) step.

## Raw data QC

First things first, run your favorite QC software on your data. Here I'm using [FastQC](https://github.com/s-andrews/FastQC), 'cause that's what I used when I first ran these analyses. It looks like [fastp](https://github.com/OpenGene/fastp) has been gaining popularity lately (I'm writing this in 2020, assuming humanity made it out of this year), and I'm kind of also making the switch. The point is, if you have something that works for you, stick with it.

Here's how I fastqc for some of my samples (spoiler alert, this is terrible coding - I promise I've gotten better):
``` shell
# First, I will move the  raw reads to scratch

for a in ${raw_read_path}/39* ${raw_read_path}/40*
do cp ${a} ${wd_path}
done

# Then, I will run the QC. I will not run it in a loop to run it in parallel.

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

Where, if you're not use to this, the ${name} bits of code represent objects to which I assigned paths. I didn't add the paths to the code because they shouldn't matter to you.

I also have the habit of giving whichever program I'm using the full path to it. I tend to not add the program paths to my $PATH to keep me on my toes. It just makes it easier for me to know exactly which version of the program I ran.

One more observation here is that the code above was submitted as a job for the cluster I work in. For some reason when I started coding I thought the best thing would be to have a bunch of things running in parallel in a single job. The issue here is that at times I needed to wait for a machine with enough cores to be available to start running my code. I now tend to much prefer submitting w/e I can as separate jobs, so that I can have them running in parallel into 'smaller' computer (i.e. computers in the cluster that have a smaller number of cores and less RAM available).

## MultiQC ftw

Now, one thing that always bothered me was to check every single FastQC file on its own (side note: if you're new to genomics, you should be looking at your FastQC files one at a time, and you should be trying to understand all of the plots it makes). So, to avoid having to go through the html files that FastQC produces one by one, I use [multiqc](https://multiqc.info/). multiqc is dope, and it works in things other than FastQC files too. Check out there website to learn more if you're interested.

Now, here's the multiqc job:
``` shell
# Multiqc only needs to be run in the folder where all the fastqc output files
# were produced.

mkdir ${wd_path}/fastqc_raw_reads
mv ${wd_path}/*fastqc* ${wd_path}/fastqc_raw_reads

source activate ${multiqc_path}

cd ${wd_path}/fastqc_raw_reads
multiqc ./ -o ${wd_path}/multiqc_raw_reads
```

Now, do notice that I do look a bit hypocritical here, since I just told you that I tend to give the full path to my programs. The catch here is that I installed multiqc using conda, thus, once I activate the conda environment in which I installed my multiqc, I know exactly what version of multiqc I am using.

It is beyond the scope of this document explain you how to look at your QC data. Honestly, it'd take a lot of time and there are better sources out there. One that I really, really like is [qcfail](https://sequencing.qcfail.com/). I'd say that 99 out of 100 times I had a QC question, this website had the answer. Turns out we screw up our data in very similar ways, and hopefully someone will have gone through the same situation you have sometime in the past.

## Now, let's clean it! (clean it!)

I performed a bunch of cleaning steps here. Maybe I was overzealous, but honestly I was freaking out about RNA (this was the first project I had done with it), so I wanted to be sure that I had the cleanest data possible to assemble the transcriptome. I mean, at the end of the day: garbage in, garbage out.

### First, the good'n old trimming

There's a bunch of reasons why you might need to process your data a bit. You might still have some adapter contamination, or some low quality reads. W/e the case, be sure to use your favorite software to dump those reads that do not meet your standards. In my case, I used Trimmomatic, but, again, fastp seems to do all the tricks altogether all at once, so it might be worth checking that guy out.

For the trimmomatic run, I submitted one job for each sample. Here's one of them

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

As you can see, I tend to annotate the jobs that I submit with the parameters I used to run the model so that I know what the fork I did when I get back to it. It works for me, maybe it'll work for you too.

### Next, let's get rid of any potential contaminants

First, I used the sweet code from [kblin](https://github.com/kblin/ncbi-genome-download) to download all the genomes I could think of, that could have contaminated the data. I basically picked some of the most mainstream genomes out there, in case something got contaminated during sequencing; plus things I know other researchers had been working on in the institution that I worked at. Ah, and humans too, because, you know... me.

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

I ran this code for all other genomes that I was interested at, and you should do the same in your case.

Also, I was concerned about rRNA. There are a bunch of pages out there explaining why you can have rRNA 'contamination' (not sure if that's the word, since the rRNA should have been there in the first place). [Here's](https://international.neb.com/tools-and-resources/usage-guidelines/avoiding-ribonuclease-contamination) an explanation. Anyhow, even though my [RIN](https://bmcmolbiol.biomedcentral.com/articles/10.1186/1471-2199-7-3) looked good for most samples, I wanted to be as sure as I could be that I'd dump any rRNA contamination that I could have in my samples.

I downloaded the rRNA data as a file called ribokmers.fa. This file was compiled by [Brian Bushnell](https://www.biostars.org/p/159959/) (the developer of bbduk), and is based mainly on sequences from the [Silva](https://www.arb-silva.de/) database.

Welp, now that we have our databases of all things filthy, we can use bbduk to purge out w/e matches to them.

Now, I had a bunch of databases to which I wanted to get my samples matched to sequentially. So I wrote a script that would get the output from a run versus say the human genome, and then matched w/e did not match the human genome to the say fly genome. I did this until I had gone through all the databases I downloaded.

Here's the sample of one of my codes (I kept the 'dirty reads' separate in case I wanted to blast them and see if what I was getting out really was what I thought I was getting out):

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