# Basic QC

The first we want to do (in any project, really), is to see if ~~we didn't burn hundreds of dollars in sequencing for nothing~~ our data looks good.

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

## Now, let's trim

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

I tend to annotate the jobs that I submit with the parameters I used to run the model so that I know what the fork I did when I get back to it.