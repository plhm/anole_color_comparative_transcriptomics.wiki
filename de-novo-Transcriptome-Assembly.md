# _de novo_ Transcriptome Assembly

Long story short, I decided to use the [Oyster River Protocol](https://github.com/macmanes-lab/Oyster_River_Protocol) by MacManes. It works well, and I like the principles behind it. You can find the pub for it [here](https://peerj.com/articles/5428/). What I like about the ORP is that it assembles the transcriptome with two different software and, very broadly speaking, it looks for similarities between these assemblies. I'd highly suggest that you check it out if you're interested in assembling a transcriptome. Nevertheless, keep in mind that maybe for you different approaches can work better.

So, when I ran ORP I did it through [Docker](https://docs.docker.com/engine/), which I find to be awesome. It just makes the whole process of running the program way easier. Now, I have to admit that because I ran the application through the cluster, there were some minor hiccups along the way, but I was able to figure it out. I actually had to use 'singularity' to run it, and here's how my code looked like:

```shell
# Set path for reads.

# folder_path=/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color
#
# orp_path=/home/orp/Oyster_River_Protocol
# $orp_path/oyster.mk STRAND=RF \
# TPM_FILT=1 \
# MEM=503 \
# CPU=24 \
# READ1=$folder_path/10840_R1.fa \
# READ2=$folder_path/10840_R2.fa \
# RUNOUT=10840_fa

image_path=/panfs/pfs.local/work/glor/p470d241/Programs/orp
shell_path=/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/orp_assembly

singularity exec $image_path/orp-2.2.6.simg $shell_path/orp-script-10840.sh
```

What you are seeing as 'orp-script-10840.sh' is the shell script that I submitted, and which I listed in the sequence of lines above with pound signs.
Notice that I chose to assemble my transcriptome by picking a single specimen, for which I had the three tissue colors that I was interested in, and for which all of the RIN scores for the extracted RNA were great. In this way, I would avoid adding extra heterozigosity from sampling many other specimens, and I would still get all of the transcripts that I could be interested in (as I am interested in different in expression of genes responsible for color).

Another thing is that you may need quite a lot of RAM to run this, so make sure that you are using a node that can handle it.