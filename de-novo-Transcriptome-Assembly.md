# Garbage In, Garbage Out

In this wiki page I'll tell you how I did the _de novo_ transcriptome assembly for the skin of _Anolis distichus favillarum_, the species I work with. Now, I must tell you that I tried **many** different assemblers and combinations until I got to my preferred approach. Assembling transcriptomes is not a one size fits all approach. The assembly process will depend on the organism you are working with, its genome size, heterozigosity, whether or not a genome is available in the first place, if there's a genome or transcriptome of a closely related species that you could use, etc. etc. etc.. All of this is to say: my final approach is the best I got relative to all of the other approaches I tried. In particular, I decided to _de novo_ assemble the transcriptome of the species I was interested in because I was dropping too many reads when I tried mapping my data to the available _Anolis carolinensis_ transcriptome. I guess that the easiest thing would have been to just accept that as a reality and use a transcriptome that was already done, but hopefully you'll see that assembling the transcriptome _de novo_ payed off for me (and maybe it would for you too).

Here's something that I consider to be key: I expect that you have cleaned your data up to this point. There are some things that you don't need to do (like running RCorrector) if you are about to use ORP (which I describe below) because the program does that for you. But I expect that you have checked the quality of your reads, and that you've removed any contaminants you might have. Garbage in, garbage out.

## _de novo_ Transcriptome Assembly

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

## Post assembly QC