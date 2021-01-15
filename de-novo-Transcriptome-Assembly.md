# _de novo_ Transcriptome Assembly

I decided to use the [Oyster River Protocol](https://github.com/macmanes-lab/Oyster_River_Protocol) by the MacManes lab to assemble my transcriptome. It runs smoothly once you have it installed, and I like the rationale behind it. If you can run the ORP through [Docker](https://www.docker.com/), your life will be made even easier. You can find the pub for ORP [here](https://peerj.com/articles/5428/). The ORP assembles a final transcriptome by cross referencing the results two assembly software. Approaches like that of ORP have been gaining in popularity; I recently read a few manuscripts that I liked which used [EvidentialGene (Evigene) tr2aacds pipeline](http://arthropods.eugenes.org/EvidentialGene/trassembly.html) to merge multiple assemblies into a single nonredundant assembly. The Evigene appears to give the user more flexibility as to which assembly software to use. I'd encourage you to look into one of these assembly 'mergers' for your transcriptome assembly.

As I mentioned above, I ran ORP through [Docker](https://docs.docker.com/engine/), which is a concept that I love. [Here's](https://www.youtube.com/watch?v=JSLpG_spOBM&ab_channel=TheSimpleEngineer) a video that briefly (8 min) explains it. I ran Docker through a program called 'singularity'. Here's the code:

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

What you see as 'orp-script-10840.sh' is the shell script that I submitted to the cluster which have the commands that I commented out above it.

Notice that I chose to assemble my transcriptome based on a single specimen. This specimen had all tissue colors I was interested in and it had the best RIN scores. By sticking with a single specimen my hope was to decrease the overall heterozigosity of reads, which would be way higher if I had pooled reads from all specimens.

Transcriptome assembly is a memory intensive process, so make sure that you have enough RAM to run this.