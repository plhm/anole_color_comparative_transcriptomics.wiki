# Reference free Transcriptome Quality Assessment

A software that I really like for Transcriptome QC is [TransRate](https://github.com/Blahah/transrate). Unfortunately, in my experience, it can be glitchy at times. In my case, I did what many others have done and I used a version of TransRate that is made available with the Oyster River Protocol. The reason for that is that in the TransRate forum, one of the TransRate developers mentioned that MacManes, who developed the ORP, was able to fix one of the glitches with the software. As a consequence, to get the TransRate version that I used, you just need to use the TransRate from the Oyster River Protocol package. Check out the TransRate [pub](https://genome.cshlp.org/content/26/8/1134.full.pdf+html) to see the principals behind it. This is an open access publication (ftw), and the figures in the manuscript really help illustrating what the software is looking at. TransRate can be ran either reference free, or using a reference, to see how complete and contiguous your transcriptome assembly is.

Here's the code that I used to run it without a reference:
```shell
# Running transrate on the annotated assembly

$transrate_path/transrate --assembly ${annotation_path}/10840_assembly.ORP.annotated.dammit.fasta \
--left ${out_path}/10840_R1.fq \
--right ${out_path}/10840_R2.fq \
--threads 24 \
--output ${out_path}/transrate_10840_orp_dammit

```

And since I have the *A. carolinensis* gene annotation available to me, I also ran TransRate using the *A. carolinensis* annotation as a standard for comparison. This annotation was the latest annotation available to me in the [Ensembl](https://uswest.ensembl.org/Anolis_carolinensis/Info/Index) database.

```shell
# Running transrate on the raw assembly

gunzip -c ${assembly_path}/10840_assembly.ORP.fasta.gz > ${out_path}/orp.fasta

$transrate_path/transrate --assembly ${out_path}/orp.fasta --reference $out_path/A_carolinensis_all.faa \
--threads 24 --output ${out_path}/transrate_10840_orp_raw_all

```

Another transcriptomic QC software that I know is being more actively developed than TransRate is [rnaQUAST](http://cab.spbu.ru/software/rnaquast/). Worth checking out if you're starting a transcriptome assembly now.