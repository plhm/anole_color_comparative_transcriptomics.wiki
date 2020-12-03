# [BUSCO!](https://busco.ezlab.org/)

Okay, so even if you're not used to reading a lot of papers on Transcriptome or Genome assembly, those that you have read probably had a BUSCO score associated with it. What BUSCO gives us is a pretty neat stat on the completeness of your assembly. Go check their website for more info, but in a nutshell what you're doing with BUSCO is asking: how complete is my transcriptome/genome? You do this by aligning your transcripts or candidate genes (in case you're using a genome) to a database of single copy orthologs. The BUSCO developers have assembled different databases across distinct taxonomic levels. In my case, I used the vertebrate database because, well, lizards are verts.

What most people are interested in when they run BUSCO is the table that the program produces. This table tells you what proportion of the Single Copy Ortholog database your transcripts or genes covered, how many of these orthologs are complete (you can just assemble a fraction of a gene if, for example, you only assembled one of the many possible isoforms for it), and how many of your transcripts or candidate genes are duplicated (your assembler might assemble kind of the same thing twice potentially due to heterozigosity, among other things). Ideally, you want want to cover 100% of this database without duplication, but nothing is perfect. In my case, for example, since I assembled a transcriptome from the skin, I didn't expect to get 100% of the BUSCO database because some of these Single Copy Orthologs might be lowly expressed in the skin, which would lead me to 'miss' them. If you're assembling a full transcriptome, sampling all kinds of different tissues, then you're most likely looking for an as high as possible percentage of Single Copy Ortholog representation in your assembly.

Enough talking, here's the code:
```shell
# I installed Busco and its dependencies using conda. Thus, load the busco
# environment.

module load anaconda/4.7
conda activate busco

gunzip -c ${assembly_path}/10840_assembly.ORP.fasta.gz > ${assembly_path}/orp.fasta

# 'raw' assembly

cd $out_path

# Running busco. Notice that all paths, such as the out path, are determined
# in the config.ini file in the config folder, which is in the busco folder
# in the conda environment.

busco --in ${assembly_path}/orp.fasta \
-o busco_10840_orp_raw \
-l ${busco_path}/vertebrata_odb10 \
-m transcriptome -c 4

```

That's it. That's that simple. Notice here that I had the vertebrate database (vertebratada_odb10) downloaded to a local directory. If you have not ran BUSCO yet, you can just give it a flag and it will download it locally. Heads up that your BUSCO folder can get pretty big, as it will have the database plus all the files that it produces during the alignment process.