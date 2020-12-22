# [Sequence massive annotator using 3 modules (Sma3s) v2](https://github.com/UPOBioinfo/sma3s)

Let's start our *de novo* annotation with Sma3s. Which, let's be honest, sounds like C3PO's cool cousin. Sma3s is actually a perl program, so, even though I did not run the program, let me say it: I'm sorry. Hopefully your cluster or your computer doesn't hate perl as much as the machines I've used do. Once you have perl installed and all things set up, Sma3s is actually beautifully simple to run.

Here's the command:
```shell
# Running sma3s v2.0
# Database has been downloaded from the sma3s website itself.
# It is Uniref's 90 database.
# Main parameters are as follows:
# -p  pvalue threshold default = 0.1 (both for Blast and enrichment)
# -id1  identity threshold for annotator 1 default = 90
# -id2  identity threshold for annotator 2 ; default = rost formulae (it is changed to 75% or to the user value, if any of id1, id2, cov1, cov2 is modified)
#  -cov1  database sequence coverage for annotator 1 default = 90
# -cov2  database sequence coverage for annotator 2 default = 80

# All files, including the transcriptome, must be in the same folder.

cd $out_path

$sma3s_path/sma3s_v2.pl -i $out_path/10840_assembly.ORP.fasta \
-d $out_path/uniref90.fasta -num_threads 24 -go -goslim -nucl
```

Now, a few heads up here: First, you want all of your files to be in the same folder; second, Sma3s can take a long, long time to finish running. The more 'transcripts' you have, the longer it'll take to finish. I e-mailed sma3s' developer Antonio Pérez Pulido ~crying for help~ asking for guidance on how to make it run faster. You can sma3s go faster by making it multithreaded, but currently only the blast runs can be parallelized. According to Dr. Pulido it is the last step that is the time bottleneck, where the actual annotation takes place. It's pretty memory intensive too, so make sure to run it in a machine with quite a bit of RAM, and that can go on running for a few days.

Once sma3s is done you should have a tsv file with info on your annotated transcripts. All I did after was to keep only those transcripts for which I had annotations, and identify transcripts that were assigned to a given gene, but for which the gene had multiple aliases.

I then checked out the sma3s assembly. Here are some things that I looked at:

```shell
awk 'NR > 1 {print $0}' $annotation_path/sma3s/10840_assembly.ORP_uniref90_genename.tsv | wc -l
# There are 41639 that could be annotated to either a gene or to an ontology by sma3s

awk 'BEGIN { FS = OFS = "\t" } NR > 1 { if ($2 =="") print $1 $3 ; else print $1 $2 }'  $annotation_path/sma3s/10840_assembly.ORP_uniref90_genename.tsv | awk 'BEGIN { FS = OFS = "\t" } {if ($2 =="") ; else print $0}' | sed 's/ /_/g' > $annotation_path/sma3s/sma3s_tx2gene.tab
wc -l $annotation_path/sma3s/sma3s_tx2gene.tab
# Of these 39941 were annotated to genes and the remainder were assigned to gene functions but no specific gene.

awk '{print $2}' $annotation_path/sma3s/sma3s_tx2gene.tab | sort | uniq -c | awk '{ sum += $1 } END { print sum/NR }'
# On average each gene has 1.95597 transcripts assigned to.

# And subset the full assembly to keep only the annotated transcripts.
zcat $annotation_path/sma3s/10840_assembly.ORP.fasta.gz > $annotation_path/sma3s/10840_assembly.ORP.sma3s.fasta
awk '/^>/ {printf("\n%s\n" $0);next; } { printf("%s" $0);}  END {printf("\n");}' < $annotation_path/sma3s/10840_assembly.ORP.sma3s.fasta | awk 'NR > 1 {print $0}' > temp && mv temp  $annotation_path/sma3s/10840_assembly.ORP.sma3s.fasta

for a in `awk '{print $1}' $annotation_path/sma3s/sma3s_tx2gene.tab` ; do
grep -A1 -w $a $annotation_path/sma3s/10840_assembly.ORP.sma3s.fasta ; done > $annotation_path/sma3s/10840_assembly.ORP.sma3s.gene.fasta 

rm $annotation_path/sma3s/10840_assembly.ORP.sma3s.fasta
```