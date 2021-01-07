# KEGG Pathway Enrichment

When you run a competitive or a self-contained test of enrichment you use gene sets that you arbitrarily determined. I hope that when you ran your analyses you had a feasible reason why you picked a gene set. In my case, for example, for example, I picked pathways that were associated with the synthesis of molecules that are used as pigments by vertebrates.

Is there any other type of enrichment analysis you could do?

As a way to try to find light amidst the fog of differentially expressed genes you found, you could test if your differentially expressed genes contain a disproportional representation any of many well annotated pathways. This is what is called and over-representation analysis. Why? Because you are looking for an over-representation of your differentially expressed genes in a pathway. The clusterProfiler [vignette](http://yulab-smu.top/clusterProfiler-book/chapter1.html) does a good job briefly introducing all these different kinds of enrichment analyses. Check it out.

Here, I chose to focus on the [KEGG pathway database](https://www.genome.jp/kegg/pathway.html). This is a widely used source of annotated pathways across all realms of life. Obviously, pathways from model organisms and things that humans care more about (like food) are better annotated, but such is life. There are a bunch of papers out there talking about what KEGG is, how the pathways are assembled and maintained, etc. Check them out. If you don't want to use KEGG, or if you want to look at more than one set of annotated pathways, another good option out there is the Gene Ontology database, which you can access through [PANTHER](http://pantherdb.org/). I actually ran both PANTHER and KEGG and results were fairly consistent. It just so happened that the KEGG database had better annotations of the pathways that I am interested in, so I stuck with it. Again, there are many manuscripts out there telling you what the Gene Ontology database is, how it's maintained, how PANTHER works, yada yada. Check it out.

Now that you've decided which database (or databases) you want to use, the first thing you need to do is align the transcripts from your transcriptome to the database. The steps to do this with KEGG and PANTHER are slightly different, but the principle is the same. Below I present what I've done with KEGG.

To align your transcripts (notice here that I am saying transcripts, and not reads) to sequences in the KEGG database you will use a tool in the KEGG website called ['blastKOALA'](https://www.kegg.jp/blastkoala/). The first thing you need to do is to fetch from your transcriptome the amino-acid sequence for each of the transcripts in your assembly. Next, you split your file with the amino acid sequences for differentially expressed genes into sizes that blastKOALA can handle (there is a limit in the number of entries you can run at a time). Lastly, you submit a job and download it when its done. What you get out of this process is a list with those genes in your assembly that could be aligned to the KEGG database. Obviously, the closer your organism is to those organisms that were used in curating the KOALA database, the more sequences you will succesfully align.

Notice that in my case I used the amino acid sequences that I got from running GeneMarkS-T on my transcriptome. All I did prior to running blastKOALA was to, in bash, split up my original amino acid in smaller sizes. Many commands out there for this. The 'split' function usually does the trick.

I used clusterProfiler to run the over-representation analysis. Right before running clusterProfiler I made a file which links each transcript in my assembly to a unique identifier from the KEGG database. Here is the code. All its doing is matching the genes that I found to be differentially expressed to the identification numbers from the KOALA database that I got after running blastKOALA.

```bash
for full in inter intra ; do

for comparison in belly_yellow belly_orange orange_yellow ; do

if [ -f $de_path/fisher_${full}_${comparison}_sig_lfc.csv ] ; then

base=$(basename $de_path/fisher_${full}_${comparison}_sig_lfc.csv)
echo ${base%.csv}_tx2kegg.tab
awk 'NR > 1 {print $1}' $de_path/fisher_${full}_${comparison}_sig.csv | sed 's/"//g' | grep -wFf -  $annotation_path/A_dist_tx2_A_carol_08.tab | awk '{print $1}' | grep -wFf - $kegg_path/A_distichus_hyb_clust_08.filt.txt | awk '$2 ~ /K/' > $kegg_path/${base%.csv}_tx2kegg.tab ; fi

done ; done
```

Now, we run the over-representation analysis using clusterProfiler.

```R
setwd(wd)

# Load libraries
library("tximport")
library("metaseqR")
library("dplyr")
library("plyr")
library("clusterProfiler")
library("rvest")
library("stringr")
library("tidyr")
library("pathview")

# To run enrichKEGG I need to convert the kegg ontology numbers I have to kegg gene ids.
# To do so, I will download the anolis carolinensis genes from KEGG
kegg_url<-"https://www.genome.jp/dbget-bin/get_linkdb?-t+genes+gn:T01608"

# Below is a neat way of piping where I'm telling the read_html function to use the path
# in kegg_url to open up the webpage, and then I'm telling the html_nodes function to
# focus on a specific region of the page that I found by going to the webpage, inspecting
# it (right click) and identifying which part of the webpage held the information I wanted
kegg_genes<-kegg_url %>% read_html() %>% html_nodes(xpath='/html/body/pre') 

# Next, I transform the html format to a text format, split the strings according to '\n'
# making list with each element being a line, ditching the second line (which is a bunch
# of dashes, making it a data.frame
kegg_df<-data.frame(str_split(html_text(kegg_genes),pattern ="\n")[[1]][c(-1,-2)])
kegg_df<-separate(kegg_df,col = 1, into = c("ID", "KO"), sep = '\\s+')

sig_files<-list.files()[list.files() %>% grepl("sig_lfc_tx2kegg.tab",.)]

for (a in sig_files){
	# I will then obtain the KO numbers for the genes I'm interested in
	print(a)
	out_name<-a %>% gsub(".tab","_ora.txt",.)
	sig.gmt<-read.table(a, sep = "\t", fill = TRUE)
	sig.genes<-sig.gmt$V2 %>% sort() %>% unique() %>% as.character()

	# Subset the dataset to keep only the acs gene numbers
	entrez_kegg<-kegg_df[kegg_df$KO %in% sig.genes,1] %>% gsub("acs:","",.)

	write.table(enrichKEGG(gene = entrez_kegg, organism = "acs", keyType = "kegg", pvalueCutoff = 0.05, pAdjustMethod = "BH"), file = out_name)
}

# I will also use log fold change data from the genes to visualize the potential effects
# of these genes in the pathways.
# To do so, I will need to merge KEGG ids and the sma3s gene names using transcript names
# as a link.

# First, I will make a transcript to kegg file

join -1 1 -2 1 <(sort -k1 $kegg_path/A_distichus_hyb_clust_08.filt.txt) <(sort -k1 $annotation_path/A_dist_tx2_A_carol_08.tab) | awk 'BEGIN { OFS = "\t" } {print $1,$2}' > $kegg_path/A_distichus_hyb_clust_08.filt.tx2kegg.txt

tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"))
tx2kegg<-read.table(paste(wd,"A_distichus_hyb_clust_08.filt.tx2kegg.txt",sep = "/"), sep = "\t")

tx2gene2kegg<-merge(tx2gene,tx2kegg,by = 1)
colnames(tx2gene2kegg)<-c("tx","gene","kegg")

# Now, I will import the KEGG i.d.s from each gene in each pathway.
# Let's make a dictionary that will link the pathway number to each pathway

dictionary<-vector(mode="list",length=10)
names(dictionary)<-c("retinol","steroid","fatty acid","tyrosine","cytochrome P450","glycerolipid","nitrogen","glycerophospholipid","folate","glutathione")
dictionary[[1]]<-"00830" ; dictionary[[2]]<-"00100" ; dictionary[[3]] <- "00071" ; dictionary[[4]] <- "00350" ; dictionary[[5]] <- "00982" ; dictionary[[6]] <- "00561" ; dictionary[[7]] <- "00910" ; dictionary[[8]] <- "00564" ; dictionary [[9]] <- "00790" ; dictionary[[10]]<-"00480"

for (pathway in c("retinol","steroid","fatty_acid","tyrosine","cytochrome_P450","glycerolipid","nitrogen","glycerophospholipid","folate","glutathione")){
	pathway_id<-dictionary[names(dictionary) == pathway][[1]]
	
	pathway_url<-paste("https://www.kegg.jp/kegg-bin/view_ortholog_table?map=",pathway_id,sep="")
	pathway_genes<-pathway_url %>% read_html() %>% html_nodes(xpath="/html/body/form/table/thead/tr[2]") 
	pathway_df<-gsub("[()]"," ",str_split(html_text(pathway_genes),pattern ="\n")[[1]])
	pathway_df<-data.frame(pathway_df[pathway_df != ""]) %>% separate(., col = 1, into = c("KEGG","Gene"), sep = " ")
	pathway_df$Gene<-toupper(pathway_df$Gene)

	gene2kegg<-unique(tx2gene2kegg[tx2gene2kegg$kegg %in% pathway_df[,1],c(2,3)])
	gene2kegg<-merge(gene2kegg,kegg_df,by = 2)
	gene2kegg$ID<-gsub("acs:","",gene2kegg$ID)
	gene2kegg<-gene2kegg[,c(2,3)]

	for (comparison in c("orange_yellow","belly_orange","belly_yellow")){
	
		for (design in c("intra","inter")){
		
		# And load the LFC with DESeq2 for each gene
		deseq2_lfc<-read.csv(paste(deseq2_output,paste("salmon_deseq2",design,comparison,"full.csv",sep="_"),sep="/"))[,c(1,3)]

		gene_lfc<-deseq2_lfc[deseq2_lfc$X %in% gene2kegg$gene,]
		kegg_lfc<- merge(gene_lfc,gene2kegg,by = 1)[,c(3,2)]
		kegg_lfc<-kegg_lfc %>% distinct(ID, .keep_all = TRUE)

		lfc<-kegg_lfc$log2FoldChange
		names(lfc)<-kegg_lfc$ID

		path_visualization<-pathview(lfc, pathway.id=pathway_id, species="acs", out.suffix = paste(pathway,comparison,design,sep="_"))
		capture.output(print(path_visualization), file = paste(paste(pathway,comparison,design,sep="_"),".txt",sep=""))
		
		}
		
		if ( comparison != "orange_yellow" ) {
		
		design = "both"
		# And load the LFC with DESeq2 for each gene
		deseq2_lfc<-read.csv(paste(deseq2_output,paste("salmon_deseq2",design,comparison,"full.csv",sep="_"),sep="/"))[,c(1,3)]

		gene_lfc<-deseq2_lfc[deseq2_lfc$X %in% gene2kegg$gene,]
		kegg_lfc<- merge(gene_lfc,gene2kegg,by = 1)[,c(3,2)]
		kegg_lfc<-kegg_lfc %>% distinct(ID, .keep_all = TRUE)

		lfc<-kegg_lfc$log2FoldChange
		names(lfc)<-kegg_lfc$ID

		path_visualization<-pathview(lfc, pathway.id=pathway_id, species="acs", out.suffix = paste(pathway,comparison,design,sep="_"))
		capture.output(print(path_visualization), file = paste(paste(pathway,comparison,design,sep="_"),".txt",sep=""))
		
		}
	}
}	

```

You may be asking yourself why I am not looking at Gene Ontology. Many of the manuscripts that do differential expression follow a pipeline where once the authors find a set of differentially expressed genes, they look for ontology terms in their dataset, and then they make up a story *post hoc*. I'll be honest. I'm not a fan. My PhD advisor Richard Glor from the University of Kansas calls this GO-fishing, as he says that people are fishing for things that make sense when they lack a more solid *a priori* prediction of what's going on. That might sound a bit to harsh, but I can see his point there. All I'm saying is that Gene Ontology is absolutely valid to help you make sense of what you have, but making a whole ordeal about it without much of an *a priori* expectation about it isn't (in my opinion) awesome.

Now, did I look for an enrichment of Gene Ontology terms in my dataset? Absolutely yes. Did I it show anything that surprised me or that I hadn't expected based on my other enrichment analyses? No. I felt like fry, camera and the over-representation analysis of differentially expressed genes in KEGG pathways were more than enough to drive the message home. Nevertheless, if you want to run a Gene Ontology analysis, you can use the 'clusterProfiler' or 'goseq' packages (among many others) to do it. If you have a very well annotated closely related taxon that you can use as a reference in your Gene Ontology, go for it! Unfortunately, for most non-model organisms the Gene Ontology analysis will be full of wholes because many if not most genes have not been annotated. If you work with herps like me, you can always use the *A. carolinensis* annotation, or even the chicken annotation, since birds are just a fairly different kind of reptile, like snakes or turtles.