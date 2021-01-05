# Why Perform Enrichment Analyses?
A common result of a differential expression analyses pipelines is a relatively long list of differentially expressed genes. Running the pipeline is actually only the first step of the process. A natural next step is to assess whether these genes make sense. Naturally one could look if a differentially expressed gene is associated with a trait of interest, for example, with a pigment pathway. Even though getting a bunch of significant value and looking for meaning post hoc is common practice, it has its drawbacks.

First, as I mentioned before - and as is true for all statistical tests that rely on a 'hard' p-values - significance is arbitrary. Thus, focusing only on 'significant' loci might lead the researcher to miss genes that are 'marginally significant'. Here, 'marginally significant' will vary between 0.05(imagine many zeroes here)1 up to say 0.1 depending on how close a given gene is to your heart.

Second, the flipside of reducing false positives is the possibility of increasing false negatives if we are too stringent. Thus, it won't be unusual that you see a gene that would be significant under a p-value of 0.05, but that isn't once you correct for multiple testing.

Third, and perhaps more importantly, you might have an *a priori* list of genes of interest for whatever reason. Maybe this isn't an exploratory study and you have preliminary data indicating that a given pathway is up-regulated in one of your treatments, maybe literature in a closely related organism tells you that you should expect a given set of genes to be down-regulated in one of your treatments, so on and so forth.

If you are interested in testing if an *a priori* determined set of genes is up- or down-regulated in one of your treatments, then you should consider running an enrichment analysis on this gene set. Just to be clear, I'm calling a 'gene set' any set of genes you put together. Thus, a gene pathway that you might find in KEGG, as well as the set of all alpha-keratins that humans express are both gene sets. I have, however, seen people make the argument that gene sets and pathways are different, by saying that the link between the genes within a pathway makes it basically its own beast. [Here's](https://advaitabio.com/ipathwayguide/pathway-analysis-vs-gene-set-analysis/) a nice blogpost on that. I'm fine with that view too, what matters in my opinion is that you do not synonymize gene set with pathway. Enrichment analyses have come a long way since they started being implemented, by I really like publication from [Goeman and Buhlmann](https://academic.oup.com/bioinformatics/article/23/8/980/198511) that discuss some of the issues with these approaches.

# Competitive and Self-Contained Tests

As you might have guessed, like for differential expression analyses, there are quite a few software out there that can perform enrichment analyses. In my opinion, the key things to keep in mind is that one can broadly split enrichment analyses into two types (following Goeman and Buhlmann): 'Competitive Tests' and 'Self-Contained Tests'. These approaches test slightly different null hypotheses:
* Competitive Enrichment Test Null Hypothesis: Genes in your gene set are at most as often differentially expressed as the genes not in your gene set.
   * i.e. your gene set is not special.
* Self-Contained Enrichment Tests: No genes in your gene set are differentially expressed.
   * i.e. no genes within your gene set are special.

See the difference? The first one is relative, it depends on how your gene set 'looks' relative to everything else, while the second forgets about the rest of the universe, and only cares about itself.

In my case, I used one enrichment analysis of each type. I was interested in knowing if any gene in my gene sets of interest was differentially expressed (self-contained), and I was also interested in knowing if the genes in my gene sets of interest were more frequently differentially expressed than the rest (competitive). For these tests I chose to use two functions within the edgeR package from R, respectively fry and camera. Here are the pubs for [fry](https://pubmed.ncbi.nlm.nih.gov/20610611/) (actually for ROAST, which is the algorithm upon which fry is based on) and [camera](https://academic.oup.com/nar/article/40/17/e133/2411151?login=true). fry (ROAST) uses a neat computational approach called 'rotation' to be able to identify differentially expressed genes even in the face of minimal replication, while camera deals with the fact that genes within a gene set usually show correlated expression patterns (e.g. all genes in a pathway are up-regulated) and thus are not independent from each other.

## Running fry & camera

Like I did for the differential expression analyses, I wrote a little loop that goes through all of the comparisons I am interested in, and runs both fry and camera in each of those. Notice also that since fry and camera are functions within the edgeR package, the process of importing samples will be the same as for edgeR under differential expression analyses. Please also be aware that the code I use below is based on the [edgeR vignette](https://www.bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf), which also includes how to run fry and camera.

```R
# edgeR is a Bioconductor package, so make sure it is properly installed.
# BiocManager::install("edgeR")
# edgeR works with counts or estimated counts (i.e. non-normalized values).
# I have run salmon as an alignment tool for this pipeline.
# We will import transcript counts and then use tximport to produce gene-level counts
# from transcripts counts.
# Prior to running this pipeline, I went through the de novo dewlap annotation of A. distichus
# and made the tx2gene (transcript to gene) file for the transcriptome.
# I have also made a sample_table.csv file which is in the edgeR folder. This file links each sample to the salmon directories.
# Lastly, I have a number of tables that contain the gene sets I am interested in. Among these gene sets are pigment color pathways
# (e.g. carotenoids pathways), as well as lists of genes associated with structural features of the epidermis, like alpha and beta keratins.

wd<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color"

annotation_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/ref_based"
GSEA_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/GO/GSEA"
edgeR_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/edgeR"

# Set the working directory to the GSEA folder

setwd(GSEA_output)

# Load libraries
# BiocManager::install("tximport")

library("tximport")
library("edgeR")

# Check folders.

list.files(salmon_output)
list.files(GSEA_output)

tximport_run<-function(aligner,samples){

	print("Importing transcript to gene table")
	tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"), header = T, sep = "\t")
	colnames(tx2gene)<-c("target_id","gene")
	print(head(tx2gene))
	assign("tx2gene",tx2gene, envir=globalenv())

	print("Import salmon alignment and counts")
	# I will import the csv file with path and sample info.

	csvfile<-file.path(edgeR_output,paste("sample_table_",aligner,".csv",sep =""))
	coldata<-read.csv(csvfile, stringsAsFactors=FALSE)

	print("Sub-setting data")
	coldata<-coldata[sapply(samples,function(x)which(coldata$sample==x)),]
	coldata$files<-paste(coldata$path,"quant.sf",sep="/")
	files<-coldata$files
	names(files)<-paste0(coldata$sample)
	assign("coldata",coldata, envir=globalenv())

	# Let's check if the files look good and if they exist
	print("Checking if files from experimental design exist")
	file.exists(files)
		
	print("Importing transcripts and aggregating according to gene with tximport")
	gse<-tximport(files,type = aligner, tx2gene = tx2gene)

	# By importing the file in this way, the tx2gene link is already in the se file
	# Let's check the output

	names(gse)
	print(head(gse$counts))
	assign("gse",gse, envir=globalenv())
	
}

TMM_run<-function(samples,experimental_design,aligner,comparison,index){

	print("Import transcript to gene and gene count tables")
	tximport_run(aligner,samples)

	# And format it for edgeR analyses.
	cts <- gse$counts
	normMat <- gse$length

	# Obtaining per-observation scaling factors for length, adjusted to avoid
	# changing the magnitude of the counts.
	print("Running edgeR's TMM normalization")
	normMat <- normMat/exp(rowMeans(log(normMat)))
	normCts <- cts/normMat
	# Computing effective library sizes from scaled counts, to account for
	# composition biases between samples.

	eff.lib <- calcNormFactors(normCts) * colSums(normCts)

	# Combining effective library sizes with the length factors, and calculating
	# offsets for a log-link GLM.

	normMat <- sweep(normMat, 2, eff.lib, "*")
	normMat <- log(normMat)

	# Creating a DGEList object for use in edgeR.
	print("Making DGE object from tximport data")
	# And make a sample a sampleTable with the experimental design.
	group <- factor(experimental_design)
	y <- DGEList(cts, group = group)
	y <- scaleOffset(y, normMat)
	
	# Filtering lowly expressed genes
	print("Filtering with edgeR")
	keep <- filterByExpr(y)

	# Let's check how many genes are kept
	summary(keep)
	y <- y[keep,  , keep.lib.sizes=FALSE]
	# y<-calcNormFactors(y) # These values will be ignored if $offsets are provided
	
	# tmm<-cpm(y, log = TRUE) # Gordon Smyth, the developer of edgeR mentioned that the log transformed CPM values should be used.
	# write.table(tmm, file = paste("TMM",comparison,"full.tab", sep = "_"), sep = # '\t', col.names = TRUE, row.names = TRUE)
	
	# My aim is to perform the enrichment analyses, but to be sure that I will use the
	# same values calculated by edgeR, I will run the pipeline until the estimate dispersion step.
	
	tissue<-factor(experimental_design)
	
	if (a != "inter"){
		specimens<-factor(sub("_.*$","",samples))
		design<-model.matrix(~specimens+tissue, data= y$samples)
		rownames(design)<-colnames(gse$counts)	
	} else {
		design<-model.matrix(~0+tissue, data= y$samples)
	}

	y<-estimateDisp(y, design, robust = TRUE)
	
	# First, we will run fry, which performs a self-contained enrichment test
	
	print(paste("Running fry for",comparison, sep = " "))
	fry_output<-fry(y, index=dictionary, design=design)
	print(fry_output)
	write.table(fry_output,paste(paste("fry",comparison,sep="_"),".txt",sep=""))	
	
	# We can also make a barcode plot to visualize the results.
	# Genes are ranked from left to right by decreasing log-fold-change in the
	# background of the barcode plot
	# To plot this data we need the log fold changes, so we will push the DE pipeline
	# a bit further
	
	fit<-glmFit(y,design, robust = TRUE)
	if (a != "inter"){
		lrt <- glmLRT(fit)
	} else {
		lrt <- glmLRT(fit, contrast=c(-1,1))
	}
	
	# We can also look for the top tags in the experiment
	
	print(topTags(lrt,n=10))
	
	
	# for (pathway in c("bcat", "cAMP", "caroten", "edn","guanine","keratin_I","keratin_II","keratin_beta","mapk","melan","pteri")){
	# The commented line above included gene sets that I had originally thought about testing, but that I eventually didn't as they did not answer
	# the key question of my manuscript (i.e. if genes from the color pathway are up-regulated in tissues with distinct colors)

	for (pathway in c("caroten","guanine","pteri")){
		
		plot_index<-rownames(lrt$table) %in% dictionary[names(dictionary) == pathway][[1]]
		
		print("Let's make a barcode plot to visualize the distribution of the genes")
		pdf(file = paste(aligner,"edgeR",comparison,pathway,"fry_GSE_plot.pdf", sep = "_"))
		barcodeplot(lrt$table$logFC, index= plot_index)
		dev.off()
		
	}

	# Now, let's look at the results under a competitive enrichment approach with camera
	# Here, instead of testing if each gene is significantly different from itself
	# in a different treatment, we are asking if the whole pathway is enriched relative
	# to all other genes.
	
	print(paste("Running CAMERA for", comparison, sep = " "))
	camera_output<-camera(y, dictionary, design)
	print(camera_output)
	write.table(camera_output,paste(paste("camera",comparison,sep="_"),".txt",sep=""))	
	
	
	# We can also visualize where the pathway genes fall in the DE comparison
	
	# for (pathway in c("bcat", "cAMP", "caroten", "edn","guanine","keratin_I","keratin_II","keratin_beta","mapk","melan","pteri")){
	for (pathway in c("caroten","guanine","pteri")){
	
		plot_index<-rownames(lrt$table) %in% dictionary[names(dictionary) == pathway][[1]]
	
		pdf(file = paste(aligner,"edgeR",comparison,pathway,"MA_pathway_plot.pdf", sep = "_"))
		with(lrt$table, plot(logCPM,logFC, pch = 16, cex = 0.2, ylim = c(-2,2)))
		with(lrt$table, points(logCPM[plot_index],logFC[plot_index], pch = 16, col = "purple", ylim = c(-2,2)))
		legend("bottomright",legend=paste(pathway,"genes",sep="_"), pch = 16, col = c("purple"))
		dev.off()
	}
	
}

# Now, let's run the function we just wrote.
# First, let's set up the experimental design

# To extract the rows with this data, we make a vector with these values, and use sapply and which to extract them by row.

oy_inter<-c("10839_o","10846_o","10847_o","10841_y","10842_y","10844_y")
bo_inter<-c("10839_b","10842_b","10846_b","10840_o","10844_o","10847_o")
by_inter<-c("10839_b","10842_b","10846_b","10840_y","10841_y","10844_y")

oy_intra<-c("10839_o","10840_o","10844_o","10839_y","10840_y","10844_y")
bo_intra<-c("10839_b","10840_b","10846_b","10839_o","10840_o","10846_o")
by_intra<-c("10839_b","10840_b","10842_b","10839_y","10840_y","10842_y")

bo_both<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10844_o","10846_o","10847_o")
by_both<-c("10839_b","10840_b","10842_b","10846_b","10839_y","10840_y","10841_y","10842_y","10844_y")

oy_inter_design<-factor(rep(c("orange","yellow"), each = 3))
bo_inter_design<-factor(rep(c("belly","orange"), each = 3))
by_inter_design<-factor(rep(c("belly","yellow"), each = 3))

bo_both_design<-factor(c(rep("belly", each = 4),rep("orange",each = 5)))
by_both_design<-factor(c(rep("belly", each = 4),rep("yellow",each = 5)))

oy_intra_design<-factor(rep(c("orange","yellow"), each = 3))
bo_intra_design<-factor(rep(c("belly","orange"), each = 3))
by_intra_design<-factor(rep(c("belly","yellow"), each = 3))

oy_inter_comparison<-"inter_orange_yellow"
bo_inter_comparison<-"inter_belly_orange"
by_inter_comparison<-"inter_belly_yellow"

oy_intra_comparison<-"intra_orange_yellow"
bo_intra_comparison<-"intra_belly_orange"
by_intra_comparison<-"intra_belly_yellow"

bo_both_comparison<-"both_belly_orange"
by_both_comparison<-"both_belly_yellow"

## Here salmon will be the only aligner we will use (as was true for the DESeq2 and edgeR differential expression analyses)

aligner<-"salmon"

# Next, let's assign each of the tables that I had in my directory that relate to gene sets I was interested in to different variables

for (pathway in c("bcat", "cAMP", "caroten", "edn","guanine","keratin_I","keratin_II","keratin_beta","mapk","melan","pteri")){
	pigment_genes<-read.table(paste("deMello",pathway,"genes_ref.tab",sep="_"))
	assign(paste(pathway,"pathway",sep="_"),pigment_genes)
}

# And patch them together as a dictionary

dictionary<-vector(mode="list",length=11)
names(dictionary)<-c("bcat", "cAMP", "caroten", "edn","guanine","keratin_I","keratin_II","keratin_beta","mapk","melan","pteri")

count=1
for (pathway in names(dictionary)){
	dictionary[[count]]<-as.character(get(paste(pathway,"pathway",sep="_"))[,1])
	count=count+1
}

## Same as above, but only for pigment pathways

for (pathway in c("caroten","guanine","pteri")){
	pigment_genes<-read.table(paste("deMello",pathway,"genes_ref.tab",sep="_"))
	assign(paste(pathway,"pathway",sep="_"),pigment_genes)
}

dictionary<-vector(mode="list",length=3)
names(dictionary)<-c("caroten","guanine","pteri")
count=1

for (pathway in names(dictionary)){
	dictionary[[count]]<-as.character(get(paste(pathway,"pathway",sep="_"))[,1])
	count=count+1
}

# And, run the function.

for (a in c("inter")) {
	for (b in c("oy","bo","by")){

	samples<-get(paste0(b,"_",a))
	experimental_design<-get(paste0(b,"_",a,"_design"))
	aligner<-aligner
	comparison<-get(paste0(b,"_",a,"_comparison"))

	TMM_run(samples,experimental_design,aligner,comparison,dictionary)
		
	}
}
```

# KEGG Pathway Enrichment

We just tested for the enrichment of gene sets that we arbitrarily determined. Now, hopefully there is a feasible reason why you pick a gene set. In my case, for example, I picked pathways that were associated in producing something that I was interested in comparing. There is also, however, yet another approach you could take here. As a way to try to find light amid the fog of differentially expressed genes you found, you could test if the set of differentially expressed genes you identified contains a disproportional representation of well annotated pathways in a given online database. This is what is called and over-representation analysis. I really like the [vignette](http://yulab-smu.top/clusterProfiler-book/chapter1.html) by the developer of the package 'clusterProfiler' on this whole deal. Check it out.

The first thing you want to do prior to running the over-representation analysis on the KEGG database is to align your transcripts to the KEGG database.

-- talk KEGG Koala --

You may be asking yourself why I am not looking at Gene Ontology. Many of the manuscripts that do differential expression follow a pipeline where once the authors find a set of differentially expressed genes, they look for ontology terms in their dataset, and then they make up a story *post hoc*. I'll be honest. I'm not a fan. My PhD advisor Richard Glor from the University of Kansas calls this GO-fishing, as he says that people are fishing for things that make sense when they lack a more solid *a priori* prediction of what's going on. That might sound a bit to harsh, but I can see his point there. All I'm saying is that Gene Ontology is absolutely valid to help you make sense of what you have, but making a whole ordeal about it without much of an *a priori* expectation about it isn't (in my opinion) awesome.

Now, did I look for an enrichment of Gene Ontology terms in my dataset? Absolutely yes. Did I it show anything that surprised me or that I hadn't expected based on my other enrichment analyses? No. I felt like fry, camera and the over-representation analysis of differentially expressed genes in KEGG pathways were more than enough to drive the message home. Nevertheless, if you want to run a Gene Ontology analysis, you can use the 'clusterProfiler' or 'goseq' packages (among many others) to do it. If you have a very well annotated closely related taxon that you can use as a reference in your Gene Ontology, go for it! Unfortunately, for most non-model organisms the Gene Ontology analysis will be full of wholes because many if not most genes have not been annotated. If you work with herps like me, you can always use the *A. carolinensis* annotation, or even the chicken annotation, since birds are just a fairly different kind of reptile, like snakes or turtles.