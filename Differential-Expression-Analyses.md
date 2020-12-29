# Are These (Significantly) Different?

Once you have aligned a sample's reads to a transcriptome (or genome) and estimated its read counts, you can compare these read counts to test the hypothesis of (a lack of) differential expression. The parenthesis here is more of a reminder that you test the null hypothesis of no-difference, rather than the alternative hypothesis of change.

How do we go about comparing read counts? Can we do something nice and easy like a T-test? Maybe an ANOVA? Something that we use to test null hypotheses of equality of morphometric measurements? Unfortunately, life is not that simple. We cannot use ANOVAs or T-tests for a key reason: read counts are [normally distributed](https://en.wikipedia.org/wiki/Normal_distribution). Once again, I won't go into the nuts and bolts of this here, but it is well established now that read counts from Second Generation sequencing approaches (a.k.a. Next-generation sequencing - which will sound silly once the Third Generation is established) follow more of a [Poisson distribution](https://en.wikipedia.org/wiki/Poisson_distribution). I say 'more of' because the mean tends to not equal the variance, as is the case for a Poisson Distribution. This results in researchers modelling the distribution of read counts with a [negative binomial](https://en.wikipedia.org/wiki/Negative_binomial_distribution) distribution. The negative binomial 'frees' the variance parameter from the mean. The drawback of adding a new parameter, though, is that you have a new parameter to estimate. This really isn't much of a big deal when you have a couple dozen samples. The issue with RNAseq experiments, though, is that you usually don't have a few dozen samples. Most of the time you have three or four, with some differential expression software being able to compare singletons at times (given a bunch of assumptions). So how do we address the issue that we now have two parameters to estimate if we are to fit a negative binomial distribution (i.e. the mean and the variance), and very few samples? You ['borrow'](https://media.giphy.com/media/OK27wINdQS5YQ/giphy.gif) information across loci within specimens. That's what all the three software that I used for my differential expression tests have done, but they do it in slightly different ways.

I chose to use three differential expression software, all of which are widely used in the field: [DESeq2](http://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html), [edgeR](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf) and [sleuth](https://pachterlab.github.io/sleuth/). Since I had an annotated transcriptome, instead of looking into differential transcript expression - which at times can be messy - I used [tximport](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html) to import each sample's transcript read counts and, using the transcriptome annotation, 'pool' together transcript read counts into gene read counts.

## Experimental Design

For my analyses I was interested in comparing orange, yellow and white tissues. I did this in a pairwise fashion. Thus you'll see comparisons between orange and yellow tissues (oy), belly (white) and orange tissues (bo) and belly and yellow (by) tissues. On top of that, I did both unpaired and paired comparisons. A paired design here is in the same sense as a paired-T test, where you take in account the fact that two samples from different treatments and conditions might not necessarily be independent from each other.

If you're wondering why I used two designs, my reasons were the following: First, I had hopes that the paired design would give me more power to tell apart the minute expression differences that I expected between orange and yellow tissues. [Here's](https://flic.kr/p/aZSPvR) a picture of an organism with both orange and yellow colors in its dewlap. When I say I sampled orange and yellow tissues and did a paired comparison this means that I had to excise the dewlap and cut the margin from the center, extracting each tissue separately. Thus, I assumed that most differences between the orange and yellow regions would be those associated with pigment production. The flip side of this approach is that it is very hard to get a 'clean' cut between orange and yellow regions. At times they intermingle, forming an orange 'blush', rather than an orange 'spot', surrounded by a yellow margin. I was concerned that if enough 'orange' was in my yellow samples, I'd not have enough power to tell differentially expressed regions between the two tissues. Thus, the second reason for me to use two designs was to have a 'clean' comparison across specimens, where I'd only compare regions across specimens that were either entirely orange or entirely yellow. The third and last reason for having two designs relates to expression patterns within and between specimens. I reasoned that if a gene is responsible for differences in color and pattern within a specimen, it should also be responsible for differences in color and pattern across specimens. If this logic held, then genes up-regulated in orange tissues in a paired design should also be up-regulated in orange tissues in an unpaired design.

## Differential Expression in R

Notice that the code below will now be in R, since all of these programs are R packages. I tried to annotate it as well as I could, and I hope you can follow it. Once I had my peace about the plots that I wanted to make for my data, I wrote a few functions for plotting and running the analyses. That's what you'll see below. I did this so that if I ever had to run the analyses again (which I did multiple times until I found my favorite transcriptome), I wouldn't need to re-write the whole thing from scratch.

Also, quick disclaimer: I wasn't super versed in the [tidyverse](https://www.tidyverse.org/) when I wrote these. So there a bunch of ungly looking things in the code that could be made tidyer with the tidyverse tools.


Okay, enough talking, here's the code for edgeR:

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

wd<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color"

salmon_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/expression/salmon.ref"
edgeR_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/edgeR"
# sma3s_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/sma3s"
annotation_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/ref_based"

# Set the working directory to the edgeR folder

setwd(edgeR_output)

# Load libraries
# BiocManager::install("tximport")

library("tximport")

# Check folders.

list.files(salmon_output)
list.files(edgeR_output)

tximport_run<-function(aligner,samples){

	print("Importing transcript to gene table")
	tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"), header = T, sep = "\t")
	colnames(tx2gene)<-c("target_id","gene")
	print(head(tx2gene))
	assign("tx2gene",tx2gene, envir=globalenv())

	if (aligner == "salmon"){
		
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
		
	} else if (aligner == "kallisto"){
		print("Import kallisto alignment and counts")
		
		# I will import the csv file with path and sample info.

		csvfile<-file.path(edgeR_output,paste("sample_table_",aligner,".csv",sep =""))
		coldata <- read.csv(csvfile, stringsAsFactors=FALSE)
		
		print("Sub-setting data")
		coldata<-coldata[sapply(samples,function(x)which(coldata$sample==x)),]
		coldata$files<-paste(coldata$path,"abundance.h5",sep="/")
		files<-coldata$files
		names(files)<-paste0(coldata$sample)
		assign("coldata",coldata, envir=globalenv())
		
		# Let's check if the files look good and if they exist
		print("Checking if files from experimental design exist")
		file.exists(files)
		
		print("Importing transcripts and aggregating according to gene with tximport")
		gse<-tximport(files,type = aligner, tx2gene = tx2gene)
		assign("gse",gse, envir=globalenv())
		
	} else if ( aligner == "rsem" ) {
		
		# I will import the csv file with path and sample info.

		csvfile<-file.path(edgeR_output,paste("sample_table_",aligner,".csv",sep =""))
		coldata<-read.csv(csvfile, stringsAsFactors=FALSE)
		
		print("Sub-setting data")
		coldata<-coldata[sapply(samples,function(x)which(coldata$sample==x)),]
		coldata$files<-paste(coldata$path,paste0(samples,".10840.ref.orp.annotated.isoforms.results"),sep="/")
		files<-coldata$files
		names(files)<-paste0(coldata$sample)
		assign("coldata",coldata, envir=globalenv())
		
		# Let's check if the files look good and if they exist
		print("Checking if files from experimental design exist")
		file.exists(files)
		
		print("Importing transcripts and aggregating according to gene with tximport")
		gse<-tximport(files,type = aligner, txIn = TRUE, txOut = TRUE)
		gse<-summarizeToGene(gse,tx2gene)
		assign("gse",gse, envir=globalenv())
	}
}

edgeR_run<-function(samples,experimental_design,aligner,comparison,a){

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
	library(edgeR)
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
	y <- y[keep, ,keep.lib.sizes=FALSE]
	
	# y<-calcNormFactors(y) - Running this analyses right now won't make a difference, as edgeR will ignore it
	
	se <- SummarizedExperiment(assays = list(counts = y$counts, offset = y$offset))
	se$totals <- y$samples$lib.size
	library(csaw)
	cpms <- calculateCPM(se, use.offsets = TRUE, log = FALSE)
	
	write.csv(cpms, file = paste(aligner,"edgeR",comparison,"cpm.csv", sep = "_"))
	
	# What we obtained here is a DGEList formatted object that already has an
	# $offset object which has the normalized counts. Whereas edgeR would be looking
	# for the differential expression of transcripts instead of genes with summarized
	# counts.

	# We can visualize the effects of filtering and TMM normalization using the mean-difference plots.
	# This visualizes the library size-adjusted log-fold change between two libraries
	# (the difference) against the average log-expression across those libraries (the mean). 

	print("Let's look at an MA plot of the data")
	tiff(filename = paste(aligner,"edgeR",comparison,"MAplot.tiff", sep = "_"))
	plotMD(cpm(y, log = TRUE), column = 1)
	abline(h=0, col="red", lty=2, lwd=2)
	dev.off()

	# Ideally, the bulk of genes should be centered at a log-fold change of zero. 
	# This quality check should be repeated by constructing a MD plot for each sample.

	# The data can be explored by generating multi-dimensional scaling (MDS) plots. This visualizes the differences between the expression profiles of different samples in two dimensions.

	print("Let's look at how the data would be clustered under an MDS approach")
	for (axes in c(1,3)){
		tiff(filename = paste(aligner,"edgeR",comparison,"PC",axes,"PC",axes+1,"MDSplot.tiff", sep = "_"))
		points <- c(15,16)
		if (grepl("orange_yellow",comparison)){
			colors <- c("orange","yellow")
		} else {
			colors <- c("grey","salmon")
		}
		plotMDS(y, dim.plot = c(axes,axes+1), col=colors[group], pch=points[group])
		legend("topright", legend=levels(group), pch=points, col=colors, ncol=2)
		dev.off()
	}
	# Replicate samples from the same group cluster together in the plot, while samples from different groups form separate clusters.
	# This indicates that the differences between groups are larger than those within 	groups, i.e., differential expression is greater than the variance and can be detected. 

	### 'Classic' edgeR ####
	# To estimate dispersions using the quantile-adjusted conditional maximum likelihood (qCML) method from edgeR:
	# y<-estimateDisp(y)
	# When running the program, edgeR will look into the $groups object to determine the experimental design

	# Now that we have fit the binomial model and estimated dispersion we can test for signficant DE genes using q qCML based exact test.
	# et <- exactTest(y)
	# And see the top results
	#topTags(et)

	#### 'GLM' edgeR
	# The developers of edgeR also developed a version of edgeR which uses a negative binomial generalized linear model
	# This models increases the flexibility of the analyses, while allowing for more complex experimental designs

	# Follow the same steps up to filtering of lowly expressed genes.
	# Then, estimate common dispersion, trended dispersion and gene-wise dispersion in a single run.
	
	# Let's build the design matrix

	tissue<-factor(experimental_design)
	
	if (a == "inter"){
		design<-model.matrix(~0+tissue, data= y$samples)
	} else {
		specimens<-factor(sub("_.*$","",samples))
		design<-model.matrix(~specimens+tissue, data= y$samples)
		rownames(design)<-colnames(gse$counts)
	}

	y<-estimateDisp(y, design, robust = TRUE)
	# Here, the 0+ in the model formula is an instruction not to include an intercept column and instead to include a column for each group
	# We can then observe the fit of the different dispersions (tagwise, common and trend)

	tiff(filename = paste(aligner,"edgeR",comparison,"BCV.tiff", sep = "_"))
	plotBCV(y)
	dev.off()

	# Given raw counts, NB dispersion(s) and a design matrix, glmQLFit() fits the negative binomial GLM for each tag and produces an object of class DGEGLM with some new components.
	# It seems that the QL test is overly conservative, so I will use Fisher exact.
	# To see why, proceed with the steps below until the plotMD and compare the results from QL and LRT fits.
	fit_ql<-glmQLFit(y,design, robust = TRUE)

	# We can fit how the shrinkage of the dispersion took place by using the 
	# plotQLDisp function
	tiff(filename = paste(aligner,"edgeR",comparison,"QL_Disp.tiff", sep = "_"))
	plotQLDisp(fit_ql)
	dev.off()

	# This DGEGLM object can then be passed to glmQLFTest() to carry out the QL F-test.
	if (a == "inter"){
		qlf<-glmQLFTest(fit_ql, contrast=c(-1,1))
	} else {
		qlf<-glmQLFTest(fit_ql)
	}
	
	# The meaning of the contrast is to make the comparison -1*A + 1*B which is  is simply B-A.
	topqlf<-topTags(qlf)
	print(summary(decideTests(qlf)))
	
	print("Let's look at the MD plot (the Mean Difference plot or the MA plot)")
	tiff(filename = paste(aligner,"edgeR",comparison,"qlf_MAplot.tiff", sep = "_"))
	plotMD(qlf)
	dev.off()

	# To perform a LRT on this data (instead of a quasi-LRT)
	fit_lrt<-glmFit(y,design, robust = TRUE)
	
	if (a == "inter"){
		lrt <- glmLRT(fit_lrt, contrast=c(-1,1))
		} else {
		lrt <- glmLRT(fit_lrt)
	}
	
	# Note that glmLRT has conducted a test for the last coefficient in the linear model.
	# In our case it is the difference between orange and yellow tissues.
	BH_lrt<-decideTests(lrt,p.value=0.1)
	print(summary(BH_lrt))
	
	# We can check to see if, as we would expect, the best candidate genes show a similary behavior across all samples.
	print("Let's check out of CPMs look consistent across top candidates")
	o <- order(lrt$table$PValue)
	print(cpm(y)[o[1:10],])

	# Let us now write two tables, one with all genes, and a second with only differentially expressed genes.
	print("And let's write the csv files with DE genes")
	res_lrt<-as.data.frame(topTags(lrt,Inf))
	res_qlf<-as.data.frame(topTags(qlf,Inf))
	write.csv(res_lrt, file = paste(aligner,"edgeR",comparison,"lrt_full.csv", sep = "_"))
	write.csv(res_qlf, file = paste(aligner,"edgeR",comparison,"qlf_full.csv", sep = "_"))
	
	resSig_lrt<-res_lrt[res_lrt$FDR <= 0.1,]
	resSig_qlf<-res_qlf[res_qlf$FDR <= 0.1,]
	write.csv(resSig_lrt, file = paste(aligner,"edgeR",comparison,"lrt_sig.csv", sep = "_"))
	write.csv(resSig_qlf, file = paste(aligner,"edgeR",comparison,"qlf_sig.csv", sep = "_"))

	print("Let's look at the MD plot (the Mean Difference plot or the MA plot)")
	tiff(filename = paste(aligner,"edgeR",comparison,"lrt_MAplot.tiff", sep = "_"))
	plotMD(lrt)
	dev.off()

	# We can further ask if there are significant differences >= than a LFC of 1
	# tr <- glmTreat(fit, contrast=c(-1,1), lfc=log2(2))

}

# Let's set up the experimental design

# To extract the rows with this data, we make a vector with these values, and use sapply and which to extract them by row.
oy_inter<-c("10839_o","10846_o","10847_o","10841_y","10842_y","10844_y")
bo_inter<-c("10839_b","10842_b","10846_b","10840_o","10844_o","10847_o")
by_inter<-c("10839_b","10842_b","10846_b","10840_y","10841_y","10844_y")

bo_both<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10844_o","10846_o","10847_o")
by_both<-c("10839_b","10840_b","10842_b","10846_b","10839_y","10840_y","10841_y","10842_y","10844_y")

# all<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10839_y","10840_o","10840_y","10841_y","10842_y","10844_o","10844_y","10846_o","10847_o")

# bd_all<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10841_y","10842_y","10844_y","10846_o","10847_o")
# oy_all<-c("10839_o","10840_o","10844_o","10846_o","10847_o","10839_y","10840_y","10841_y","10842_y","10844_y")

oy_intra<-c("10839_o","10840_o","10844_o","10839_y","10840_y","10844_y")
bo_intra<-c("10839_b","10840_b","10846_b","10839_o","10840_o","10846_o")
by_intra<-c("10839_b","10840_b","10842_b","10839_y","10840_y","10842_y")

oy_inter_design<-factor(rep(c("orange","yellow"), each = 3))
bo_inter_design<-factor(rep(c("belly","orange"), each = 3))
by_inter_design<-factor(rep(c("belly","yellow"), each = 3))

bo_both_design<-factor(c(rep("belly", each = 4),rep("orange",each = 5)))
by_both_design<-factor(c(rep("belly", each = 4),rep("yellow",each = 5)))

# all_design<-factor(c(rep("belly", each = 4,),rep("dewlap", each = 10)))

# bd_all_design<-factor(c(rep("belly", each = 4),rep("dewlap", each = 7)))
# oy_all_design<-factor(rep(c("orange","yellow"), each = 5))

oy_intra_design<-factor(rep(c("orange","yellow"), each = 3))
bo_intra_design<-factor(rep(c("belly","orange"), each = 3))
by_intra_design<-factor(rep(c("belly","yellow"), each = 3))
# bd_intra_design<-factor(c(rep("belly", each = 4),rep("dewlap", each = 4)))

oy_inter_comparison<-"inter_orange_yellow"
bo_inter_comparison<-"inter_belly_orange"
by_inter_comparison<-"inter_belly_yellow"

# oy_all_comparison<-"all_orange_yellow"
# bd_all_comparison<-"all_belly_dewlap"

oy_intra_comparison<-"intra_orange_yellow"
bo_intra_comparison<-"intra_belly_orange"
by_intra_comparison<-"intra_belly_yellow"

bo_both_comparison<-"both_belly_orange"
by_both_comparison<-"both_belly_yellow"


# Here's the command

for (aligner in c("rsem","salmon","kallisto")){
	for (a in c("intra","inter")) {
		for (b in c("oy","bo","by")){
		
		samples<-get(paste0(b,"_",a))
		experimental_design<-get(paste0(b,"_",a,"_design"))
		aligner<-aligner
		comparison<-get(paste0(b,"_",a,"_comparison"))
	

		edgeR_run(samples,experimental_design,aligner,comparison,a)
		
		}
	}
}
```

For DESeq2:

```R
# DESeq2 is a Bioconductor package, so make sure it is properly installed.
# DESeq2 works with counts or estimated counts (i.e. non-normalized values).
# I have run salmon as an alignment tool for this pipeline.
# We will import transcript counts and then use tximport to produce gene-level counts
# from transcripts counts.
# Prior to running this pipeline, I went through the de novo dewlap annotation of A. distichus
# and made the tx2gene (transcript to gene) file for the transcriptome.
# I have also made a sample_table.csv file which is in the deseq2 folder. This file links each sample to the salmon directories.

wd<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color"

# salmon_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/expression/salmon.sma3s"
salmon_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/expression/salmon.ref"
deseq2_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/DESeq2"
# sma3s_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/sma3s"
annotation_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/ref_based"

setwd(deseq2_output)

# Load libraries

library(tximport)
library(PoiClaClu)
library(vegan)
library(DESeq2)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(apeglm)
	

# Check folders.

list.files(salmon_output)
list.files(deseq2_output)

## deseq2 function

tximport_run<-function(aligner,samples){

	print("Importing transcript to gene table")
	tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"), header = T, sep="\t")
	colnames(tx2gene)<-c("target_id","gene")
	print(head(tx2gene))
	assign("tx2gene",tx2gene, envir=globalenv())

	if (aligner == "salmon"){
		
		print("Import salmon alignment and counts")
		
		# I will import the csv file with path and sample info.

		csvfile<-file.path(deseq2_output,paste("sample_table_",aligner,".csv",sep =""))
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
		
	} else if (aligner == "kallisto"){
		print("Import kallisto alignment and counts")
		
		# I will import the csv file with path and sample info.

		csvfile<-file.path(deseq2_output,paste("sample_table_",aligner,".csv",sep =""))
		coldata <- read.csv(csvfile, stringsAsFactors=FALSE)
		
		print("Sub-setting data")
		coldata<-coldata[sapply(samples,function(x)which(coldata$sample==x)),]
		coldata$files<-paste(coldata$path,"abundance.h5",sep="/")
		files<-coldata$files
		names(files)<-paste0(coldata$sample)
		assign("coldata",coldata, envir=globalenv())
		
		# Let's check if the files look good and if they exist
		print("Checking if files from experimental design exist")
		file.exists(files)
		
		print("Importing transcripts and aggregating according to gene with tximport")
		gse<-tximport(files,type = aligner, tx2gene = tx2gene)
		assign("gse",gse, envir=globalenv())
	} else if ( aligner == "rsem" ) {
		
		# I will import the csv file with path and sample info.

		csvfile<-file.path(deseq2_output,paste("sample_table_",aligner,".csv",sep =""))
		coldata<-read.csv(csvfile, stringsAsFactors=FALSE)
		
		print("Sub-setting data")
		coldata<-coldata[sapply(samples,function(x)which(coldata$sample==x)),]
		coldata$files<-paste(coldata$path,paste0(samples,".10840.ref.orp.annotated.isoforms.results"),sep="/")
		files<-coldata$files
		names(files)<-paste0(coldata$sample)
		assign("coldata",coldata, envir=globalenv())
		
		# Let's check if the files look good and if they exist
		print("Checking if files from experimental design exist")
		file.exists(files)
		
		print("Importing transcripts and aggregating according to gene with tximport")
		gse<-tximport(files,type = aligner, txIn = FALSE, txOut = FALSE)
		gse<-summarizeToGene(gse,tx2gene)
		assign("gse",gse, envir=globalenv())
	}
	
	write.csv(gse$counts, file = paste(aligner,"deseq2",comparison,"normcounts.csv", sep = "_"))
	
}

plot_pre<-function(sampleDists,rld,dds){
	
	print("Visualizing data in heatmaps")
	sampleDistMatrix<-as.matrix(sampleDists)
	rownames(sampleDistMatrix)<- paste(rld$condition,colnames(rld),sep = " - ")
	colnames(sampleDistMatrix)<-NULL
	
	colors<-colorRampPalette( rev(brewer.pal(9, "BuPu") ))(120)
	
	tiff(filename = paste(aligner,"deseq2",comparison,"heatmap.tiff", sep = "_"))
	print(pheatmap(sampleDistMatrix,clustering_distance_rows = sampleDists, clustering_distance_cols = sampleDists, col = colors))
	dev.off()

	# We can also look for clustering when using with Poisson distances, which take in account the variance structure of count data, such as the one we are dealing with.
	# Notice that this calculation take in RAW data, i.e. not normalized
	
	# install.packages("PoiClaClu")
	
	poisd<-PoissonDistance(t(counts(dds)))
	
	# Plotting
	tiff(filename = paste(aligner,"deseq2",comparison,"poisson_heatmap.tiff", sep = "_"))
	samplePoisDistMatrix <- as.matrix( poisd$dd )
	rownames(samplePoisDistMatrix) <- paste( dds$condition, colnames(dds), sep = " - " )
	colnames(samplePoisDistMatrix) <- NULL
	print(pheatmap(samplePoisDistMatrix, clustering_distance_rows = poisd$dd, clustering_distance_cols = poisd$dd, col = colors))
	dev.off()		 
	# Let us now look at a PCA plot.
	
	# install.packages("vegan")
	print("Visualize data in PCA")

	dfData<-t(assay(rld))
	pcaData<-prcomp(dfData)
	
	# Let's check out the results
	s<-summary(pcaData)
	print(s)
	
	# We can see that the first two components explain around 67% of the data (the first 3, 80%)
	# Let's make a Scree plot to assess how many PC we want to keep
	
	tiff(filename = paste(aligner,"deseq2",comparison,"screeplot.tiff", sep = "_"))
	layout(matrix(1:2,ncol=2))
	print(screeplot(pcaData))
	print(screeplot(pcaData, type = "lines"))
	dev.off()
	
	# Let's make now a biplot that shows only DE genes
	# Set up symbols
	pch.group<-c()
	count<-0
	donespecimen<-c()
	
	if (!is.null(rld$specimen)){
		for(specimen in rld$specimen){
		if(specimen %in% donespecimen){
		pch.group<-c(pch.group,pch.group[donespecimen==specimen])
		} else{
		count<-count+1
		pch.group<-c(pch.group,count)
		}
		donespecimen<-c(donespecimen,specimen)
		}
		pch.group = pch.group+14
	} else {
		pch.group=16
	}
	
	col.group<-as.character(rld$condition)
	col.group<-gsub("orange","orangered",col.group)
	col.group<-gsub("yellow","gold",col.group)
	if (any(col.group == 'belly')){
		col.group<-sub('belly','gray',col.group)
	}
	if (any(col.group == 'dewlap')){
		col.group<-sub('dewlap','salmon',col.group)
	}
	
	if (a=="intra"){
		col.group<-alpha(col.group,0.7)
	}
	
	# Plotting
	
	for (axes in seq(1,5,1)){
	
		pdf(file = paste(aligner,"deseq2",comparison,"PC",axes,"and",axes+1,"biplot.pdf", sep = "_"))
		# if (axes == 1){
#			print(plot(pcaData$x[,axes],pcaData$x[,axes+1], xlab=paste("PCA ",axes," (", round(s$importance[2]*100, 1), "%)", sep = ""), ylab=paste("PCA ",axes+1," (", round(s$importance[5]*100, 1), "%)", sep = ""), pch=pch.group, col="black", bg=col.group, cex=2, las=1, asp=1, xlim=c(-80,80), ylim=c(-80,80)))
#		} else if (axes == 3) {
			print(plot(pcaData$x[,axes],pcaData$x[,axes+1],
			xlab=paste("PCA ",axes," (", round(s$importance[3*(axes-1)+2]*100, 1), "%)", sep = ""), ylab=paste("PCA ",axes+1," (", round(s$importance[3*(axes-1)+5]*100, 1), "%)", sep = ""),
			pch=pch.group, col=col.group,
			cex=2, las=1, asp=1, xlim=c(-60,60), ylim=c(-60,60)))
			if (a=="intra"){
				legend("topright",pch=c(unique(pch.group-15),rep(15,2)),col=c(rep("gray",length(unique(rld$specimen))),unique(col.group)),legend=c(as.character(unique(rld$specimen)),unique(as.character(rld$condition))))
			} else {
				legend("topright",pch=pch.group,col=unique(col.group),legend=unique(as.character(rld$condition)))
			}
#		}
		# Grid
		print(abline(v=0,lty=2,col="grey50"))
		print(abline(h=0,lty=2,col="grey50"))
		
		# Labels
		# print(text(pcaData$x[,axes],pcaData$x[,axes+1], labels = rownames(pcaData$x), pos = 3,font = 2))
		
		# Arrows
		# We will need the list of DE genes here
		# Just scarb1
		# DEgenes<-"ENSACAG00000014729"
		# l.x<-pcaData$rotation[DEgenes,axes]*1000
		# l.y<-pcaData$rotation[DEgenes,axes+1]*1000
		# print(arrows(x0=0, x1=l.x, y0=0, y1=l.y, col = "red" , length=0.15, lwd = 0.15))

		# Label position
		# l.pos <- l.y # Create a vector of y axis coordinates
		# lo <- which(l.y < 0) # Get the variables on the bottom half of the plot
		# hi <- which(l.y > 0) # Get variables on the top half
		
		# Replace values in the vector
		# l.pos <- replace(l.pos, lo, "1")
		# l.pos <- replace(l.pos, hi, "3")
		# Variable labels
		# text(l.x, l.y, labels=names(l.x), col="red", pos=l.pos)
		# print(text(l.x, l.y, labels="SCARB1", col="red", pos=l.pos)) # Just Scarb1
		dev.off()
		
	}
}

plot_post<-function(res,dds,ddsshrink){
	# There is an expected decrease in the number of significantly DE genes, but still multiple exist
	# We can also look for changes in fold change (for example, instead of a fold change different from zero, we can look for fold changes different than log2=1.
	# resLFC1 <- results(dds, lfcThreshold=1)
	# summary(LFC1)
	# Now we can see that there are 10 genes with log2>=1, and 39 with log2<=-1, for a FDR of 0.1
	# Note that DESeq2 reports genes with counts = 0 as 'NA'
	# Now, let's look at our DE genes.
	# First, our top gene.
	print("Let's visualize our 'best' gene")
	tiff(filename = paste(aligner,"deseq2",comparison,"topgene.tiff", sep = "_"))
	topGene<-rownames(res)[which.min(res$padj)]
	print(plotCounts(dds,gene = topGene))
	dev.off()
	
	# To have a broad idea of the final distribution of the coefficients we can make a MA-plot (a Minus Average - plot ).
	# We will also shrink the logfold changes of the final results, as there is a tendency for genes with low read counts to have larger coefficient variance.
	print("Let's look at an MA plot of the data")
	tiff(filename = paste(aligner,"deseq2",comparison,"MAplot.tiff", sep = "_"))
	print(plotMA(res))
	dev.off()
	
	# We can also look for particular genes we might be interested in. For example, SCARB1
	# Here we are using the baseMane and log2FoldChange values to highlight scarb1 using the 'with' function
	
	tiff(filename = paste(aligner,"deseq2",comparison,"shrunk_MAplot.tiff", sep = "_"))
	print(plotMA(ddsshrink,  ylim = c(-2,2)))
	scarb1<-"CLA1"
	print(with(ddsshrink[scarb1,],{
	points(baseMean, log2FoldChange, col="dodgerblue", cex=2, lwd=2)
	text(baseMean, log2FoldChange, "CLA1" , pos=2, col="dodgerblue")
	}))

	dev.off()

}

deseq2_run<-function(samples,experimental_design,aligner,comparison,a){

	print("Import transcript to gene and gene count tables")
	tximport_run(aligner,samples)

	# Now, let's convert this data into DESeqDataSet format
	# BiocManager::install("DESeq2")
	
	print("Starting DESeq2")
	

	# And make a sample a sampleTable with the experimental design.
	if (a == "inter"){
		sampleTable<-data.frame(condition = experimental_design)
	} else {
		specimens<-sub("_.*$","",samples)
		sampleTable<-data.frame(condition = experimental_design, specimen = specimens)
	}
	
	print(sampleTable)
	rownames(sampleTable)<-colnames(gse$counts)

	print("Importing tximport data to DESeq2 format")
	if (a == "inter"){
		dds<-DESeqDataSetFromTximport(gse, sampleTable, ~condition)
	} else {
		dds<-DESeqDataSetFromTximport(gse, sampleTable, ~specimen + condition)
	}
	
	# Let's visualize our data.
	# First, let's dump all those zeroes and all the transcripts with low reads
	
	print("Number of genes in file")
	total.genes<-nrow(dds)
	print(total.genes)
	
	print("Number of genes post filtering for low reads")
	keep<-rowSums(counts(dds))>1
	dds<-dds[keep,]
	filtered.genes<-nrow(dds)
	print(filtered.genes)
	
	# Most samples still had at least one read mapped to them.
	# Recall that PCAs work best for data that are homoscedastic, and that RNAseq data tend to have increased variation with mean (i.e. it is heteroscedastic). We need to account for this through a transformation.
	# DESeq2 offers two transformations (VST and rlog) which deal with this expected increase in variance with read count.
	# The authors suggest performing rlog for smaller datasets, as we have.
	
	# Let's make a few pre-DE plots.
	
	print("Shrinkage of variance with the rlog approach")
	rld<-rlog(dds)
	head(assay(rld),3)
	
	# Let's look at the data, comparing it to a more standard log2 transformation
	
	# Let's start by estimating size factors, as we need to account for differences in depth of coverage between samples (already done in rlog transformation)
	
	print("Estimating Size Factors to normalize read counts across samples")
	dds <- estimateSizeFactors(dds)
	# Let's make a data frame for plotting
	
	print("Plot shrunken variances")
	df <- bind_rows(as_data_frame(log2(counts(dds, normalized=TRUE)[, 1:2]+1)) %>% mutate(transformation = "log2(x + 1)"), as_data_frame(assay(rld)[, 1:2]) %>% mutate(transformation = "rlog"))
	colnames(df)[1:2] <- c("x", "y")
	tiff(filename = paste(aligner,"deseq2",comparison,"rlog.tiff", sep = "_"))
	ggplot(df, aes(x = x, y = y)) + geom_hex(bins = 80) + coord_fixed() + facet_grid( . ~ transformation) 
	dev.off()

	# Notice how the rlog variation is less scattered closer to the origin.
	# Let's see if the distance between samples make sense, as we would expect given the tissue types we are working on.
	# We can simply calculate the Euclidean distance between the normalized data.
	print("Calculating Euclidean distances for plotting")
	sampleDists<-dist(t(assay(rld)))
	print(sampleDists)
	
	# And visualize it under a heatmap with the pheatmap package
	# install.packages("pheatmap")
	# install.packages("RColorBrewer")
	
	
	# Now, to run DESeq, since we have already set up the experimental design, all we need to do is:
	
	plot_pre(sampleDists,rld,dds)
	
	print("Once data visualization is done, we can run DESeq")
	dds<-DESeq(dds)

	# Let's check out the results. By simply using 'results' we will extract the log2 fold changes and the p values for the samples
	print("Check DESeq2 results in summarized fashion")
	res<-results(dds)
	# We can check out what information res has
	res.summary<-mcols(res, use.names = TRUE)

	# One can see that comparisons were made of yellow vs orange dewlaps
	# Let's check the summary
	print("Summary of run")
	run.summary<-summary(res)

	# We can see that there are 92 samples with LFC > 0, and 188 with LFC < 0 under a FDR of 0.1
	# We can be more stringent if we want to
	print("Results at FDR 0.05")
	res.05<-results(dds, alpha = 0.05)
	res.05.summary<-summary(res.05)

	# We can see in this MA-plot how there is wider variance for lower averages of normalized counts. Now, if we shrink our log fold change to account for such variation
	
	 # Bioconductor package
	resultsNames(dds) # We need to know the name of the contrast to be shrunk
	ddsshrink<-lfcShrink(dds,coef=resultsNames(dds)[2],type="apeglm")
	
	# And let's look at the results
	
	plot_post(res,dds,ddsshrink)
	
	# To look at our data, we can also check out the histogram of p values.

	# hist(ddsshrink$pvalue[ddsshrink$baseMean > 1], breaks = 0:20/20, col = "grey50", border = "white")
	# We can see from this plot that there are quite few significant results (relatively)
	# Lastly, let's make two files, one for all of the genes, and a second for only the differentially expressed genes at fdr < 0.1.
	
	write.csv(as.data.frame(res), file = paste(aligner,"deseq2",comparison,"full.csv", sep = "_"))
	
	resSig<-subset(res, padj < 0.1)
	write.csv(as.data.frame(resSig), file = paste(aligner,"deseq2",comparison,"sig.csv", sep = "_"))
	
}

# Now, let's run the program

# Let's set up the experimental design

# To extract the rows with this data, we make a vector with these values, and use sapply and which to extract them by row.
oy_inter<-c("10839_o","10846_o","10847_o","10841_y","10842_y","10844_y")
bo_inter<-c("10839_b","10842_b","10846_b","10840_o","10844_o","10847_o")
by_inter<-c("10839_b","10842_b","10846_b","10840_y","10841_y","10844_y")

bo_both<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10844_o","10846_o","10847_o")
by_both<-c("10839_b","10840_b","10842_b","10846_b","10839_y","10840_y","10841_y","10842_y","10844_y")
oy_both<-c("10839_o","10840_o","10844_o","10846_o","10847_o","10839_y","10841_y","10840_y","10842_y","10844_y")

# bd_all<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10841_y","10842_y","10844_y","10846_o","10847_o")
# oy_all<-c("10839_o","10840_o","10844_o","10846_o","10847_o","10839_y","10840_y","10841_y","10842_y","10844_y")

oy_intra<-c("10839_o","10840_o","10844_o","10839_y","10840_y","10844_y")
bo_intra<-c("10839_b","10840_b","10846_b","10839_o","10840_o","10846_o")
by_intra<-c("10839_b","10840_b","10842_b","10839_y","10840_y","10842_y")

oy_inter_design<-factor(rep(c("orange","yellow"), each = 3))
bo_inter_design<-factor(rep(c("belly","orange"), each = 3))
by_inter_design<-factor(rep(c("belly","yellow"), each = 3))

# all_design<-factor(c(rep("belly", each = 4,),rep("dewlap", each = 10)))
bo_both_design<-factor(c(rep("belly", each = 4),rep("orange",each = 5)))
by_both_design<-factor(c(rep("belly", each = 4),rep("yellow",each = 5)))
oy_both_design<-factor(c(rep("orange", each = 5),rep("yellow",each = 5)))


# bd_all_design<-factor(c(rep("belly", each = 4),rep("dewlap", each = 7)))
# oy_all_design<-factor(rep(c("orange","yellow"), each = 5))

oy_intra_design<-factor(rep(c("orange","yellow"), each = 3))
bo_intra_design<-factor(rep(c("belly","orange"), each = 3))
by_intra_design<-factor(rep(c("belly","yellow"), each = 3))
# bd_intra_design<-factor(c(rep("belly", each = 4),rep("dewlap", each = 4)))

oy_inter_comparison<-"inter_orange_yellow"
bo_inter_comparison<-"inter_belly_orange"
by_inter_comparison<-"inter_belly_yellow"

# oy_all_comparison<-"all_orange_yellow"
# bd_all_comparison<-"all_belly_dewlap"

oy_intra_comparison<-"intra_orange_yellow"
bo_intra_comparison<-"intra_belly_orange"
by_intra_comparison<-"intra_belly_yellow"
bo_both_comparison<-"both_belly_orange"
by_both_comparison<-"both_belly_yellow"
oy_both_comparison<-"both_orange_yellow"

# Here's the command

for (aligner in c("rsem","salmon","kallisto")){
	for (a in c("intra","inter")) {
		for (b in c("oy","bo","by")){
			samples<-get(paste0(b,"_",a))
			experimental_design<-get(paste0(b,"_",a,"_design"))
			aligner<-aligner
			comparison<-get(paste0(b,"_",a,"_comparison"))
		
			deseq2_run(samples,experimental_design,aligner,comparison,a)
		}
	}
}

```

And last, but surely not least, sleuth:

```R
# Install necessary packages
# if (!requireNamespace("BiocManager", quietly = TRUE))
# install.packages("BiocManager")
# BiocManager::install(version = "3.10")
# BiocManager::install("rhdf5")
# BiocManager::install("tximport")
# BiocManager::install("GenomicFeatures")
# install.packages("devtools") 
# library("devtools")
# devtools::install_github("pachterlab/sleuth")

# Set working directory
wd<-("/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/sleuth")
dewlap_directory<-("/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color")
# sma3s_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/sma3s"
annotation_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/ref_based"
setwd(wd)

# And check which files are in the folder, just to be sure.
list.files()

# Assign working directory to a variable so that bookkeeping is made easier

# Load the libraries you need.
library("sleuth")
library("tximport")
library("GenomicFeatures")

# Now, let's import the gtf or the tx2gene file. In this case, I made a tx2gene file by hand
# from the gff3 file that sma3s produced.
# annotation_path<-paste(dewlap_directory,"annotation/sma3s",sep = "/")
tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"), header = T)
design_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/edgeR"
colnames(tx2gene)<-c("target_id","gene")
head(tx2gene)

# Let's set up the experimental design

# To extract the rows with this data, we make a vector with these values, and use sapply and which to extract them by row.
oy_inter<-c("10839_o","10846_o","10847_o","10841_y","10842_y","10844_y")
bo_inter<-c("10839_b","10842_b","10846_b","10840_o","10844_o","10847_o")
by_inter<-c("10839_b","10842_b","10846_b","10840_y","10841_y","10844_y")

bo_both<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10844_o","10846_o","10847_o")
by_both<-c("10839_b","10840_b","10842_b","10846_b","10839_y","10840_y","10841_y","10842_y","10844_y")

# all<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10839_y","10840_o","10840_y","10841_y","10842_y","10844_o","10844_y","10846_o","10847_o")

# bd_all<-c("10839_b","10840_b","10842_b","10846_b","10839_o","10840_o","10841_y","10842_y","10844_y","10846_o","10847_o")
# oy_all<-c("10839_o","10840_o","10844_o","10846_o","10847_o","10839_y","10840_y","10841_y","10842_y","10844_y")

oy_intra<-c("10839_o","10840_o","10844_o","10839_y","10840_y","10844_y")
bo_intra<-c("10839_b","10840_b","10846_b","10839_o","10840_o","10846_o")
by_intra<-c("10839_b","10840_b","10842_b","10839_y","10840_y","10842_y")

oy_inter_design<-factor(rep(c("orange","yellow"), each = 3))
bo_inter_design<-factor(rep(c("belly","orange"), each = 3))
by_inter_design<-factor(rep(c("belly","yellow"), each = 3))

bo_both_design<-factor(c(rep("belly", each = 4),rep("orange",each = 5)))
by_both_design<-factor(c(rep("belly", each = 4),rep("yellow",each = 5)))

# all_design<-factor(c(rep("belly", each = 4,),rep("dewlap", each = 10)))

# bd_all_design<-factor(c(rep("belly", each = 4),rep("dewlap", each = 7)))
# oy_all_design<-factor(rep(c("orange","yellow"), each = 5))

oy_intra_design<-factor(rep(c("orange","yellow"), each = 3))
bo_intra_design<-factor(rep(c("belly","orange"), each = 3))
by_intra_design<-factor(rep(c("belly","yellow"), each = 3))
# bd_intra_design<-factor(c(rep("belly", each = 4),rep("dewlap", each = 4)))

oy_inter_comparison<-"inter_orange_yellow"
bo_inter_comparison<-"inter_belly_orange"
by_inter_comparison<-"inter_belly_yellow"

# oy_all_comparison<-"all_orange_yellow"
# bd_all_comparison<-"all_belly_dewlap"

oy_intra_comparison<-"intra_orange_yellow"
bo_intra_comparison<-"intra_belly_orange"
by_intra_comparison<-"intra_belly_yellow"

bo_both_comparison<-"both_belly_orange"
by_both_comparison<-"both_belly_yellow"

# Gse comparison

oy_inter_gse_comparison<-"inter_orange_yellow"
bo_inter_gse_comparison<-"inter_belly_orange"
by_inter_gse_comparison<-"inter_belly_yellow"
bo_both_gse_comparison<-"both_belly_orange"
by_both_gse_comparison<-"both_belly_yellow"

# oy_all_gse_comparison<-"all_orange_yellow"
# bd_all_gse_comparison<-"all_belly_dewlap"

oy_intra_gse_comparison<-"intra_orange_yellow"
bo_intra_gse_comparison<-"intra_belly_orange"
by_intra_gse_comparison<-"intra_belly_yellow"


tximport_run<-function(aligner,samples){

	print("Importing transcript to gene table")
	tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"), header = T)
	colnames(tx2gene)<-c("target_id","gene")
	print(head(tx2gene))
	assign("tx2gene",tx2gene, envir=globalenv())
	
	print("Import kallisto alignment and counts")
		
	# I will import the csv file with path and sample info.

	csvfile<-file.path(design_output,paste("sample_table_",aligner,".csv",sep =""))
	coldata <- read.csv(csvfile, stringsAsFactors=FALSE)
	
	print("Sub-setting data")
	coldata<-coldata[sapply(samples,function(x)which(coldata$sample==x)),]
	coldata$files<-paste(coldata$path,"abundance.h5",sep="/")
	files<-coldata$files
	names(files)<-paste0(coldata$sample)
	assign("coldata",coldata, envir=globalenv())
		
	# Let's check if the files look good and if they exist
	print("Checking if files from experimental design exist")
	file.exists(files)
		
	print("Importing transcripts and aggregating according to gene with tximport")
	gse<-tximport(files,type = aligner, tx2gene = tx2gene)
	assign("gse",gse, envir=globalenv())
	
}

plot_kallisto<-function(so){
	# Let's visualize PCA of the data using bot estimated counts and tpm
	print("Plot PCAs")
	for (axes in c(1,3)){
		tiff(filename = paste("kallisto_sleuth_",comparison,"_PCA_",axes,"_and_",axes+1,".tiff", sep = ""))
		print(plot_pca(so, pc_x =axes, pc_y = axes+1, units = 'est_counts', color_by = 'condition'))
		# plot_pca(so_yo_inter, units = 'tpm', color_by = 'condition')
		dev.off()
	}
	
	# We can also check which transcripts or genes are responsible for explaining most of the variation across PCs.
	print("Plot PCA loadings")
	tiff(filename = paste("kallisto_sleuth_",comparison,"_PCA_1_gene_load.tiff", sep = ""))
	print(plot_loadings(so,pc_input=1))
	
	dev.off()
	
	tiff(filename = paste("kallisto_sleuth_",comparison,"_PCA_2_gene_load.tiff", sep = ""))
	print(plot_loadings(so,pc_input=2))
	
	dev.off()

	tiff(filename = paste("kallisto_sleuth_",comparison,"_PCA_3_gene_load.tiff", sep = ""))
	print(plot_loadings(so,pc_input=3))
	
	dev.off()
	
	# We can visualize the relationship between technical and observed variance
	print("Plot technical vs biological variation")
	tiff(filename = paste("kallisto_sleuth",comparison,"variance.tiff", sep = "_"))
	print(plot_vars(so))
	
	dev.off()

	# We can look for the fit of the model and its shrinkage in mean-variance plots
	print("Make MA plot")
	tiff(filename = paste("kallisto_sleuth",comparison,"MA_plot.tiff", sep = "_"))
	print(plot_mean_var(so))
	
	dev.off()

	# And plot a heatmap using the Jensen-Shannon divergence
	print("Plot sample heatmap")
	tiff(filename = paste("kallisto_sleuth",comparison,"sample_heatmap.tiff", sep = "_"))
	print(plot_sample_heatmap(so))
	
	dev.off()
	
	# We can also make a volcano plot for the data
	
	print("Plot volcano")
	tiff(filename = paste("kallisto_sleuth",comparison,"volcano.tiff", sep = "_"))
		if (b == "oy") {
		# If we want to perform a wt test
		print(plot_volcano(so, 'conditionyellow'))
	} else if (b == "bo"){
		print(plot_volcano(so, 'conditionorange'))
	} else if (b == "by"){
		print(plot_volcano(so, 'conditionyellow'))
	}
	
	dev.off()

}

kallisto_run<-function(comparison,a,b,samples,gse_comparison,aligner){

	print("Let's import data from kallisto")
	# Specify where kallisto results are stored.
	kallisto_path<-paste(dewlap_directory,"expression/kallisto.ref",sep="/")
	sample_id<-dir(file.path(kallisto_path))

	# Make sure to have written down the experimental design in a tab separated file.
	# I will start by performing comparisons between orange and yellow dewlap expression
	# comparisons between specimens.
	print("Make a design matrix")
	design_path<-paste(dewlap_directory,"experimental_designs",sep="/")
	design<-read.table(file.path(design_path,paste(comparison,".txt",sep = "")), header = TRUE, stringsAsFactors = FALSE)

	# Now, let's append the directories to this table that is describing the experiment. This
	# column must be named path, and it must have the same length as your table, thus
	# you might need to subset your sample_id file.
	sample_id<-sample_id[!is.na(match(sample_id,design$sample))]

	# I will sort both vectors alphabetically so that they match
	print("Filter the matrix to keep only the samples that will be compared")
	design<-design[order(design$sample),]
	sample_id<-sort(sample_id)
	specimen<- sub("_[a-z].10840.orp.ref","",sub("kallisto.ref_","",sample_id))
	design<-dplyr::mutate(design,path = paste(kallisto_path,sample_id,sep="/"), specimen = specimen)
	print(design)

	# Now, let's make the sleuth object that will be used in the analysis
	print("Start preparing the sleuth object")
	so<-sleuth_prep(design, target_mapping = tx2gene, aggregation_column = 'gene', num_cores = 1)

	# Once the object has been made we can proceed with the sleuth analysis#
	# This process includes loading the data, estimate the parameters for the sleuth
	# response error measurement model, estimate parameters for the sleuth reduced model,
	# and perform differential analysis using the likelihood ratio
	# test.)
	
	print("Fit the sleuth model")
	
	if (a == "inter"){
			# To fit the full model:
		so<-sleuth_fit(so, ~condition, 'full')

		# Let's then fit the 'reduced' model.
		so<-sleuth_fit(so, ~1, 'reduced')

	} else {
		# To fit the full model:
		so<-sleuth_fit(so, ~specimen + condition, 'full')

		# Let's then fit the 'reduced' model.
		so<-sleuth_fit(so, ~specimen, 'reduced')

	}
	
	print("Perform statistical tests")
	
	# Lrt is performed in the same way
	so <- sleuth_lrt(so, 'reduced', 'full')

	if (b == "oy") {
		# If we want to perform a wt test
		so<-sleuth_wt(so, which_beta='conditionyellow',which_model='full')
	} else if (b == "bo"){
		so<-sleuth_wt(so, which_beta='conditionorange',which_model='full')
	}  else if (b == "by"){
		so<-sleuth_wt(so, which_beta='conditionyellow',which_model='full')
	}

	plot_kallisto(so)
	
	# Let's see if any loci are differentially expressed.
	# First, let's export all the results.
	# We can check differentially expressed genes with the aggregate results that sleuth produced
	print("Obtain spreadsheet with results for aggregated genes")
	so_g_lrt<-sleuth_results(so, 'reduced:full', 'lrt', show_all = TRUE)

	# Or transcript level results, which provide more detail
	print("Obtain spreadsheet with results for all transcripts")
	so_t_lrt <- sleuth_results(so, 'reduced:full', 'lrt', show_all = TRUE, pval_aggregate = FALSE)
	if (b == "oy") {
		so_t_wt <- sleuth_results(so, 'conditionyellow', 'wt', show_all = TRUE, pval_aggregate = FALSE)
	} else if (b == "bo") {
		so_t_wt <- sleuth_results(so, 'conditionorange', 'wt', show_all = TRUE, pval_aggregate = FALSE)
	} else if (b == "by") {
		so_t_wt <- sleuth_results(so, 'conditionyellow', 'wt', show_all = TRUE, pval_aggregate = FALSE)
	}

	# And check those genes with the lowest qvalues
	print("Obtain broad statistics for the data")
	
	# Let's extract all genes with FDR <= 0.01
	so_g_lrt_fdr_01<-so_g_lrt$target_id[so_g_lrt$qval<=0.1]
	# So we can get rid of NAs
	so_g_lrt_fdr_01<-so_g_lrt_fdr_01[!is.na(so_g_lrt_fdr_01)] 

	# And now the transcripts.

	so_t_lrt_fdr_01<-so_t_lrt$target_id[so_t_lrt$qval<=0.1]
	so_t_lrt_fdr_01<-so_t_lrt[!is.na(so_t_lrt)] 

	so_t_wt_fdr_01<-so_t_wt$target_id[so_t_wt$qval<=0.1]
	so_t_wt_fdr_01<-so_t_wt_fdr_01[!is.na(so_t_wt_fdr_01)] 
	
	print("Let's make a quick and dirty volcano plot")
	tiff(filename = paste("kallisto_sleuth",comparison,"volcano_rough.tiff", sep = "_"))
	print(plot(so_t_wt$b[!is.na(so_t_wt$b)],-log10(so_t_wt$qval[!is.na(so_t_wt$qval)])))
	sigqval <- so_t_wt$qval[!is.na(so_t_wt$qval)]  < 0.1
	points(so_t_wt$b[!is.na(so_t_wt$b)][sigqval], -log10(so_t_wt$qval[!is.na(so_t_wt$qval)][sigqval]), col="red")
	dev.off()

	# I can save the sleuth object to open it in my PC.
	# sleuth_save(so_yo_inter, "kallisto_sleuth_inter_orange_yellow")

	# Onto some plotting.
	# Genes first
	# We can now make a heatmap of the differentially expressed transcripts. First, I will obtain all transcripts that belong to the DE genes

	so_gt_lrt_fdr_01<-so$target_mapping$target_id[so$target_mapping$gene %in% so_g_lrt_fdr_01]
	
	print("Let's make a heatmap for the transcripts")
	tiff(filename = paste("kallisto_sleuth",comparison,"transcript_heatmap.tiff", sep = "_"))
	print(plot_transcript_heatmap(so,so_gt_lrt_fdr_01,units='est_counts'))
	dev.off()

	# Using the transcripts belonging to DE genes, we can check if these were either up or downregulated with the WT outputs, which provides a b score, a biased estimate of LFC
	so_t_wt_fdr_01_b_score<-so_t_wt[so_t_wt$target_id %in% so_gt_lrt_fdr_01,]
	so_t_wt_fdr_01_b_score<-na.omit(so_t_wt_fdr_01_b_score)

	# How many have b > 0
	nrow(so_t_wt_fdr_01_b_score[so_t_wt_fdr_01_b_score$b >= 0,])
	genes_up<-unique(so_t_wt_fdr_01_b_score[so_t_wt_fdr_01_b_score$b >= 0,]$gene)
	
	# b < 0
	nrow(so_t_wt_fdr_01_b_score[so_t_wt_fdr_01_b_score$b < 0,])
	genes_down<-unique(so_t_wt_fdr_01_b_score[so_t_wt_fdr_01_b_score$b <= 0,]$gene)

	# Are there any genes that had transcripts both up and down regulated?
	genes_up[genes_up %in% genes_down]
	
	# Thus, there are 32 DE genes, 7 of which show at least one transcript up and one down regulated, 23 down-regulated in yellow relative to orange, and 2 up-regulated.

	# Notice that first, if you're interested in a gene, you need to identify the transcripts to which that gene maps. For SCARB1

	so$target_mapping[so$target_mapping$gene=="CLA1",]
	
	# Let's now write the output csv files
	print("And let's write the csv files with DE genes")
	write.csv(so_g_lrt, file = paste("kallisto_sleuth",comparison,"full.csv", sep = "_"))

	so_g_lrt_sig<-na.omit(so_g_lrt[so_g_lrt$qval <= 0.1,])
	write.csv(so_g_lrt_sig, file = paste("kallisto_sleuth",comparison,"sig.csv", sep = "_"))
	
	# And since sleuth only provides beta values for transcripts, I will make a spreadsheet file with
	# the transcripts that are linked to significant genes
	write.csv(so_t_wt_fdr_01_b_score, file = paste("kallisto_sleuth",comparison,"sig_b_value.csv", sep = "_"))
	
	print("And save the sleuth object")
	sleuth_save(so,file = paste("kallisto_sleuth",comparison,"so", sep = "_"))

	# If we look at bootstrap replicates, we expect there to be low overlap between tissue types. It could happen that a given transcript is not present, simply because no reads mapped to it.
	# tiff(filename = paste("kallisto_sleuth",comparison,"SCARB1_T_10661_bootstrap.tiff", sep = "_"))
	# plot_bootstrap(obj=so,target_id="Transcript_10661")
	# dev.off()
	
	tximport_run(aligner,samples)
	
	# To calculate the log fold change we will use info from both gse and so
	
	if (b == "oy"){
		factors<-c(so$est_counts_sf[grepl("_o",names(so$est_counts_sf))],so$est_counts_sf[grepl("_y",names(so$est_counts_sf))])
		norm_gene<-factors*gse$counts
		gene_lfc<-as.data.frame(log(rowMeans(norm_gene[,ccolnames(norm_gene) %in% samples[grepl("_y",samples)]])/rowMeans(norm_gene[,colnames(norm_gene) %in% samples[grepl("_o",samples)]]), base =2))
		colnames(gene_lfc)<-paste("sleuth_tximport_lfc",gse_comparison,sep = "_")
	} else if (b == "bo") {
		factors<-c(so$est_counts_sf[grepl("_o",names(so$est_counts_sf))],so$est_counts_sf[!grepl("_o",names(so$est_counts_sf))])
		norm_gene<-factors*gse$counts
		gene_lfc<-as.data.frame(log(rowMeans(norm_gene[,colnames(norm_gene) %in% samples[!grepl("_o",samples)]])/rowMeans(norm_gene[,colnames(norm_gene) %in% samples[grepl("_o",samples)]]), base =2))
		colnames(gene_lfc)<-paste("sleuth_tximport_lfc",gse_comparison,sep = "_")
	} else if (b == "by") {
		factors<-c(so$est_counts_sf[grepl("_y",names(so$est_counts_sf))],so$est_counts_sf[!grepl("_y",names(so$est_counts_sf))])
		norm_gene<-factors*gse$counts
		gene_lfc<-as.data.frame(log(rowMeans(norm_gene[,colnames(norm_gene) %in% samples[!grepl("_y",samples)]])/rowMeans(norm_gene[,colnames(norm_gene) %in% samples[grepl("_y",samples)]]), base =2))
		colnames(gene_lfc)<-paste("sleuth_tximport_lfc",gse_comparison,sep = "_")
	}
	
	write.csv(gene_lfc, file = paste("kallisto_sleuth",gse_comparison,"tximport_lfc.csv", sep = "_"))
}


for (a in c("intra","inter")){
	for (b in c("oy","bo","by")){
	
		comparison<-get(paste0(b,"_",a,"_comparison"))
		gse_comparison<-get(paste0(b,"_",a,"_gse_comparison"))
		aligner="kallisto"
		samples<-get(paste0(b,"_",a))
		
		kallisto_run(comparison,a,b,samples,gse_comparison,aligner)
		so<-NULL
	}
}

```