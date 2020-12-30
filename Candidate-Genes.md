# From Differentially Expressed, to Candidate Genes

A fairly common consequence of differential expression analyses is that you will end up with a few dozens, or a few hundred 'differentially expressed' genes. Once again I used quotes here for 'differentially expressed' because what is and is not differentially expressed is arbitrarily defined by whatever p-value you picked - or if you are a bit more versed about implementing hundreds to thousands of tests, what ever false discovery rate you picked. As I mentioned in the differential expression page, differential expression software commonly show only partial overlap in the genes they identified as differentially expressed. This is because different software have slightly different ways to model the read counts and test the null hypothesis of no difference between treatments or groups. If you go through your list of results from the differential expression analysis you will most likely notice that quite a few genes were 'almost significant' in a program, say edgeR, and significant in a second one, say DESeq2. This is not unusual. The key thing, at least in my opinion, is that you see a consistent trend across approaches. Here's an example to depict what I mean. Let's suppose that you found that gene 'A' is significantly up-regulated in DESeq2 but not in edgeR. What I'd consider to be a sign of consistency, despite a lack of shared significance, would be a similar log fold change estimate across both approaches, and a similar p-value. So I'd argue that what we'd want to do here, is to use a statistical method that allows us to identify this 'trend' across the different approaches we implemented. I chose to use [Fisher's Combined Test](https://en.wikipedia.org/wiki/Fisher%27s_method) to do it.

Now, you might be asking yourself: what about all of those venn Diagrams that I see in manuscripts that perform differential expression analyses across more than one method? I chose not to use this approach exactly for the reasons I laid out in the previous paragraph: significance based on the p-value is arbitrary; genes that are not significantly differentially expressed in one method might be still be very close to being significantly differentially expressed in a second approach, and these genes would not have enough 'support' if we were to use a venn Diagram to pick those that are differentially expressed across an arbitrary number of methods.

So, to wrap up before I throw some code at you, here's what I ended up doing: 1) Run differential expression analyses using three software (DESeq2, edgeR and sleuth) across two experimental designs (paired and unpaired design); 2) Within each design, run Fisher's Combined Test, to identify which genes showed patterns consistent with differential expression across methods; 3) Cross reference the results from both designs, identifying genes that show signals consistent with differential expression across both designs, and checking if log fold changes estimates model by the programs within each design are consistent with each other. At the end of the process, I ended up with a list of a few hundred candidate genes that were differentially expressed in either or both comparisons, and that always showed consistent expression patterns.

Now, onto the code. Heads up that this code looks awful, and it was written in R. Also notice that after running Fisher's Combined Test I had to use a false discovery rate approach to arbitrarily pick a set of 'significant' genes.

```R
# Here I will use the outputs from DESeq2's run and edgeR's run with Salmon and that of kallisto + sleuth
# to obtain a set of best candidate genes for DE.

wd<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/shared"
deseq2_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/DESeq2"
sleuth_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/sleuth"
edgeR_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/de/edgeR"
# sma3s_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/sma3s"
annotation_output<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/annotation/ref_based"
go_path<-"/panfs/pfs.local/scratch/glor/p470d241/Dewlap_color/GO/GSEA"

setwd(wd)

# Load libraries

library("tximport")*
library("metaseqR")
library("dplyr")
library("plyr")
library("broom")
library("knitr")
library("Hmisc")
library("scatterplot3d")
library("car")
library("zoo")

# Check folders.

list.files(edgeR_output)
list.files(deseq2_output)
list.files(sleuth_output)

tx2gene<-read.table(paste(annotation_output,"A_dist_tx2_A_carol_08.tab",sep="/"), header = T, sep = "\t")
colnames(tx2gene)<-c("target_id","gene")
tx2gene<-as.data.frame(unique(tx2gene$gene))

# To extract the rows with this data, we make a vector with these values, and use sapply and which to extract them by row.
# Notice here that the characters are the names of my samples

oy_inter<-c("10839_o","10846_o","10847_o","10841_y","10842_y","10844_y")
bo_inter<-c("10839_b","10842_b","10846_b","10840_o","10844_o","10847_o")
by_inter<-c("10839_b","10842_b","10846_b","10840_y","10841_y","10844_y")

oy_intra<-c("10839_o","10840_o","10844_o","10839_y","10840_y","10844_y")
bo_intra<-c("10839_b","10840_b","10846_b","10839_o","10840_o","10846_o")
by_intra<-c("10839_b","10840_b","10842_b","10839_y","10840_y","10842_y")

# Then, the experimental designs
oy_inter_design<-factor(rep(c("orange","yellow"), each = 3))
bo_inter_design<-factor(rep(c("belly","orange"), each = 3))
by_inter_design<-factor(rep(c("belly","yellow"), each = 3))

oy_intra_design<-factor(rep(c("orange","yellow"), each = 3))
bo_intra_design<-factor(rep(c("belly","orange"), each = 3))
by_intra_design<-factor(rep(c("belly","yellow"), each = 3))

# The type of comparison
oy_inter_comparison<-"inter_orange_yellow"
bo_inter_comparison<-"inter_belly_orange"
by_inter_comparison<-"inter_belly_yellow"

oy_intra_comparison<-"intra_orange_yellow"
bo_intra_comparison<-"intra_belly_orange"
by_intra_comparison<-"intra_belly_yellow"

# Now, onto the loop to run Fisher's combined for each comparison
for (b in c("oy","bo","by")){

	for (a in c("intra","inter")) {
	
		p_matrix<-as.data.frame(tx2gene)
		colnames(p_matrix)<-"gene_name"
		
		# I will import the outputs from each differential expression software and process them
		for (de_method in c("deseq2","edgeR","sleuth")){
		
			if (de_method == "sleuth"){
			
				samples<-get(paste0(b,"_",a))
				experimental_design<-get(paste0(b,"_",a,"_design"))
				aligner<-"kallisto"
				comparison<-get(paste0(b,"_",a,"_comparison"))
				
			} else {
			
				samples<-get(paste0(b,"_",a))
				experimental_design<-get(paste0(b,"_",a,"_design"))
				aligner<-"salmon"
				comparison<-get(paste0(b,"_",a,"_comparison"))
				
			}
			
			if ( de_method == "edgeR") {
				full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,comparison,"lrt_full.csv", sep = "_"), sep = "/"))
			} else if ( de_method == "deseq2" ) {
				full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,comparison,"full.csv", sep = "_"), sep = "/"))
			} else {
				full_table<-read.table(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,comparison,"full.csv", sep = "_"), sep = "/"), sep=",", header = TRUE)
				full_table<-full_table[,-1]
			}
			
			name_pvalue<-full_table[,c(1,ncol(full_table))]
			colnames(name_pvalue)<-c("gene_name",paste("padj",de_method,sep="_"))
			print(head(name_pvalue))
		
			p_matrix<-merge(p_matrix,name_pvalue, by = 1) 
		}
		
		# Then, I will concatenate all of these results and run Fisher's Combined test (or Fisher's Method) on the p-values
		cat_matrix<-cbind(p_matrix[,c(2:4)])
		cat_matrix$padj_sleuth<-as.numeric(as.character(cat_matrix$padj_sleuth))
		fisher_out<-fisher.method(cat_matrix)
		rownames(fisher_out)<-p_matrix$gene_name
		fisher_out<-fisher_out[complete.cases(fisher_out),]
		# Lastly', I'll export the results
		write.table(fisher_out,paste("fisher",comparison,"full.csv", sep = "_"), sep = "\t")
	}
}
```

With this ugly code, I now have for each experimental design a compilation of genewise p-values that use information from the DESeq2, edgeR and sleuth approaches.

Then, I was interested in seeing if genewise log fold change estimates were consistent across experimental designs.

```R

# For these experimental design comparisons I will also make correlation plots (scatterplots, really) across
# all genes

setwd(go_path)

flattenCorrMatrix <- function(cormat, pmat) {
  ut <- upper.tri(cormat)
  data.frame(
    row = rownames(cormat)[row(cormat)[ut]],
    column = rownames(cormat)[col(cormat)[ut]],
    cor  =(cormat)[ut],
    p = pmat[ut]
    )
}

for (b in c("oy","bo","by")){
		
	for (de_method in c("deseq2","edgeR","sleuth")){
	
		lfc_df<-as.data.frame(tx2gene)
		colnames(lfc_df)<-"gene_name"

		intra_experimental_design<-get(paste0(b,"_","intra","_design"))
		inter_experimental_design<-get(paste0(b,"_","inter","_design"))
		intra_comparison<-get(paste0(b,"_","intra","_comparison"))
		inter_comparison<-get(paste0(b,"_","inter","_comparison"))
			
			
		if ( de_method == "edgeR") {
		
			aligner<-"salmon"
			intra_full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,intra_comparison,"lrt_full.csv", sep = "_"), sep = "/"))
			intra_full_table<-intra_full_table[complete.cases(intra_full_table),]
			intra_sig_table<-intra_full_table[intra_full_table$FDR <= 0.05,]
			
			inter_full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,inter_comparison,"lrt_full.csv", sep = "_"), sep = "/"))
			inter_full_table<-inter_full_table[complete.cases(inter_full_table),]
			inter_sig_table<-inter_full_table[inter_full_table$FDR <= 0.05,]
			
			intra_name_lfc<-intra_full_table %>% select("X","logFC")
			inter_name_lfc<-inter_full_table %>% select("X","logFC")

			intra_name_sig_lfc<-intra_sig_table %>% select("X","logFC")
			inter_name_sig_lfc<-inter_sig_table %>% select("X","logFC")
			
		} else if ( de_method == "deseq2" ) {
			
			aligner<-"salmon"
			intra_full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,intra_comparison,"full.csv", sep = "_"), sep = "/"))
			intra_full_table<-intra_full_table[complete.cases(intra_full_table),]
			intra_sig_table<-intra_full_table[intra_full_table$padj <= 0.05,]
			
			inter_full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,inter_comparison,"full.csv", sep = "_"), sep = "/"))
			inter_full_table<-inter_full_table[complete.cases(inter_full_table),]
			inter_sig_table<-inter_full_table[inter_full_table$padj <= 0.05,]
			
			intra_name_lfc<-intra_full_table %>% select("X","log2FoldChange")
			inter_name_lfc<-inter_full_table %>% select("X","log2FoldChange")
			
			intra_name_sig_lfc<-intra_sig_table %>% select("X","log2FoldChange")
			inter_name_sig_lfc<-inter_sig_table %>% select("X","log2FoldChange")

			
		} else {
		
			aligner<-"kallisto"
			intra_full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,intra_comparison,"tximport_lfc.csv", sep = "_"), sep = "/"), header = TRUE, sep = ",")
			intra_full_table<-intra_full_table[,-1]
			inter_full_table<-read.csv(paste(get(paste(de_method,"output",sep="_")),paste(aligner,de_method,inter_comparison,"tximport_lfc.csv", sep = "_"), sep = "/"), header = TRUE, sep = ",")
			inter_full_table<-inter_full_table[,-1]
			
		}

		colnames(intra_name_lfc)<-c("gene_name",paste("lfc",de_method,"intra",sep="_"))
		colnames(inter_name_lfc)<-c("gene_name",paste("lfc",de_method,"inter",sep="_"))
		print(head(intra_name_lfc))
		print(head(inter_name_lfc))
		
		lfc_df<-merge(lfc_df,intra_name_lfc, by = 1)
		lfc_df<-merge(lfc_df,inter_name_lfc, by = 1)
		
		lfc_df<-lfc_df[order(lfc_df[,3]),] # I will sort based on interspecimen comparisons to perform a sliding window correlation calculation

		
		lfc_df_intra<-lfc_df %>% select(paste("lfc",de_method,"intra",sep="_"))
		lfc_df_intra[is.infinite(lfc_df_intra[,1])]<-NA
		
		lfc_df_inter<-lfc_df %>% select(paste("lfc",de_method,"inter",sep="_"))
		lfc_df_inter[is.infinite(lfc_df_inter[,1])]<-NA
		
		tiff(filename = paste(aligner,de_method,b,"full_shared.tiff", sep = "_"))
		scatterplot(lfc_df_inter[,1]~lfc_df_intra[,1],, xlab = colnames(lfc_df_intra), ylab = colnames(lfc_df_inter))
		dev.off()
		print("full")
		
		sliding_cor_r<-rollapply(lfc_df[,2:3], 1000, function(x) rcorr(x[,1],x[,2])$r[1,2], by.column = FALSE , by = 1000)
		print(sliding_cor_r)
		
		cor_result<-rcorr(lfc_df_inter[,1], lfc_df_intra[,1])
		print(cor_result$r[1,2])
		flat_cor_result<-flattenCorrMatrix(cor_result$r,cor_result$P)
		for (n_slides in seq(1,length(sliding_cor_r),1)) {
			flat_cor_result[,4+n_slides]<-sliding_cor_r[n_slides]
			colnames(flat_cor_result)[4+n_slides]<-paste("r_slide",n_slides,sep="_")
		}
		print(flat_cor_result)
		write.table(flat_cor_result,paste("lfc_correlation",de_method,b,"full.tab", sep = "_"), sep = "\t")
		
		union_sig<-unique(as.data.frame(c(as.character(intra_name_sig_lfc$X),as.character(inter_name_sig_lfc$X))))
		colnames(union_sig)<-c("gene_name")
		lfc_df_sig<-match_df(lfc_df,union_sig)
		lfc_df_sig_inter<-lfc_df_sig %>% select(paste("lfc",de_method,"inter",sep="_"))
		lfc_df_sig_intra<-lfc_df_sig %>% select(paste("lfc",de_method,"intra",sep="_"))
		
		tiff(filename = paste(aligner,de_method,b,"sig_shared.tiff", sep = "_"))
		scatterplot(lfc_df_sig_inter[,1]~lfc_df_sig_intra[,1],, xlab = colnames(lfc_df_sig_inter), ylab = colnames(lfc_df_sig_intra))
		dev.off()
		
		print("sig")
		cor_result<-rcorr(lfc_df_sig_inter[,1], lfc_df_sig_intra[,1])
		flat_cor_result<-flattenCorrMatrix(cor_result$r,cor_result$P)
		print(flat_cor_result)
		write.table(flat_cor_result,paste("lfc_correlation",de_method,b,"shared","full.tab", sep = "_"), sep = "\t")
		
		print("next dataset")

		
	}
		
}
```

Lastly, once again to look for consistency, I checked if the estimated genewise log fold changes were consistent within experimental design, across differential expression software.

```R
# I will also look for consistencies in log fold change across approaches

for (b in c("oy","bo","by")){
		
	lfc_df<-as.data.frame(tx2gene)
	colnames(lfc_df)<-"gene_name"

	intra_experimental_design<-get(paste0(b,"_","intra","_design"))
	inter_experimental_design<-get(paste0(b,"_","inter","_design"))
	intra_comparison<-get(paste0(b,"_","intra","_comparison"))
	inter_comparison<-get(paste0(b,"_","inter","_comparison"))
			
	aligner<-"salmon"
	intra_full_table_edgeR<-read.csv(paste(get(paste("edgeR","output",sep="_")),paste(aligner,"edgeR",intra_comparison,"lrt_full.csv", sep = "_"), sep = "/"))
	intra_full_table_edgeR<-intra_full_table_edgeR[complete.cases(intra_full_table_edgeR),]
		
	inter_full_table_edgeR<-read.csv(paste(get(paste("edgeR","output",sep="_")),paste(aligner,"edgeR",inter_comparison,"lrt_full.csv", sep = "_"), sep = "/"))
	inter_full_table_edgeR<-inter_full_table_edgeR[complete.cases(inter_full_table_edgeR),]
			
	intra_name_lfc_edgeR<-intra_full_table_edgeR %>% select("X","logFC")
	inter_name_lfc_edgeR<-inter_full_table_edgeR %>% select("X","logFC")

	aligner<-"salmon"
	intra_full_table_deseq2<-read.csv(paste(get(paste("deseq2","output",sep="_")),paste(aligner,"deseq2",intra_comparison,"full.csv", sep = "_"), sep = "/"))
	intra_full_table_deseq2<-intra_full_table_deseq2[complete.cases(intra_full_table_deseq2),]
			
	inter_full_table_deseq2<-read.csv(paste(get(paste("deseq2","output",sep="_")),paste(aligner,"deseq2",inter_comparison,"full.csv", sep = "_"), sep = "/"))
	inter_full_table_deseq2<-inter_full_table_deseq2[complete.cases(inter_full_table_deseq2),]
			
	intra_name_lfc_deseq2<-intra_full_table_deseq2 %>% select("X","log2FoldChange")
	inter_name_lfc_deseq2<-inter_full_table_deseq2 %>% select("X","log2FoldChange")
			
	aligner<-"kallisto"
	intra_full_table_sleuth<-read.csv(paste(get(paste("sleuth","output",sep="_")),paste(aligner,"sleuth",intra_comparison,"tximport_lfc.csv", sep = "_"), sep = "/"), header = TRUE, sep = ",")
	intra_full_table_sleuth<-intra_full_table_sleuth[-1,]
	inter_full_table_sleuth<-read.csv(paste(get(paste("sleuth","output",sep="_")),paste(aligner,"sleuth",inter_comparison,"tximport_lfc.csv", sep = "_"), sep = "/"), header = TRUE, sep = ",")
	inter_full_table_sleuth<-inter_full_table_sleuth[-1,]
			
	intra_merged_lfc<-merge(merge(intra_name_lfc_edgeR,intra_name_lfc_deseq2, by = 1), intra_full_table_sleuth , by = 1)
	colnames(intra_merged_lfc)<-c("genes","edgeR_LFC","deseq2_LFC","sleuth_LFC")
	rownames(intra_merged_lfc)<-intra_merged_lfc$genes
	intra_merged_lfc<-intra_merged_lfc[,2:4]
	intra_merged_lfc<-intra_merged_lfc[!is.infinite(rowSums(intra_merged_lfc)),]
	cor_intra<-rcorr(as.matrix(intra_merged_lfc))
	flat_cor_intra<-flattenCorrMatrix(cor_intra$r,cor_intra$P)
	flat_cor_intra[,1]<-gsub("LFC","LFC_intra",flat_cor_intra[,1])
	flat_cor_intra[,2]<-gsub("LFC","LFC_intra",flat_cor_intra[,2])
	
	inter_merged_lfc<-merge(merge(inter_name_lfc_edgeR,inter_name_lfc_deseq2, by = 1), inter_full_table_sleuth , by = 1)
	colnames(inter_merged_lfc)<-c("genes","edgeR_LFC","deseq2_LFC","sleuth_LFC")
	rownames(inter_merged_lfc)<-inter_merged_lfc$genes
	inter_merged_lfc<-inter_merged_lfc[,2:4]
	inter_merged_lfc<-inter_merged_lfc[!is.infinite(rowSums(inter_merged_lfc)),]
	cor_inter<-rcorr(as.matrix(inter_merged_lfc))
	flat_cor_inter<-flattenCorrMatrix(cor_inter$r,cor_inter$P)
	flat_cor_inter[,1]<-gsub("LFC","LFC_inter",flat_cor_inter[,1])
	flat_cor_inter[,2]<-gsub("LFC","LFC_inter",flat_cor_inter[,2])
	
	write.table(rbind(flat_cor_intra,flat_cor_inter), paste(b,"LFC_correlation.tab", sep = "_"),sep = "\t")
	
	pdf(file = paste(b,"cross_LFC.pdf", sep = "_"))
	scatterplot3d(as.matrix(intra_merged_lfc),highlight.3d=TRUE,type="h", main = "Intra")
	scatterplot3d(as.matrix(inter_merged_lfc),highlight.3d=TRUE,type="h", main = "Inter")
	dev.off()

}
```

After all of this is sad and done, and you obviously don't have to do all the sanity checks I did, you'll hopefully have a list of 'candidate' loci. For the publication, I furthered filtered these loci and kept only those that are known to be associated with pigment production of color cell development and maintenance. At the end of this process, I had 604 candidate genes.