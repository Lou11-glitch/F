library("clusterProfiler")
library("org.Hs.eg.db")
library("enrichplot")
library("ggplot2")

pvalueFilter=0.5    
adjPvalFilter=1     

colorSel="p.adjust"
if(adjPvalFilter>0.05){
  colorSel="pvalue"
}

setwd("")     
rt=read.csv("", header=T, sep=",", check.names=F)     

genes=unique(as.vector(rt[,"exposure"]))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=entrezIDs[!is.na(entrezIDs)]
gene=as.character(entrezIDs)

kk <- enrichKEGG(gene=gene, organism="hsa", pvalueCutoff=1, qvalueCutoff=1)


kk = setReadable(kk, 
                 OrgDb = "org.Hs.eg.db",   
                 keyType = "ENTREZID")      
KEGG=as.data.frame(kk)
KEGG = KEGG[grepl("signaling|immune|metabolism", KEGG$Description, ignore.case = TRUE), ]

KEGG=KEGG[(KEGG$pvalue<pvalueFilter & KEGG$p.adjust<adjPvalFilter),]
write.table(KEGG, file="KEGG.txt", sep="\t", quote=F, row.names = F)

showTerm=as.vector(KEGG[,"Description"])
if(length(showTerm)>30){
  showTerm=showTerm[1:30]
}

pdf(file="barplot.pdf", width=8, height=7)
barplot(kk, drop=TRUE, showCategory=showTerm, label_format=100, color=colorSel)
dev.off()

pdf(file="bubble.pdf", width=8, height=7)
dotplot(kk, showCategory=showTerm, orderBy="GeneRatio", label_format=100, color=colorSel)
dev.off()

pdf(file="cnetplot.pdf", width=17, height=10)
cnet=cnetplot(kk, circular=TRUE, showCategory=showTerm, colorEdge=TRUE)
print(cnet)
dev.off()


