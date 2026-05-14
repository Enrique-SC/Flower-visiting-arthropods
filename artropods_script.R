
###############################################################################################################################################################################################################
## Script to perform the analyses and figures from the paper: "Insights of flower-visiting arthropod diversity of Myrtillocactus geometrizans (Cactaceae) and its correlation with environmental differences"##
###############################################################################################################################################################################################################

#Libraries
library(vegan)
library(phyloseq)
library(microbiome)
library(tidyverse)
library(ggplot2)
library(ggsci)
library(MicrobiotaProcess)
library(ggvenn)
library(MoMAColors)
library(ggsci)
library(ggdendro)
library(geosphere)
library(ggpubr)

## Alpha diversity calculation - Hill numbers

# Abundance matrix 

tabla.sp<- read.csv("Base_Artropodos_Final.csv",header=T)
tabla.sp<- tabla.sp[2:183]

diversity.q <- iNEXT(tabla.sp, q = c(0,1,2), datatype="abundance")

div.df <- as.data.frame(diversity.q$AsyEst)
write.csv(div.df, "estimaciones.diversidades.csv", row.names = F)


#Rarefaction plots
curve.plot <-ggiNEXT(diversity.q, type=1, facet.var="Order.q")+facet_wrap(~Order.q, scales="free")
curve.plot

## Phyloseq object creation 

# Importing Msp, taxa and metadata dataframes. These include the 174 Msp that were identified at Family level

#Msp datadrame 
data <- read.csv("base_datos_final.csv",header = T,check.names = F)
data.div <- data[2:5]
otus <- data.div

#Taxonomic dataframe 
taxa <- read.csv("taxa_table.csv",header = T)
taxa.matrix <- as.matrix(taxa)

#Metadata dataframe
meta <- read.table("metadata.txt",sep = "\t",header = T)

#Phyloseq object creation

OTU = otu_table(otus, taxa_are_rows = TRUE)
TAX = phyloseq::tax_table(taxa.matrix)
physeq = merge_phyloseq(OTU, TAX)
sampledata = sample_data(data.frame(
  meta, stringsAsFactors=FALSE,row.names=sample_names(physeq)))

physeq.final = merge_phyloseq(physeq, sampledata)
physeq.final

physeq.final.fam <- physeq.final
tax_table(physeq.final.fam) <- phyloseq::tax_table(physeq.final.fam)[ , colnames(phyloseq::tax_table(physeq.final.fam)) %in% c("Family")]


###Taxonomic composition plots


phylum_colors <- c(
  "#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861","red","blue"
)


#Order level

rel.ord <- aggregate_top_taxa2(physeq.final.ord, top = 10, "Order")
rel.ord.comp <- microbiome::transform(rel.ord, "compositional")

plot.ord <- plot_composition(rel.ord.comp) +
  labs(x = "Samples", 
       y = " Relative abundance of Msp")+
  scale_fill_manual("Order",values=moma.colors("Klein"))+theme_classic()+
  theme(legend.title=element_text(size = 20, face="bold"), 
        legend.justification = "center", 
        legend.text=element_text(size=19),
        axis.text.x=element_text(size = 19, face = "bold", colour = "black", angle = 0, hjust = 0.5),
        axis.text.y=element_text(size = 16, colour = "black"),
        axis.title.x=element_blank(),
        axis.title.y=element_text(face = "bold",size = 21, colour = "black"))
plot.ord 

#Family level

rel.fam <- aggregate_top_taxa2(physeq.final.fam, top = 11, "Family")
rel.fam.comp <- microbiome::transform(rel.fam, "compositional")

plot.fam <- plot_composition(rel.fam.comp) +
  labs(x = "Samples", 
       y = " Relative abundance of Msp")+
  scale_fill_manual("Family",values = phylum_colors)+ theme_classic()+
  theme(legend.title=element_text(size = 20, face="bold"), 
        legend.justification = "center", 
        legend.text=element_text(size=19),
        axis.text.x=element_text(size = 19, face = "bold", colour = "black", angle = 0, hjust = 0.5),
        axis.text.y=element_text(size = 16, colour = "black"),
        axis.title.x=element_blank(),
        axis.title.y=element_text(face = "bold",size = 21, colour = "black"))
plot.fam 


### Relative abundance calculations

#Family level
ps.bac.sp <- aggregate_taxa(physeq.final.fam, "Family")
ps0.bac.sp <- transform_sample_counts(ps.bac.sp, function(x)100* x / sum(x))
ps1.bac.sp <- merge_samples(ps0.bac.sp, "sample")
ps2.bac.sp <- transform_sample_counts(ps1.bac.sp, function(x)100* x / sum(x))
ps3.bac.sp <- ps2.bac.sp
otu_table(ps3.bac.sp) <- t(otu_table(ps3.bac.sp)) # transpose the matrix otus !!!
OTUg.bac.sp <- otu_table(ps3.bac.sp)
TAXg.bac.sp <- phyloseq::tax_table(ps3.bac.sp)[,"Family"]
GTable.bac.sp <- merge(TAXg.bac.sp, OTUg.bac.sp, by=0, all=TRUE)
GTable.bac.sp$Row.names = NULL
GTable.bac.sp$Mean=rowMeans(GTable.bac.sp[,-c(1)], na.rm=TRUE)
GTable.bac.sp <- GTable.bac.sp[order(desc(GTable.bac.sp$Mean)),]
head(GTable.bac.sp)
View(GTable.bac.sp)


#Venn Diagrams

#Morphospecies (Msp) level
vennlist.msp <- get_vennlist(obj=physeq.final, factorNames="sample")
venn.msp<- ggvenn(vennlist.msp,
                  stroke_color=c("#D55E00", "#0072B2", "#CC78A6","#330066"),
                  fill_color = c("#D55E00", "#0072B2", "#CC78A6","#330066"),
                  fill_alpha = 0.1, stroke_size=2,
                  set_name_size = 10, text_size = 10) 
venn.msp


#Family level
agre.fam <- aggregate_taxa(physeq.final.fam, "Family")
colnames(physeq.final@tax_table)
physeq.final

vennlist.fam <- get_vennlist(obj=agre.fam, factorNames="sample")

venn.fam<- ggvenn(vennlist.fam,
                  stroke_color=c("#D55E00", "#0072B2", "#CC78A6","#330066"),
                  fill_color = c("#D55E00", "#0072B2", "#CC78A6","#330066"),
                  fill_alpha = 0.1, stroke_size=2,
                  set_name_size = 10, text_size = 10)
venn.fam

#Identifying Family taxa shared among localities 

set1 <- vennlist.fam$`1MMX`
set2 <- vennlist.fam$`2MSB`
set3 <- vennlist.fam$`3TMX`
set4 <- vennlist.fam$`4TSB`
shared_names <- intersect(intersect(set1, set2), intersect(set3, set4))
shared_names


#Principal Component Analysis - Environmental 


metadata.bio <- read.csv("Samples_biome_climate.csv")
row.names(metadata.bio) <- metadata.bio$sample_id
matrix.pca <- metadata.bio[4:22]
pca.env <- prcomp(matrix.pca, scale = T)
pca.ord.df <- as.data.frame(pca.env$x)
pca.ord.df$Locality <- metadata.bio$Locality

#Variance claculation and plotting

k <-  100*pca.env$sdev^2/sum(pca.env$sdev^2)
var_pc1 <- as.character(round(k[1], digits = 2))
var_pc2 <- as.character(round(k[2], digits = 2)) 
var_pc1 <- paste0("(", var_pc1, "%)")
var_pc2 <- paste0("(", var_pc2, "%)")

pc1 <- "PC1"
pc2 <- "PC2"
pca1_var <- paste(pc1, var_pc1)
pca2_var <- paste(pc2, var_pc2)

pca.loadings <- data.frame(variables = rownames(pca.env$rotation), pca.env$rotation)
head (pca.loadings)
pca.ord.df$Locality <- factor(pca.ord.df$Locality)


plotpca.env <- ggplot(pca.ord.df, aes(x=PC1, y=PC2, colour=Locality)) +
  geom_point(size=8, pch=21, colour="black", aes(fill=Locality),stroke=1)+
  scale_fill_manual(values=colors_ord) +
  theme_classic()+
  theme(legend.text = element_text(size = 17,face = "bold"),
        legend.title = element_text(size = 17),
        legend.position = "top",
        axis.text.y=element_text(colour = "black", size = 15),
        axis.text.x=element_text(colour = "black", size = 15),
        axis.title.y=element_text(face = "bold",colour = "black", size = 17),
        axis.title.x=element_text(face = "bold",colour = "black", size = 17))+
  geom_segment(data = pca.loadings, aes(x = 0, y = 0, xend = (PC1*3),
                                        yend = (PC2*3)), arrow = arrow(length = unit(1/2, "picas")),
               color = "black") +  annotate("text", x = (pca.loadings$PC1*3), y = (pca.loadings$PC2*3),
                                            label = pca.loadings$variables,size=6)
plotpca.env
plotpca.env <- plotpca.env + xlab(pca1_var) + ylab(pca2_var)
plotpca.env

#Variables associated with PC1 and PC2
loadings <- pca.env$rotation
print(loadings)

## Clustering analysis ##

#Scaling environmental data
env_scaled <- scale(matrix.pca)
env_scaled_t <- scale(t(matrix.pca))

#Calculating distance matrices

#Environmental

dist.env <- dist(env_scaled,method = "euclidean")

#Arthropod community 
dist.jac <- distance(physeq.final,method = "jaccard",binary=T)

#Clustering
hc <- hclust(dist.env, method = "ward.D2")
hc.jac <- hclust(dist.jac, method = "ward.D2")

#Ploting dendograms

hclust.plot<-ggdendrogram(hc, rotate = TRUE)+
  theme(legend.text = element_blank(),
        legend.title = element_blank(),
        axis.text.y=element_text(colour = "black", size = 14,face = "bold"),
        axis.text.x=element_text(colour = "black", size = 15,face = "bold"),
        axis.title.y=element_blank(),
        axis.title.x=element_blank())

hclust.jac.plot<-ggdendrogram(hc.jac, rotate = TRUE,horiz=T)+
  theme(legend.text = element_blank(),
        legend.title = element_blank(),
        axis.text.y=element_text(colour = "black", size = 14,face = "bold"),
        axis.text.x=element_text(colour = "black", size = 15,face = "bold"),
        axis.title.y=element_blank(),
        axis.title.x=element_blank())

fig5 <- ggarrange(hclust.plot, hclust.jac.plot, ncol=2, nrow = 1,
                   labels = c("A)","B)"), font.label = list(size = 15, face = "bold"),
                   common.legend = F)

#Mantel test
env_scaled <- scale(matrix.pca)
dist.env <- dist(env_scaled,method = "euclidean")
dist.jac <- distance(physeq.final,method = "jaccard",binary=T)
dist.bray <- distance(physeq.final,method = "bray")
dist.geo <-distm(cbind(metadata.bio$lon, metadata.bio$lat), fun =distHaversine)
dist.geo

dist.env <- as.matrix(dist.env)
dist.jac <- as.matrix(dist.jac)
dist.geo <- as.matrix(dist.geo)


partial.mtest.geo.jac <- vegan::mantel.partial(dist.env, dist.jac, dist.geo, permutations = 999)
partial.mtest.geo.jac
