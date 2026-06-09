#Title-Plant-Gene-Expression-Analysis
#GOALS-#data import#data exploration#correlation analysis#PCA#hierarchial clustering#heatmaps#biological interpretation#github documentation
#create project folder
#create dataset in csv format
#create analysis script
#import dataset
gene_data <- read.csv("gene_expression.csv")
gene_data
#explore dataset
str(gene_data)
summary(gene_data)
#calculate mean expression
colMeans(gene_data[,2:6])
#correlation analysis
expr_data <- gene_data[,2:6]
expr_data
#correlation matrix
cor_matrix <- cor(expr_data)
cor_matrix
#save correlation matrix
write.csv(cor_matrix, "correlation_matrix.csv")
#correlation heatmap
library(pheatmap)
pheatmap(cor_matrix, main = "Gene Correlation Heatmap")
#save correlation heatmap
png("correlattion_heatmap.png")
pheatmap(cor_matrix, main = "Gene Correlation Heatmap")
dev.off()
#PCA analysis
pca_result <- prcomp(expr_data, scale. = TRUE)
summary(pca_result)
#PCA plot
plot(pca_result$x[,1], pca_result$x[,2], xlab = "PC1", ylab = "PC2", main = "PCA of Gene Expression", xlim = c(-3,4))
text(pca_result$x[,1], pca_result$x[,2], labels = gene_data$Treatment, pos = 4, offset = 0.8)
#save PCA plot
png("PCA_plot.png")
plot(pca_result$x[,1], pca_result$x[,2], xlab = "PC1", ylab = "PC2", main = "PCA of Gene Expression", xlim = c(-3,4))    
text(pca_result$x[,1], pca_result$x[,2], labels = gene_data$Treatment, pos = 4, offset = 0.8)
dev.off()
#hierarchial clustering 
distance_matrix <- dist(expr_data)
distance_matrix
cluster_result <- hclust(distance_matrix)
cluster_result
plot(cluster_result, main = "Treatment Clustering", xlab = "", sub = "")
#save dendrogram
png("dendrogram.png")
plot(cluster_result, main = "Treatment Clustering", xlab = "", sub = "")
dev.off()
#publication style clustered heatmap
library(pheatmap)
gene_matrix <- as.matrix(expr_data)
rownames(gene_matrix) <- gene_data$Treatment
pheatmap(gene_matrix, scale = "column", main = "Gene Expresion Heatmap")
png("clustered_heatmap.png")
pheatmap(gene_matrix, scale = "column", main = "Gene Expresion Heatmap")
dev.off()
