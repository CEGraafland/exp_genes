###########################################################
# Topology evaluation E.coli genes
###########################################################
library(bnlearn)
library(igraph)
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/TFgenenames.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/edgelistRegulon.min.rda")

load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_1000_1050i.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_1550_1600i.rda")
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_struct/hciterations.ext/perm1/Ecv4B6.ext_hc1_3950_4000i.rda")
g <- Ecv4B6.ext_hc1_1000_1050i
g <- Ecv4B6.ext_hc1_1550_1600i
g <- Ecv4B6.ext_hc1_3950_4000i
moralg <- moral(g)
igraphg <- as.undirected(igraph.from.graphNEL(as.graphNEL(moralg)))
nodesg <- names(V(igraphg))

nodesg%in%TFgenenames
sum(nodesg%in%TFgenenames)
TFnodesg <- nodesg[nodesg%in%TFgenenames]
tfg <- subgraph(igraphg,TFnodesg)

lrps <- edgelistRegulon.min[which(edgelistRegulon.min[,1]=="lrp"),]
gregulon<- graph_from_edgelist(edgelistRegulon.min,directed = FALSE)
gregulon<- graph_from_edgelist(lrps,directed = FALSE)
# superhubs <- adjacent_vertices(gregulon, c("lrp","hns","fis","fnr","crp","arcA"))
incidents<- incident_edges(gregulon, c("lrp","hns","fis","fnr","crp","arcA"))
# c("lrp","hns","fis","fnr","crp","arcA")%in%names(V(gregulon))


vi <- which(names(V(gregulon))%in%names(V(igraphg))==TRUE)
refnet <- subgraph(gregulon,vi)
vi.tf <- which(names(V(refnet))%in%TFnodesg)
# tfrefnet1 <- subgraph(refnet,vi.tf)
tfrefnet1 <- refnet

names(V(tfg))%in%names(V(tfrefnet1))
names(V(tfg)[!names(V(tfg))%in%names(V(tfrefnet1))])

tfrefnet <- add_vertices(tfrefnet1,1, attr = list(name = names(V(tfg)[!names(V(tfg))%in%names(V(tfrefnet1))])))

V(tfrefnet)[degree(tfrefnet)==0]$col <- NA
V(tfrefnet)[degree(tfrefnet)!=0]$col <- "grey"
V(tfrefnet)[degree(tfrefnet)==0]$shape <- "none"
V(tfrefnet)[degree(tfrefnet)!=0]$shape <- "circle"

V(tfg)[degree(tfg)==0]$col <- NA
V(tfg)[degree(tfg)!=0]$col <- "grey"
V(tfg)[degree(tfg)==0]$shape <- "none"
V(tfg)[degree(tfg)!=0]$shape <- "circle"
par(mfrow = c(1,2))

plot(tfrefnet, layout = layout_on_grid(tfrefnet),vertex.color = V(tfrefnet)$col,shape = V(tfrefnet)$shape)
permut <- unlist(sapply(names(V(tfg)), function(x)which(names(V(tfrefnet))==x)))
tfg.p <- permute(tfg,permut)
plot(tfg.p,layout = layout_on_grid(tfrefnet),vertex.color = V(tfg.p)$col,shape = V(tfg.p)$shape)
dev.off()
edgelistRegulon.min
grep("crp",edgelistRegulon.min[,1])



load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/Data/Ecoli_glasso/corECV4B6.ext.pearson/ECV4B6.ext_glasso_3618_rho_0.76.rda")
gl <- ECV4B6.ext_glasso_3618_rho_0.76
load("/oceano/gmeteo/WORK/lisette/Trabajo/R_practice/exp_genes/results/dataEcv4B6.ext.rda")
scaledEcv4B6.ext<- data.frame(scale(dataEcv4B6.ext))
corEcv4B6.ext <- cor(scaledEcv4B6.ext)

setnames  <-function(x) {y <-x$wi;colnames(y)<-colnames(corEcv4B6.ext);return(y)}
gl_pmat <- setnames(gl)
gl_igraph <- graph_from_adjacency_matrix(gl_pmat,mode = "undirected",weighted = "precision",diag = FALSE,add.colnames = NULL)
plot(gl_igraph)
