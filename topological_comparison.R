
## First specify the packages of interest
packages <- c("BoolNet", "igraph")

## Now load or install & load all
package_check <- lapply(
  packages,
  FUN = function(x) {
    if (!require(x, character.only = TRUE)) {
      install.packages(x, dependencies = TRUE)
    }
    library(x, character.only = TRUE)
  }
)

#load both networks
model_v1 <- loadNetwork("nets\\levels032525.bnet.txt")
model_v2 <- loadNetwork("nets\\levels.bnet")

# Check that both networks have the same genes in the same order
genes_v1 <- model_v1$genes
genes_v2 <- model_v2$genes
if(identical(genes_v1, genes_v2)){
  print("The topologies can be compared")
}else{
  print("The gene lists are different")
}

# Extract the interaction list or build an edge list
# BoolNet provides a built-in wiring visualization helper, but you can build the igraph object manually:
edgelist <- data.frame()
additions <- 0
removals <- 0
for (i in 1:length(genes_v1)) {
  gene <- genes_v1[i]
  print(paste("gene:", as.character(gene)))
  inputs_v1 <- model_v1$interactions[[i]]$input
  inputs_v2 <- model_v2$interactions[[i]]$input
  # find the added regulators
  added <- setdiff(inputs_v2, inputs_v1)
  if(length(added) > 0){
    print("Added regulators")
    print(genes_v1[added])
    additions <- additions + length(added)
  }
  removed <- setdiff(inputs_v1, inputs_v2)
  if(length(removed) > 0){
    print("Removed regulators")
    print(genes_v1[removed])
    removals <- removals + length(removed)
  }
}

print(paste("Additions:", as.character(additions)))
print(paste("Removals:", as.character(removals)))






