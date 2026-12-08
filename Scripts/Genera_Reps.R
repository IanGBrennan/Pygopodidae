library(ape)

# function to choose a rep of a genus
generic.reps <- function(phy, genera=c("one","two")){
  reps <- NULL
  for(k in 1:length(genera)){
    if(length(grep(genera[[k]],phy$tip.label))==0){next}
    reps <- append(reps, phy$tip.label[grep(genera[[k]],phy$tip.label)][[1]])
  }
  return(reps)
}

# read in your gene trees
in.trees <- read.tree("/Users/ianbrennan/Desktop/Pygopodidae_TRIMMED/Cleaned_AllLoci_Trees/Pygopodidae_UCE.trees")

# set your focal genera
focal.genera <- c("Carphodactylidae",
                  "Ophidiocephalus",
                  "Pletholax",
                  "Lialis",
                  "Paradelma",
                  "Pygopus",
                  "Aprasia",
                  "Delma")

ptrees <- lapply(in.trees, function(x) drop.tip(x, setdiff(x$tip.label, generic.reps(phy=x,genera=focal.genera)))) 
ptrees <- ptrees[which(unlist(lapply(ptrees, function(x) length(x$tip.label)))>3)]


# loop across all the genera and all the trees and rename them
for(k in focal.genera){
  for(j in 1:length(ptrees)){
    ptrees[[j]]$tip.label[grep(k,ptrees[[j]]$tip.label)] <- k
  }
}

# change the class and write it to file
class(ptrees) <- "multiPhylo"
write.tree(ptrees, file="~/Desktop/Pygopodidae_UCE_Genera.trees")


# Now we can visualize the gene concordance factors
source('/Users/ianbrennan/My Drive/R.Analyses/Convenient Scripts/color.by.CF.R')

genera.tree <- read.tree('/Users/ianbrennan/Desktop/Pygopodidae_Genera_newick.tre')

color.by.CF(genera.tree, cf.file = "/Users/ianbrennan/Desktop/Pygo_UCE.cf.stat", 
            col.palette = "RdYlBu", legend = T, value.check = F,
            label.size = 0.5, CF = "gCF")


