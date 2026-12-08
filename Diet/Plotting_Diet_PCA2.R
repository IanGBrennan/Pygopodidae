
setwd("/Users/ianbrennan/Documents/GitHub/Pygopodidae/Diet")

library(ggplot2)
library(dplyr)

################################################################################

# DATA PREPARATION

################################################################################

# start by identifying what sampling we've got

DATAFILE = "Squamata_Diets_Families.csv"
DATA.OLD = "/Users/ianbrennan/Documents/Science/Title_supplementary_Snake_Singularity/data/3.trait_preparation_diversification/dietModeling/diet.csv"
TREEFILE = "best_ultrametric_fulltree_ddBD_revision.tre"
NAMEMAP = "dietname-to-treename.csv"

names_map = read.csv(NAMEMAP, header=TRUE)
diet = read.csv(DATAFILE, header=TRUE)
diet.old = read.csv(DATA.OLD, header=T)
tree = ape::read.tree(TREEFILE)
alldat = read.csv('alldat.csv')

# add the treename to the diet dataframe
diet$treename = names_map[match(diet$predator, names_map[,1]), 2]

# remove any without a treename
diet <- subset(diet, !is.na(diet$treename))




################################################################################
# GENERATE GROUPS
################################################################################

source("innovate_elaborate.R")
alldat <- read.csv('alldat.csv')

# establish the groups of interest
snakes <- alldat[which(alldat[, 'Lizard_Snake_Pygopod'] == 1), 'treename']
snakes <- snakes[snakes %in% tree$tip.label]; snakes <- snakes[1:length(snakes)]

lizards <- alldat[which(alldat[, 'Lizard_Snake_Pygopod'] == 0), 'treename']
lizards <- lizards[lizards %in% tree$tip.label]

pygopod <- alldat[which(alldat[, 'Lizard_Snake_Pygopod'] == 2), 'treename']
pygopod <- pygopod[pygopod %in% tree$tip.label]

geckos <- alldat[which(alldat[, 'clade_Gekkota'] == 1), 'treename']
geckos <- geckos[geckos %in% tree$tip.label]

#nolimb <- alldat[which(alldat[, 'numberLimbs'] < 4), 'treename']
nolimb <- alldat[which(alldat[, 'numberDigits'] < 8), 'treename']
nolimb <- nolimb[nolimb %in% tree$tip.label]




################################################################################
# DIETARY NICHE BREADTH
################################################################################

# read in the tree from TEA24
tree <- ape::read.tree("best_ultrametric_fulltree_ddBD_revision.tre")

# read in our phylogenetically smoothed diet proportions
dpn <- read.csv("diet-proportions-phylo.csv", row.names=1)
dietProportions <- data.matrix(dpn)
# dietProportions <- log(sweep(dietProportions[,-31], 1, dietProportions[,31], "/")) # alr
dietProportionsStan <- data.frame(sweep(log(dietProportions), 1, rowMeans(log(dietProportions)))) # clr
dietProportionsStan$group <- "lizard"
dietProportionsStan[rownames(dietProportionsStan)%in%snakes,"group"] <- "snake"

# get dietary breadth as the inverse Simpson index
breadths <- data.frame(breadth = apply(dpn, 1, vegan::diversity, index="invsimpson"))
plot(density(breadths$breadth))
breadths$family <- sapply(rownames(breadths), function(x) alldat[which(alldat$treename==x),"family"])
breadths$lsp <- sapply(rownames(breadths), function(x) alldat[which(alldat$treename==x),"Lizard_Snake_Pygopod"])

# apply the morphological categories to the breadth data
breadth.cat <- rep("limbed lizard", nrow(breadths))
breadth.cat[rownames(breadths) %in% nolimb] <- "limbless lizard"
breadth.cat[rownames(breadths) %in% snakes] <- "snake"
breadth.cat[rownames(breadths) %in% pygopod] <- "pygopod"
breadths$group <- breadth.cat

# devtools::install_github('erocoar/gghalves')
library(gghalves)
#install.packages("see")
library(see)

# Compare median niche breadth across the four morphological groups
ggplot(data=breadths, aes(x=group, y=breadth, fill=group)) +
  geom_violinhalf(position = position_nudge(x = .2, y = 0), width=2, trim=T) +
  geom_jitter(alpha = 0.1, width = 0.15) +
  stat_summary(fun = "median", geom = "point", color = "blue", size = 3) +
  ylim(c(0,15)) +
  theme_classic() + theme(legend.position = "none")




################################################################################
# VISUALIZING DIETARY PCA
################################################################################

# use PCA to reduce dimensionality
dpn.pca = prcomp(dietProportionsStan[,1:32])
#plot.rotations(dpn.pca, plot=T, which.pca="prcomp")
#autoplot(dpn.pca, loadings=T, loadings.label=T)
dpn.x <- data.frame(dpn.pca$x)
# make the coarse split between "lizards" and "snakes"
dpn.x$group <- "lizard"; dpn.x[rownames(dpn.pca$x) %in% snakes,"group"] <- "snake"
# visualize PC1 x PC2 in the dietary data colored by lizard/snake
ggplot(dpn.x) + geom_point(aes(x=PC1, y=PC2, fill=group), shape=21, color="black", size=3) + theme_classic()
summary(dpn.pca)
biplot(dpn.pca)

# Split the groups more finely to visualize the four morphologies
ptCols <- rep('slateblue1', nrow(dpn.pca$x)) # limbed lizards
ptCols[rownames(dpn.pca$x) %in% snakes] <- 'coral2' # snakes
ptCols[rownames(dpn.pca$x) %in% geckos] <- 'goldenrod1' # limb reduced lizards
ptCols[rownames(dpn.pca$x) %in% pygopod] <- '#61cf61' # pygopods
dpn.x$colors <- ptCols

# plot the spread of diets following the color schemes above
ggplot(dpn.x) +
  geom_point(aes(x=PC1, y=PC2), fill=dpn.x$colors, shape=21, color="black", size=3) +
  theme_classic()




################################################################################
# PLOT FIGURE 3
################################################################################

library(patchwork)

limbs <- rep('limbed', nrow(dpn.x))
limbs[rownames(dpn.x) %in% nolimb] <- 'reduced'
limbs[rownames(dpn.x) %in% snakes] <- 'snake'
limbs[rownames(dpn.x) %in% pygopod] <- 'pygopod'
limbs[grep("Pygopus",rownames(dpn.x))] <- 'Pygopus'
limbs[grep("Aprasia",rownames(dpn.x))] <- 'Aprasia'
limbs[grep("Delma",rownames(dpn.x))] <- 'Delma'
limbs[grep("Pletholax",rownames(dpn.x))] <- 'Pletholax'
limbs[grep("Ophidiocephalus",rownames(dpn.x))] <- 'Ophidiocephalus'
limbs[grep("Lialis",rownames(dpn.x))] <- 'Lialis'
limbs[grep("Paradelma",rownames(dpn.x))] <- 'Paradelma'

dpn.x$limbs <- limbs

# separate plots per group (just to look at)
ggplot() +
  geom_point(data = transform(dpn.x, limbs = NULL), color = "grey85", aes(x=PC1, y=PC2)) +
  geom_point(data = dpn.x, aes(x=PC1, y=PC2, fill=limbs),size=3,shape=21) +
  facet_wrap(~limbs) + theme_bw() + theme(legend.position = "none")

# plot with the pygopods highlighted
plot.pygo <- ggplot() +
  geom_point(data = transform(dpn.x, limbs = NULL), color = "grey85", aes(x=PC1, y=PC2),size=2) +
  geom_point(data = dplyr::filter(dpn.x, limbs %in% c("Aprasia","Delma","Paradelma","Pletholax",
                                                      "Pygopus","Ophidicephalus","Lialis")), aes(x=PC1, y=PC2, fill=limbs),shape=21,size=4) +
  theme_bw() + theme(legend.position = "none")

# plot with the snakes highlighted
plot.snake <- ggplot() +
  geom_point(data = transform(dpn.x, limbs = NULL), color = "grey85", aes(x=PC1, y=PC2),size=2) +
  geom_point(data = dplyr::filter(dpn.x, limbs=="snake"), aes(x=PC1, y=PC2),shape=21,size=3,fill="darkBlue") +
  theme_bw() + theme(legend.position = "none")

# plot with the limbed lizards highlighted
plot.limbs <- ggplot() +
  geom_point(data = transform(dpn.x, limbs = NULL), color = "grey85", aes(x=PC1, y=PC2),size=2) +
  geom_point(data = dplyr::filter(dpn.x, limbs=="limbed"), aes(x=PC1, y=PC2, fill=Family),shape=21,size=3,fill="orange") +
  theme_bw() + theme(legend.position = "none")

# plot with the limb reduced lizards highlighted
plot.ll <- ggplot() +
  geom_point(data = transform(dpn.x, limbs = NULL), color = "grey85", aes(x=PC1, y=PC2),size=2) +
  geom_point(data = dplyr::filter(dpn.x, limbs=="reduced"), aes(x=PC1, y=PC2, fill=Family),shape=21,size=3,fill="lightBlue") +
  theme_bw() + theme(legend.position = "none")

# establish a plot layout
layout <- "
AAAABB
AAAACC
AAAADD
"
plot.pygo + plot.limbs + plot.ll + plot.snake + plot_layout(design=layout)

# if you'd like to see the space split up by family, look here
ggplot(dpn.x) +
  geom_point(aes(x=PC1, y=PC2, fill=Family), shape=21, color="black", size=3) +
  facet_wrap(~Family) +
  theme_classic() + theme(legend.position = "none")




################################################################################
# ESTIMATE DIETARY DISPARITY
################################################################################

# function to get the euclidean distance between two points
euclidean <- function(a, b) sqrt(sum((a - b)^2))

# apply family names to the PCA data
families <- unique(alldat$family)
dpn.x$Family <- sapply(rownames(dpn.x), function(x) alldat[which(alldat$treename==x),"family"])

# estimate functional dietary diversity for each family with >3 species sampled
fd.fam <- NULL; pd.fam <- NULL
for(k in 1:length(families)){
  curr.fam <- dplyr::filter(dpn.x, Family == families[[k]])
  nsamps <- nrow(curr.fam)
  if(nsamps<3){next}
  curr.uni <- dplyr::distinct(curr.fam)
  curr.uni <- curr.uni[,1:31]
  if(nsamps<3){next}
  #euclidean(curr.uni[1,], curr.uni[2,])
  fd <- dispRity::func.div(curr.uni) # functional diversity
  fe <- dispRity::func.eve(curr.uni) # disparity
  pd <- dispRity::pairwise.dist(curr.uni); 
  pd.fam <- rbind(pd.fam, data.frame(family = families[[k]], pd = pd))
  pd <- mean(pd) # pairwise distance
  fd.fam <- rbind(fd.fam, data.frame(family=families[[k]],fd=fd,fe=fe,pd=pd,no.species=nsamps))
}

# Combine the dietary breadth and pairwise distance data
pair.breadth <- dplyr::full_join(family.breadth, fd.fam)

# visualize mean pairwise distance as a function of dietary breadth
library(ggrepel)
ggplot(pair.breadth, aes(x=mean, y=pd, color=family, label=family)) +
#  geom_text_repel() +
  geom_point() + xlab("mean breadth") + ylab("mean pairwise distance") +
  geom_text(hjust=0, vjust=0) +
  theme_classic() + theme(legend.position="none")

## REPORT
# Pygopod are just behind Varanids and Colubrids in showing the largest average pairwise distance in diets among squamate families
fd.fam[order(fd.fam$pd,decreasing=T),]
# but are not remarkable in functional diversity or functional evenness (as expected)
fd.fam[order(fd.fam$fd,decreasing=T),]
fd.fam[order(fd.fam$fe,decreasing=T),]

# get the variance for each family
pd.fam.var <- pd.fam %>%
  group_by(family) %>%
  summarise(pd.variance = var(pd))

# combine it with the mean pd
fd.fam <- full_join(fd.fam, pd.fam.var)

# run an anova across all families
pd.aov <- aov(pd ~ family, data=pd.fam)
pd.tukey <- TukeyHSD(pd.aov)
pygo.tukey <- data.frame(pd.tukey$family[grep("Pygopodidae",rownames(pd.tukey$family)),])
dplyr::filter(pygo.tukey, p.adj >= 0.05)

save(fd.fam, file="Data/PairwiseDistance_Table.RData")

bd.aov <- aov(breadth ~ family, breadths)
bd.tukey <- TukeyHSD(bd.aov)
pygo.bd.tukey <- data.frame(bd.tukey$family[grep("Pygopodidae",rownames(bd.tukey$family)),])


################################################################################
# DIETARY RATES AND SIMULATIONS
################################################################################

# trim the phylogenetic tree to match our diet data
match.tree <- drop.tip(tree, setdiff(tree$tip.label, rownames(dpn.x)))

# we are now going to estimate a background rate of dietary evolution
# excluding snakes (which appear to evolve at an elevated rate)
# start by dropping all the snake tips
nosnake.tree <- drop.clade(match.tree, tip=c("Anilios_nigrescens","Morelia_viridis"))
nosnake.tree <- drop.tip(nosnake.tree, "NA")
nsim <- 500 # set the number of simulations we want to do

# downsample the dietary proportions without snakes
nosnake.dPS <- subset(dietProportionsStan, rownames(dietProportionsStan)%in%nosnake.tree$tip.label)
nosnake.dPS <- subset(dpn, rownames(dpn)%in%nosnake.tree$tip.label)

# estimate the sigma (rate) and theta (ancestral value) for each diet category
# using a bounded Brownian Motion model (proportions limited between 0 and 1)
sigmas <- NULL; thetas <- NULL
for(k in 1:32){
  curr.fit <- bounded_bm(tree=nosnake.tree, x=setNames(nosnake.dPS[,k],rownames(nosnake.dPS)),lims=c(0,1),
             levs=200, parallel=T)
  sigmas <- append(sigmas, curr.fit$sigsq)
  thetas <- append(thetas, curr.fit$x0)
  print(k)
}

# now simulate 100 datasets based on the estimated sigma/theta values from above
all.sim.pca <- NULL
all.sim.tr <- NULL
for(y in 1:nsim){
  sims <- NULL
  for(k in 1:32){
    curr.sim <- phytools::fastBM(match.tree, a=thetas[[k]], sig2=sigmas[[k]], bounds=c(0,1))
    # need to standardize them??
    sims <- cbind(sims, curr.sim)
  }
  # translate estimates into proportions per row (NORMALIZE)
  sims <- prop.table(sims, margin=1)
  sims <- data.frame(sweep(log(sims), 1, rowMeans(log(sims)))) # clr
  colnames(sims) <- colnames(nosnake.dPS)[1:32]
  all.sim.tr[[y]] <- sims
  sim.pca <- data.frame(prcomp(sims)$x)
  all.sim.pca[[y]] <- sim.pca
  print(y)
}

# do the same process as before, getting pairwise distances for all families
# in each simulation to generate a null distribution
pd.df <- data.frame(family=families)
for(y in 1:nsim){
  pds <- NULL
  for(k in 1:length(families)){
    fam.names <- rownames(dplyr::filter(dpn.x, Family == families[[k]]))
    curr.fam <- all.sim.pca[[y]][rownames(all.sim.pca[[y]])%in%fam.names,]
    nsamps <- nrow(curr.fam)
    pd <- dispRity::pairwise.dist(curr.fam); pd <- mean(pd)
    pds <- append(pds, pd)
  }
  pd.df <- cbind(pd.df, pds)
}
#pd.df <- pd.df[complete.cases(pd.df),]
# extract the upper and lower quantiles
pd.qt <- data.frame(t(apply(pd.df[,2:(nsim+1)], 1, quantile, c(0.05,0.95),na.rm=T)))
colnames(pd.qt) <- c("lower","upper")
pd.qt <- cbind(family=families, pd.qt)

# add the simulated upper and lower quantiles to the empirical estimates
all.res <- dplyr::full_join(pd.qt,fd.fam); View(all.res)
all.res <- all.res[complete.cases(all.res),]

# generate a dataframe that specifies how the empirical clades match up
pd.res <- NULL
for(j in 1:nrow(all.res)){
  curr.res <- all.res[j,]
  if(curr.res$pd < curr.res$lower){pd.res<-append(pd.res,"lower");next}
  if(curr.res$pd > curr.res$upper){pd.res<-append(pd.res,"greater");next}
  if(curr.res$pd > curr.res$lower && curr.res$pd < curr.res$upper){pd.res<-append(pd.res,"expected")}
}
all.res$result <- pd.res
all.res$diff.upper <- all.res$pd - all.res$upper
View(all.res)

df$Species <- factor(df$Species, levels = rev(levels(df$Species)))
sort(factor(all.res$family, levels=rev(factor(all.res$family))))

# Visualize how empirical estimates of clades compare to the null expectations
ggplot(all.res) +
  geom_segment( aes(x=family, xend=family, y=lower, yend=upper), color="grey", lineend="round", lwd=2, alpha=0.75) +
  #geom_point( aes(x=family, y=lower), color="grey", size=2 ) +
  #geom_point( aes(x=family, y=upper), color="grey", size=2 ) +
  geom_point( aes(x=family, y=pd, color=result), size=4, alpha=0.75 ) +
  coord_flip() + theme_bw() + theme(legend.position="bottom")

