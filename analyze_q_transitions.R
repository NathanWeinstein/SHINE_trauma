## First specify the packages of interest
packages <- c("BoolNet", "gt", "graphics", "grDevices")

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

# Load the network and tools
source("shine_functions.R")
load("trap_spaces.RData")

# The fields provide structure for the simulation results
fields <- c(
  "index",
  "jps",
  "bf", 
  "os", 
  "gd", 
  "ef",
  "pef"
)

### Transition from quiescent ECs to edema, endothelial dysfunction and glycocalyx damage
print("### Transition from quiescent ECs to edema, endothelial dysfunction and glycocalyx damage")

# These are the quiescent states
quiescent <- intersect(bf, ef)

# The characteristics of the quiescent states
quiescent_summary <- sum_attractors(quiescent, shine, attr_info)

# quiescent ECs affected by traumatic shock
quiescent_ts <- data.frame(matrix(ncol = 8, nrow = 0))


for(p in quiescent){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  # Add a high level of catecholamines
  qatr1["NE_b2"] <- 1
  # Add disturbed flow
  qatr1["SS_b1"] <- 0
  qatr1["SS_b2"] <- 1
  # Add hypoxia
  qatr1["HIF1"] <- 1
  startstate <- unlist(qatr1[1, ])
  attr_qatr1 <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1, 1)
  tsi <- sorting_hat(atri)
  obs <- c(
    "i" = p,
    "jps" = tsi$jps,
    "bf" = tsi$bf, 
    "os" = tsi$os, 
    "gd" = tsi$gd, 
    "ef" = tsi$ef,
    "pef" = tsi$pef
  )
  quiescent_ts <- rbind(quiescent_ts, obs)
}
colnames(quiescent_ts) <- fields

print("1) The effect of high catecholamines, disrupted flow and hypoxia:")
sqts <- colSums(quiescent_ts)/nrow(quiescent_ts)
print(sqts)
if(sqts['bf'] == 0 & sqts['ef'] == 0 & sqts['os'] == 1 & sqts['gd'] == 1){
  print("Is oxidative stress, glycocalyx damage, edema, and insufficient vasodilator production.")
}else{
  print(sqts)
}

# quiescent ECs affected by traumatic shock
quiescent_tsnh <- data.frame(matrix(ncol = 8, nrow = 0))

for(p in quiescent){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  # Add a high level of catecholamines
  qatr1["NE_b2"] <- 1
  # Add disturbed flow
  qatr1["SS_b1"] <- 0
  qatr1["SS_b2"] <- 1
  # No hypoxia
  qatr1["HIF1"] <- 0
  startstate <- unlist(qatr1[1, ])
  attr_qatr1 <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1, 1)
  tsi <- sorting_hat(atri)
  obs <- c(
    "i" = p,
    "jps" = tsi$jps,
    "bf" = tsi$bf, 
    "os" = tsi$os, 
    "gd" = tsi$gd, 
    "ef" = tsi$ef,
    "pef" = tsi$pef
  )
  quiescent_tsnh <- rbind(quiescent_tsnh, obs)
}
colnames(quiescent_tsnh) <- fields

print("1a) The effect of high catecholamines and disrupted flow without hypoxia:")
sqts <- colSums(quiescent_tsnh)/nrow(quiescent_tsnh)
print(sqts)
if(sqts['bf'] == 0 & sqts['ef'] == 0 & sqts['os'] == 1 & sqts['gd'] == 1){
  print("Is oxidative stress, glycocalyx damage, edema, and insufficient vasodilator production.")
}else{
  print(sqts)
}

# quiescent ECs affected by traumatic shock, absence of flow
quiescent_nf <- data.frame(matrix(ncol = 8, nrow = 0))
for(p in quiescent){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  # Add a high level of catecholamines
  qatr1["NE_b2"] <- 1
  # Add disturbed flow
  qatr1["SS_b1"] <- 0
  qatr1["SS_b2"] <- 0
  # Add hypoxia
  qatr1["HIF1"] <- 1
  startstate <- unlist(qatr1[1, ])
  attr_qatr1 <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1, 1)
  tsi <- sorting_hat(atri)
  obs <- c(
    "i" = p,
    "jps" = tsi$jps,
    "bf" = tsi$bf, 
    "os" = tsi$os, 
    "gd" = tsi$gd, 
    "ef" = tsi$ef,
    "pef" = tsi$pef
  )
  quiescent_nf <- rbind(quiescent_nf, obs)
}
colnames(quiescent_nf) <- fields

print("1a) The effect of high catecholamines, no flow and hypoxia:")
sqnf <- colSums(quiescent_nf)/nrow(quiescent_nf)
print(sqnf)
if(sqnf['bf'] == 0 & sqnf['ef'] == 0 & sqnf['os'] == 1 & sqts['gd'] == 1){
  print("Is oxidative stress, glycocalyx damage, edema, and insufficient vasodylator production.")
}else{
  print(sqnf)
}

# quiescent ECs exposed to high levels of catecholamines
quiescent_NE_b2 <- data.frame(matrix(ncol = 8, nrow = 0))

for(p in quiescent){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  qatr1NE <- qatr1
  # Add a high level of catecholamines
  qatr1NE["NE_b2"] <- 1
  # The order of the attrators can change from one run to the next
  startstate <- unlist(qatr1NE[1, ])
  attr_qatr1NE <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1NE, 1)
  tsi <- sorting_hat(atri)
  obs <- c(
    "i" = p,
    "jps" = tsi$jps,
    "bf" = tsi$bf, 
    "os" = tsi$os, 
    "gd" = tsi$gd, 
    "ef" = tsi$ef,
    "pef" = tsi$pef
  )
  quiescent_NE_b2 <- rbind(quiescent_NE_b2, obs)
}
colnames(quiescent_NE_b2) <- fields

print("2) The effect of high catecholamines on quiescent ECs:")
sqne <- colSums(quiescent_NE_b2)/nrow(quiescent_NE_b2)
print(sqne)
if(sqne['bf'] == 0){
  print("Is edema.")
}
if(sqne['ef'] == 0){
  print("Loss of vasodilator production")
}
if(sqne['gd'] == 1){
  print("Glycocalyx damage")
}

# quiescent ECs exposed to high levels of catecholamines and laminar flow
quiescent_NE_lf <- data.frame(matrix(ncol = 8, nrow = 0))

for(p in quiescent){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  # Add a high level of catecholamines
  qatr1["NE_b2"] <- 1
  # Add lamiar flow
  qatr1["SS_b1"] <- 1
  qatr1["SS_b2"] <- 0
  # The order of the attrators can change from one run to the next
  startstate <- unlist(qatr1[1, ])
  attr_qatr1 <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1, 1)
  tsi <- sorting_hat(atri)
  obs <- c(
    "i" = p,
    "jps" = tsi$jps,
    "bf" = tsi$bf, 
    "os" = tsi$os, 
    "gd" = tsi$gd, 
    "ef" = tsi$ef,
    "pef" = tsi$pef
  )
  quiescent_NE_lf <- rbind(quiescent_NE_lf, obs)
}
colnames(quiescent_NE_lf) <- fields

print("3) The effect of high catecholamines and laminar flow on quiescent ECs:")
sqnelf <- colSums(quiescent_NE_lf)/nrow(quiescent_NE_lf)
print(sqnelf)
if(sqnelf['bf'] == 0){
  print("Is edema, which would probably also lead to the loss of laminar flow.")
}
if(sqnelf['ef'] == 0){
  print("Loss of vasodilator production")
}
if(sqnelf['gd'] == 1){
  print("Glycocalyx damage")
}

# quiescent ECs just deprived of laminar flow
quiescent_nlf <- data.frame(matrix(ncol = 8, nrow = 0))

for(p in quiescent){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  # Remove lamiar flow
  qatr1["SS_b1"] <- 0
  # The order of the attrators can change from one run to the next
  startstate <- unlist(qatr1[1, ])
  attr_qatr1 <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1, 1)
  tsi <- sorting_hat(atri)
  obs <- c(
    "i" = p,
    "jps" = tsi$jps,
    "bf" = tsi$bf, 
    "os" = tsi$os, 
    "gd" = tsi$gd, 
    "ef" = tsi$ef,
    "pef" = tsi$pef
  )
  quiescent_nlf <- rbind(quiescent_nlf, obs)
}
colnames(quiescent_nlf) <- fields

print("4) The effect of a lack of laminar flow on quiescent ECs:")
sqnlf <- colSums(quiescent_nlf)/nrow(quiescent_nlf)
print(sqnlf)
if(sqnlf['bf'] == 0){
  print("Is edema.")
}
if(sqnlf['ef'] == 0){
  print("Loss of vasodilator production")
}
if(sqnlf['gd'] == 1){
  print("Glycocalyx damage")
}
if(sqnlf['bf'] > 0 & sqnlf['ef'] > 0 & sqnlf['gd'] < 1){
  print("Is not enough to cause the effects of traumatic shock.")
}

# perturb quiescent attractors to see their robustnes
# and understand where noise can lead
q_perturbation_results <- data.frame(matrix(ncol = 8, nrow = 0))
reps <- 10000
for(p in quiescent){
  p1 <- perturb_attractor(
    attr_info, # getAttractors(...)
    shine, # a network
    p, # number of the attractor in attr_info
    5, # the maximum number of molecules affected
    reps) # repetitions
  p1s <- colSums(p1$results[,2:ncol(p1$results)])/reps
  p1s["n"] <- p
  q_perturbation_results <- rbind(q_perturbation_results, p1s)
}

colnames(q_perturbation_results) <- names(p1s)
print(q_perturbation_results)
