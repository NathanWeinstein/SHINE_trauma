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
shine <- loadNetwork("nets\\levels032525.bnet.txt")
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



### Transition from ECs with edema, endothelial dysfunction and glycocalyx damage to quiescence
print("### Transition from ECs with edema, endothelial dysfunction and glycocalyx damage to quiescence")

# These are the shine states
shine_ecs <- intersect(gd, os)

# The characteristics of the quiescent states
shine_summary <- sum_attractors(shine_ecs, shine, attr_info)

# SHINE ECs affected in a proquiescent microenvironment
shine_qs <- data.frame(matrix(ncol = 8, nrow = 0))

for(p in shine_ecs){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  # Add lamiar flow
  qatr1["SS_b1"] <- 1
  qatr1["SS_b2"] <- 0
  # Add a normal level of catecholamine
  qatr1["NE_b1"] <- 1
  qatr1["NE_b2"] <- 0
  # Add WNT7a
  qatr1["WNT7a"] <- 1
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
  shine_qs <- rbind(shine_qs, obs)
}
colnames(shine_qs) <- fields

print("5) The effect of a laminar flow, normal catecholamine levels and WNT7a on shine ECs:")
sq <- colSums(shine_qs)/nrow(shine_qs)
if(sq['bf'] == 1){
  print("Normal barrier function.")
}
if(sq['ef'] == 1){
  print("Vasodilator production")
}
if(sq['gd'] == 0){
  print("Healthy glycocalyx")
}
if(sq['bf'] ==1 & sq['ef'] ==1 & sq['gd'] == 0){
  print("Is enough to transition from shine to quiescence.")
}else{
  print("Is not enough to transition from shine to quiescence.")
}

# SHINE ECs affected in a pro-quiescent microenvironment and normal calcium
s_qs_ca_b1 <- data.frame(matrix(ncol = 8, nrow = 0))


for(p in shine_ecs){
  # Get the states for the first quiescent attractor
  qatr1 <- getAttractorSequence(attr_info, p)
  print("p:")
  print(p)
  # Add lamiar flow
  qatr1["SS_b1"] <- 1
  qatr1["SS_b2"] <- 0
  # Add a normal level of catecholamine
  qatr1["NE_b1"] <- 1
  qatr1["NE_b2"] <- 0
  # Add WNT7a
  qatr1["WNT7a"] <- 1
  # Ensure normal calcium
  qatr1["Ca_b1"] <- 1
  qatr1["Ca_b2"] <- 0
  # calcium was not enough lets add RAC1 and RHOA
  qatr1["RAC1"] <- 1
  qatr1["RHOA"] <- 0
  # not even that was enough, perhaps MLC
  qatr1["MLC"] <- 0
  # Perhaps ANGII
  qatr1["ANGII"] <- 0
  # The order of the attrators can change from one run to the next
  startstate <- unlist(qatr1[1, ])
  print("startstate:")
  print(startstate)
  attr_qatr1 <- getAttractors(
    shine,
    type = "synchronous",
    method = "chosen",
    startStates = list(startstate)
  )
  atri <- getAttractorSequence(attr_qatr1, 1)
  print(atri)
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
  s_qs_ca_b1 <- rbind(s_qs_ca_b1, obs)
}
colnames(s_qs_ca_b1) <- fields

print("6) The effect of a laminar flow, normal catecholamine levels, WNT7a and normal calcium on shine ECs:")
sqca <- colSums(s_qs_ca_b1)/nrow(s_qs_ca_b1)
print(sqca)
if(sqca['bf'] == 1){
  print("Normal barrier function.")
}
if(sqca['ef'] == 1){
  print("Vasodilator production")
}
if(sqca['gd'] == 0){
  print("Healthy glycocalyx")
}
if(sqca['bf'] ==1 & sqca['ef'] ==1 & sqca['gd'] == 0){
  print("Is enough to transition from shine to quiescence.")
}else{
  print("Is not enough to transition from shine to quiescence.")
}

success <- list()
s_perturbation_results <- data.frame(matrix(ncol = 8, nrow = 0))
reps <- 100000
for(p in shine_ecs){
  p1 <- perturb_attractor(
    attr_info, # getAttractors(...)
    shine, # a network
    p, # number of the attractor in attr_info
    5, # the maximum number of molecules affected
    reps) # repetitions
  p1s <- colSums(p1$results[,2:ncol(p1$results)])
  quiescentp1 <- subset(p1$results, bf & ef)
  succesp1 <- quiescentp1[, "modified"]
  p1s["n"] <- p
  print(p1s)
  s_perturbation_results <- rbind(s_perturbation_results, p1s)
  success[[as.character(p)]] <- succesp1
}

colnames(s_perturbation_results) <- names(p1s)
print(s_perturbation_results)
shine_pr_mean <- colSums(s_perturbation_results)/800000

common_strings <- Reduce(intersect, success)

# 1. Make the character vectors contain only unique elements
char_elements <- sapply(success, unique)

# 2. Flatten into a single vector
all_strings <- unlist(char_elements)

# 3. Count frequencies and sort in descending order
string_counts <- sort(table(all_strings), decreasing = TRUE)

# 4. Display the top most frequent strings
print(string_counts[1:10])

two <- combinations_of_n_perturbations(
  attr_info, # getAttractors(...)
  shine, # a network
  shine_ecs, # list of attractors in attr_info (numeric)
  2, # the number of molecule activities affected smaller than 7
  tb = list(bf = TRUE, os = FALSE, gd = FALSE, ef = TRUE)# list that contains target bf os gd and ef activity
)
best_two <- two[two == max(two)]

three <- combinations_of_n_perturbations(
  attr_info, # getAttractors(...)
  shine, # a network
  shine_ecs, # list of attractors in attr_info (numeric)
  3, # the number of molecule activities affected smaller than 7
  tb = list(bf = TRUE, os = FALSE, gd = FALSE, ef = TRUE)# list that contains target bf os gd and ef activity
  )
best_three <- three[three == max(three)]
 
four <- combinations_of_n_perturbations(
   attr_info, # getAttractors(...)
   shine, # a network
   shine_ecs, # list of attractors in attr_info (numeric)
   4, # the number of molecule activities affected smaller than 7
   tb = list(bf = TRUE, os = FALSE, gd = FALSE, ef = TRUE)# list that contains target bf os gd and ef activity
)
best_four <- four[four == max(four)]

five <- combinations_of_n_perturbations(
  attr_info, # getAttractors(...)
  shine, # a network
  shine_ecs, # list of attractors in attr_info (numeric)
  5, # the number of molecule activities affected smaller than 7
  tb = list(bf = TRUE, os = FALSE, gd = FALSE, ef = TRUE)# list that contains target bf os gd and ef activity
)
best_five <- five[five == max(five)]
