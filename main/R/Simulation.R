
############################## Simulation
library('SRTsim')
load(paste0(".../.RData")) 
example_count   <- count_sub
example_loc <- cbind(xy_coords, a[, 1])
simSRT  <- createSRT(count_in=example_count,loc_in =example_loc)
simSRT
set.seed(1)
simSRT2 <- srtsim_fit(simSRT,sim_schem="domain")
simSRT2 <- srtsim_count(simSRT2)

