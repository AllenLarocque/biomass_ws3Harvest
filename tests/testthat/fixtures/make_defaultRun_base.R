# Makes defaultRun_base.rds: the state a default toy run leaves, made with the module as it was
# before the writeDisturbanceTable / applyHarvest parameters (commit 91b87c9).
#
# Run from tests/testthat of a checkout of that commit, with helper-toyRun.R copied into it:
#   git worktree add /tmp/bwh-base 91b87c9
#   cp tests/testthat/helper-toyRun.R /tmp/bwh-base/tests/testthat/
#   (cd /tmp/bwh-base/tests/testthat && Rscript <this file> <path of fixtures/>)
args <- commandArgs(trailingOnly = TRUE)
library(data.table)
source("helper-ws3.R")      # declares the pinned ws3 before Python starts
source("helper-module.R")
source("helper-toyRun.R")
state <- toyRunState(toyRun())
stopifnot(sum(lengths(state$cuts)) > 0)
saveRDS(state, file.path(args[1], "defaultRun_base.rds"))
