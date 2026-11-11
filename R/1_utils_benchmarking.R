# syntax timer <- makeTimer()
#' @export
makeTimer <- function(){
  timer <- new.env()
  timer$start_time <- NULL
  timer$running <- FALSE
  timer$stored <- list()
  class(timer) <- "Timer"
  timer
}
# syntax start(timer)
#' @export
start <- function(timer){
  timer$start_time <- Sys.time()
  timer$running <- TRUE
  invisible(timer)
}
# combo of the above two. Syntax timer <- makeTimer()
#' @export
makeStartTimer <- function(){
  timer <- makeTimer()
  start(timer)
  timer
}
# returns time elapsed since start; checkTime(timer)
#' @export
checkTimer <- function(timer){
  if(!timer$running) base::stop("Timer is not running.")
  as.numeric(difftime(Sys.time(), timer$start_time, units = "secs"))
}
# Add to stored times list
#' @export
storeTime <- function(timer){
  if(!timer$running) base::stop("Timer is not running.")
  t <- checkTime(timer)
  timer$stored[[length(timer$stored) + 1]] <- t
  invisible(t)
}
# both the above
#' @export
storeCheckTimer <- function(timer){
  if(!timer$running) base::stop("Timer is not running.")
  t <- checkTime(timer)
  timer$stored[[length(timer$stored) + 1]] <- t
  t
}
# return all stored times invisibly. print times under a heading that says "stored times"
#' @export
getStoredTimes <- function(timer){
  if(!timer$running) base::stop("Timer is not running.")
  cat("Stored times:\n")
  print(unlist(timer$stored))
  invisible(timer$stored)
}
# also return elapsed time since start invisibly. print time since start followed by words "since start"
# if there are stored times return a message saying "use ... to see stored times"
#' @export
stop <- function(timer){
  if(!timer$running) base::stop("Timer is not running.")
  elapsed <- checkTime(timer)
  timer$running <- FALSE
  cat(elapsed, "since start\n")
  if(length(timer$stored) > 0){
    message("use getStoredTimes(timer) to see stored times")
  }
  invisible(elapsed)
}
# clear stored, running flag to FALSE, act like a stopped stopwatch (errors as described in makeTimer)
#' @export
reset <- function(timer){
  timer$stored <- list()
  timer$running <- FALSE
  timer$start_time <- NULL
  invisible(timer)
}
# both the above
# return all stored times ending with total elapsed time upon stop invisibly
# if there are stored times print them as a list (ending with the elapsed time upon stop) under an appropriate header
#' @export
stopReset <- function(timer){
  if(!timer$running) base::stop("Timer is not running.")
  elapsed <- checkTime(timer)
  all_times <- c(timer$stored, list(elapsed))
  if(length(timer$stored) > 0){
    cat("Stored times (final entry is elapsed time upon stop):\n")
    print(unlist(all_times))
  }
  timer$stored <- list()
  timer$running <- FALSE
  timer$start_time <- NULL
  all_times
}
