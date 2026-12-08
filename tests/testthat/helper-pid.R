# The pid of a process that has already exited, for the stale-lock test
dead_pid = function() {
  pid = system2("sh", c("-c", shQuote("true & echo $!")), stdout = TRUE)
  Sys.sleep(0.5)
  as.integer(pid)
}
