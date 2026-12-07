## The arrival bounds are required, so every fit in the suite must state
## them.  Tests that are not themselves about the prior use the widest one
## the window allows -- arrival possible from `t0`, with a mean one
## `span/log(2)` later -- which is exactly the default the package carried
## before the bounds became compulsory.  So these tests exercise the same
## posterior they always did, they just say so out loud.
ictl <- function(d, ...) {
  dots <- list(...)
  if (is.null(dots$intro_t_min))  dots$intro_t_min  <- d$t0
  if (is.null(dots$intro_t_mean)) dots$intro_t_mean <- d$t0 + d$span / log(2)
  do.call(gc_control, dots)
}
