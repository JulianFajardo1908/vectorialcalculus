# Fix the message language for a test and restore it when the test ends.
local_lang <- function(lang = "en", env = parent.frame()) {
  old <- options(vectorialcalculus.lang = lang)
  do.call(on.exit, list(call("options", old), add = TRUE), envir = env)
  invisible(old)
}
