# Short git commit of the code that produced an output ("unknown" outside a git checkout),
# written next to each output with sessionInfo().
git_sha <- function() {
  sha <- tryCatch(suppressWarnings(system2("git", c("rev-parse", "--short", "HEAD"),
                                           stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  if (length(sha) == 1 && nzchar(sha)) sha else "unknown"
}
