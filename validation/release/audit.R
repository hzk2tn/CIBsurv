# Release metadata, documentation and source-tarball checks.
# Run from the repository root: Rscript validation/release/audit.R <tarball>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path to the source tarball")
desc <- read.dcf("DESCRIPTION")
stopifnot(desc[1, "Package"] == "CIBsurv", desc[1, "Version"] == "0.1.0",
          desc[1, "License"] == "GPL-3")
authors <- eval(parse(text = desc[1, "Authors@R"]))
stopifnot(length(authors) == 9L, sum(vapply(authors, function(x) "cre" %in% x$role, TRUE)) == 1L)
ns <- readLines("NAMESPACE", warn = FALSE)
exports <- sub("^export\\(([^)]+)\\)$", "\\1", grep("^export\\(", ns, value = TRUE))
rd <- lapply(list.files("man", pattern = "[.]Rd$", full.names = TRUE), tools::parse_Rd)
aliases <- unlist(lapply(rd, function(x) unlist(lapply(x, function(y)
  if (identical(attr(y, "Rd_tag"), "\\alias")) as.character(y) else NULL))))
stopifnot(length(exports) > 0, !length(setdiff(exports, aliases)))
for (name in exports) {
  page <- Filter(function(x) any(vapply(x, function(y)
    identical(attr(y, "Rd_tag"), "\\alias") && identical(as.character(y), name), TRUE)), rd)
  stopifnot(length(page) == 1L, any(vapply(page[[1]], function(y)
    identical(attr(y, "Rd_tag"), "\\examples"), TRUE)))
}
files <- utils::untar(args[1], list = TRUE)
stopifnot(!any(grepl("^CIBsurv/(validation|docs|[.]github|[.]git)(/|$)", files)),
          !any(grepl("^CIBsurv/(CRAN-READINESS|SUBMISSION-COMMENTS|cran-comments)[.]md$", files)),
          all(c("CIBsurv/DESCRIPTION", "CIBsurv/NEWS.md", "CIBsurv/NAMESPACE") %in% files))
cat(length(exports), "exports documented with examples; authors, maintainer, version and tarball exclusions verified\n")
