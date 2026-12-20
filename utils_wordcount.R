# =============================================================================
# utils_wordcount.R — Main-text word count for the word-limited reports
#
# count_main_words() reads a .qmd source and counts the words of body prose
# between the markers
#     <!-- wordcount:start -->   and   <!-- wordcount:end -->
#
# Excluded (per the assignment rubric and the group's decision):
#   section headers, code chunks (R and Mermaid), tables (pipe tables and
#   table captions), figure/table captions (chunk options), citations and
#   cross-references, HTML comments, fenced-div markers, and anything outside
#   the markers (title block, references, sub-appendix, the word-count line).
# Inline R expressions are evaluated in `envir` so the count uses the numbers
# exactly as they appear in the rendered report.
# =============================================================================

count_main_words <- function(qmd, envir = parent.frame(),
                             start = "<!-- wordcount:start -->",
                             end   = "<!-- wordcount:end -->",
                             return_text = FALSE) {
  x <- readLines(qmd, warn = FALSE, encoding = "UTF-8")
  i <- which(trimws(x) == start)
  j <- which(trimws(x) == end)
  if (length(i) != 1 || length(j) != 1 || i >= j) {
    stop("Expected exactly one start and one end word-count marker in ", qmd, call. = FALSE)
  }
  x <- x[(i + 1):(j - 1)]

  # Fenced code blocks (```{r}, ```{mermaid}, ``` ... ```) including the fences
  fence  <- grepl("^\\s*(```|~~~)", x)
  inside <- (cumsum(fence) %% 2 == 1) | fence
  x <- x[!inside]

  # Headers, pipe tables, table captions (": ..."), fenced-div markers (":::")
  x <- x[!grepl("^\\s*#", x)]
  x <- x[!grepl("^\\s*\\|", x)]
  x <- x[!grepl("^\\s*:\\s", x)]
  x <- x[!grepl("^\\s*:::", x)]

  txt <- paste(x, collapse = "\n")
  txt <- gsub("<!--.*?-->", " ", txt, perl = TRUE)

  # Evaluate inline R so numbers are counted as rendered
  m <- gregexpr("`r ([^`]+)`", txt, perl = TRUE)
  inl <- regmatches(txt, m)[[1]]
  if (length(inl) > 0) {
    vals <- vapply(inl, function(e) {
      code <- sub("`$", "", sub("^`r ", "", e))
      paste(as.character(eval(parse(text = code), envir = envir)), collapse = " ")
    }, character(1))
    regmatches(txt, m) <- list(unname(vals))
  }

  txt <- gsub("\\[[^]]*@[^]]*\\]", " ", txt)                 # [@a; @b] citations
  txt <- gsub("@(fig|tbl|sec|eq)-[A-Za-z0-9_-]+", " ", txt)   # cross-references
  txt <- gsub("@[A-Za-z][A-Za-z0-9_:-]*", " ", txt)           # narrative citations
  txt <- gsub("!\\[[^]]*\\]\\([^)]*\\)", " ", txt)            # images
  txt <- gsub("\\[([^]]*)\\]\\([^)]*\\)", "\\1", txt)         # links: keep text
  txt <- gsub("\\$\\\\(geq|leq|pm|approx|times)\\$", " ", txt) # single-symbol maths ($\\geq$ etc.)
  txt <- gsub("[*`]", "", txt)                                # emphasis / code marks
  txt <- gsub("\\(\\s*\\)|\\(\\s*;\\s*\\)", " ", txt)         # empty brackets left behind

  tokens <- strsplit(txt, "\\s+")[[1]]
  tokens <- tokens[grepl("[[:alnum:]]", tokens)]
  if (return_text) return(list(n = length(tokens), tokens = tokens))
  length(tokens)
}
