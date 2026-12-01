# A figure caption that contains a double quote can break the figure in the rendered vignette.
# knitr puts the caption into the alt="..." text of the <img> tag. Newer versions of knitr write a quote there as &quot;,
# but some versions do not; then the tag ends at the first quote and the whole tag shows up as plain text in the HTML.
# So the captions of the vignette must not contain a double quote (use single quotes instead).
test_that("no figure caption of the vignette contains a double quote", {
  f <- system.file("doc", "BDR-introduction.Rmd", package = "BDR")        # installed package (vignette sources are in doc/)
  if (!nzchar(f)) f <- testthat::test_path("..", "..", "vignettes", "BDR-introduction.Rmd")  # source tree
  skip_if(!file.exists(f), "vignette source not found")
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  # fig.cap = "..." where the text may contain escaped quotes (\")
  hits <- regmatches(txt, gregexpr('fig\\.cap\\s*=\\s*"(?:[^"\\\\]|\\\\.)*"', txt, perl = TRUE))[[1]]
  expect_gt(length(hits), 10L)    # the search must find the captions (there are about twenty)
  caps <- vapply(hits, function(h) {
    lit <- sub('^fig\\.cap\\s*=\\s*', "", h)
    as.character(eval(parse(text = lit)))   # the caption as knitr receives it
  }, character(1))
  expect_false(any(grepl('"', caps, fixed = TRUE)),
               info = paste("captions with a double quote:", paste(substr(caps[grepl('"', caps, fixed = TRUE)], 1, 50), collapse = " | ")))
})
