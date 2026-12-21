# Rscript --vanilla workbook.R [tables_directory] [output_file]
args <- commandArgs(TRUE)
src <- if (length(args)) args[1] else "result/tables"
out <- if (length(args) >= 2) args[2] else "result/Supplementary_tables.xlsx"
read_tab <- function(path) read.delim(path, check.names=FALSE, quote="",
    comment.char="", fileEncoding="UTF-8", stringsAsFactors=FALSE)
index <- read_tab("worksheets.tsv")
files <- list.files(src, pattern="[.]tsv$")
keys <- sub("[.]tsv$", "", files)
missing <- setdiff(index$worksheet, keys)
optional <- c("S25_agreement","S26_rating_counts")
stopifnot(!anyDuplicated(index$worksheet), all(keys %in% index$worksheet),
          !length(missing) || setequal(missing, optional))
index <- index[match(keys,index$worksheet),]
tables <- setNames(lapply(file.path(src,files),read_tab), keys)
index$records <- vapply(tables,nrow,integer(1))
index$fields <- vapply(tables,ncol,integer(1))
definitions <- data.frame(
  term=c("AP","Strict","p","q","RV","CV","object","sound","mean_gap_r2_r1","paired19","all20","NA"),
  definition=c("Abundance profile identifier, not a confirmed chemical identity",
    "Profiles passing technical and annotation filters","Unadjusted probability",
    "Benjamini-Hochberg adjusted P value within the stated family",
    "Similarity of sample configurations","Cross-validation, or coefficient of variation in QC",
    "Umbrella test","Noise test","Average score of rater 2 minus average score of rater 1",
    "Dogs with both assays","All assessed dogs","Missing or inapplicable"))
writexl::write_xlsx(c(list(Index=index,Definitions=definitions),tables),path=out)
message("Wrote ",length(tables)," tables to ",out)

