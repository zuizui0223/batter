args <- commandArgs(trailingOnly=TRUE)
year <- as.integer(args[[1]])
stopifnot(year %in% c(2016L,2022L))
dir.create("source_receipt",showWarnings=FALSE)
receipt <- list(release=year,status="START",source_commit="4780b0b45938daec3a792070e36300037223f093",
                package_version=as.character(packageVersion("predictsr")),R_version=R.version.string)
save_receipt <- function() jsonlite::write_json(receipt,"source_receipt/download.json",auto_unbox=TRUE,pretty=TRUE,null="null")
save_receipt()
tryCatch({
  stopifnot(receipt$package_version=="0.2.1")
  receipt$status <- "DICTIONARY"; save_receipt()
  dict <- predictsr::GetColumnDescriptions()
  stopifnot(is.data.frame(dict),nrow(dict)>0)
  write.csv(dict,"source_receipt/column_dictionary.csv",row.names=FALSE,na="")
  receipt$dictionary_rows <- nrow(dict)
  receipt$dictionary_sha256 <- digest::digest(file="source_receipt/column_dictionary.csv",algo="sha256")
  receipt$status <- "RELEASE";save_receipt()
  d <- predictsr::GetPredictsData(extract=year)
  stopifnot(is.data.frame(d))
  receipt$rows <- nrow(d)
  receipt$schema <- as.list(vapply(d,function(x) paste(class(x),collapse="|"),character(1)))
  expected <- if(year==2016) 3278056L else 1040752L
  receipt$expected_rows <- expected;save_receipt()
  stopifnot(nrow(d)==expected)
  # Serialized returned table checksum (not original distributed bytes).
  receipt$returned_object_sha256 <- digest::digest(d,algo="sha256",serialize=TRUE)
  n <- tolower(gsub("[^A-Za-z0-9]","",names(d)))
  order_col <- names(d)[n %in% c("taxonorder","order","taxonomicorder","ordername")]
  receipt$order_field_candidates <- order_col; save_receipt()
  stopifnot(length(order_col)==1)
  o <- tolower(trimws(as.character(d[[order_col]])))
  keep <- !is.na(o)&o=="chiroptera"
  receipt$bat_rows <- sum(keep);receipt$order_field <- order_col
  b <- d[keep,,drop=FALSE];rm(d);gc()
  # Keep the bat subset only in runner scratch. No raw site output is uploaded.
  stopifnot(nrow(b)>0)
  write.csv(b,"bat_extract.csv",row.names=FALSE,na="")
  receipt$bat_extract_sha256 <- digest::digest(file="bat_extract.csv",algo="sha256")
  receipt$status <- "EXTRACT_COMPLETE";save_receipt()
}, error=function(e) {
  receipt$failed_at <<- receipt$status
  receipt$status <<- "STOP"
  receipt$error_type <<- class(e)[1]
  # Do not log signed URLs or download tokens from third-party errors.
  save_receipt()
  quit(status=1)
})
