args <- commandArgs(trailingOnly=TRUE)
dir.create("taxonomy_receipt",showWarnings=FALSE)
r <- list(status="START",release=2022,source_commit="4780b0b45938daec3a792070e36300037223f093")
save <- function() jsonlite::write_json(r,"taxonomy_receipt/result.json",auto_unbox=TRUE,pretty=TRUE,null="null")
norm <- function(x) tolower(trimws(as.character(x)))
bin <- function(x) gsub("[[:space:]]+","_",norm(x))
save()
tryCatch({
  stopifnot(as.character(packageVersion("predictsr"))=="0.2.1")
  path <- "phylacine/Data/Ranges/Spatial_metadata.csv"
  stopifnot(system2("git",c("-C","phylacine","rev-parse","HEAD"),stdout=TRUE)=="db6f0a5584ef5b0d899770d231476c6589cb16b8")
  stopifnot(system2("git",c("-C","phylacine","hash-object","Data/Ranges/Spatial_metadata.csv"),stdout=TRUE)=="f2538374945f602f7c148d1a534be491895cd6e1")
  m <- read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
  m <- m[m[["Order.1.2"]]=="Chiroptera",]
  stopifnot(nrow(m)==1162)
  d <- predictsr::GetPredictsData(extract=2022)
  r$rows <- nrow(d)
  stopifnot(nrow(d)==1040752L)
  r$returned_object_sha256 <- digest::digest(d,algo="sha256",serialize=TRUE)
  stopifnot(r$returned_object_sha256=="873f842cb2beaaec61d87f6b8e38cf5c6563eb391a60dae9ca2363ea34593cfe")
  fields <- c("Order","Higher_taxon","Study_common_taxon","Family","Genus","Best_guess_binomial","Taxon")
  stopifnot(all(fields %in% names(d)))
  flags <- list(order=norm(d$Order) %in% "chiroptera",
     higher_taxon=norm(d$Higher_taxon) %in% "chiroptera",
     study_taxon=norm(d$Study_common_taxon) %in% "chiroptera",
     family=norm(d$Family) %in% unique(norm(m[["Family.1.2"]])),
     genus=norm(d$Genus) %in% unique(norm(m[["Genus.1.2"]])),
     binomial=bin(d$Best_guess_binomial) %in% bin(m[["Binomial.1.2"]]),
     taxon=bin(d$Taxon) %in% bin(m[["Binomial.1.2"]]))
  n <- norm(d$Order)
  r$order_blank_rows <- sum(is.na(n)|n=="")
  r$nonblank_order_values <- length(unique(n[!is.na(n)&n!=""]))
  r$flag_counts <- as.list(vapply(flags,sum,integer(1)))
  u <- Reduce("|",flags)
  r$candidate_union_rows <- sum(u)
  r$candidate_outside_order_rows <- sum(u&!flags$order)
  r$status <- "COMPLETE";save()
  cat("PREDICTS_2022_TAXONOMY ",jsonlite::toJSON(r,auto_unbox=TRUE),"\n",sep="")
},error=function(e){r$status <<- "STOP"; r$error_type <<- class(e)[1]; save();quit(status=1)})
