# Extract only candidate bat-study rows from the verified BioTIME 2.0 public RDS.
# Temporary output stays inside runner; no raw observation upload.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- args[1]
meta <- read.csv(file.path(root,"biotime_v2_metadata_15April25.csv"),check.names=FALSE,stringsAsFactors=FALSE,encoding="UTF-8")
stopifnot("STUDY_ID" %in% names(meta))
fields <- intersect(c("TITLE","TAXA","ORGANISMS"),names(meta))
stopifnot(length(fields)>=2)
explicit <- rep(FALSE,nrow(meta))
for (f in fields) explicit <- explicit | (!is.na(meta[[f]]) & grepl("\\b(bats?|chiroptera|chiropterans?|phyllostomids?|vespertilionids?)\\b",meta[[f]],ignore.case=TRUE,perl=TRUE))
ids_meta <- unique(as.character(meta$STUDY_ID[explicit]))
D <- readRDS(file.path(root,"biotime_v2_query_15April25.rds"))
cls <- paste(class(D),collapse=";")
stopifnot(is.data.frame(D))
D <- as.data.frame(D)
need <- c("ID_ALL_RAW_DATA","STUDY_ID","SAMPLE_DESC","LATITUDE","LONGITUDE","DAY","MONTH","YEAR","ABUNDANCE","valid_name","resolution","taxon")
writeLines(c(paste("class",cls,sep="\t"),paste("rows",nrow(D),sep="\t"),paste("columns",ncol(D),sep="\t"),paste("fields",paste(names(D),collapse="|"),sep="\t")),file.path(root,"schema.tsv"))
stopifnot(all(need %in% names(D)))
nm <- readLines(file.path(root,"phylacine_names.txt"))
stopifnot(length(nm)==1141L, length(unique(nm))==1141L)
# Normalize unique names once, not the full table's string vector.
u <- unique(as.character(D$valid_name))
un <- gsub("[[:space:]_]+","_",tolower(trimws(u)))
res <- tolower(trimws(as.character(D$resolution)))
exact <- res=="species" & un[match(as.character(D$valid_name),u)] %in% nm
exact[is.na(exact)] <- FALSE
ids_exact <- unique(as.character(D$STUDY_ID[exact]))
ids <- sort(unique(c(ids_meta,ids_exact,"675","515","516")))
idx <- as.character(D$STUDY_ID) %in% ids
write.csv(data.frame(STUDY_ID=ids,explicit_metadata=ids %in% ids_meta,exact_bat_species=ids %in% ids_exact),file.path(root,"candidate_studies.csv"),row.names=FALSE)
fields <- intersect(c(need,"ID_SPECIES","newID","BIOMASS","PLOT","DEPTH"),names(D))
write.csv(D[idx,fields,drop=FALSE],file.path(root,"candidate_rows.csv"),row.names=FALSE,na="")
writeLines(c(paste("matched_bat_rows",sum(exact),sep="\t"),paste("candidate_rows",sum(idx),sep="\t")),file.path(root,"extract.tsv"))
cat("EXTRACT_COMPLETE",sum(idx),"candidate rows",length(ids),"studies\n")
