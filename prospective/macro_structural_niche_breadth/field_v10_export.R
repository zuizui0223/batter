# Read pinned public paired-label table; do not infer operational zero nights.
d <- as.data.frame(readRDS("bc_final.rds"))
cat("RDS_ROWS", nrow(d), "COLS", paste(names(d),collapse="|"), "\n")
required <- c("grts","year","quad","sample_night","man","kal","mean_elevation","annual_precip","annual_mean_temp","percent_forest","percent_water","min_air_temp","max_air_temp","precip","water_vap_pressure","lunar_illum")
stopifnot(all(required %in% names(d)))
d$grts <- as.character(d$grts)
d$quad <- as.character(d$quad)
d$sample_night <- as.character(d$sample_night)
d$man <- trimws(toupper(as.character(d$man)))
d$kal <- trimws(toupper(as.character(d$kal)))
d$man[is.na(d$man)] <- ""
d$kal[is.na(d$kal)] <- ""
stopifnot(!anyNA(d[,c("grts","year","quad","sample_night")]))
gridnames <- sort(unique(d$grts))
d$grid <- match(d$grts,gridnames)
keys <- paste(d$grid,d$year,d$quad,d$sample_night,sep="|")
d$unit <- match(keys,unique(keys))
vars <- c("grid","year","quad","sample_night","unit",required[7:length(required)])
unit <- unique(d[,vars])
stopifnot(!anyDuplicated(unit$unit))
pairs <- aggregate(rep(1L,nrow(d)),by=d[,c("unit","man","kal")],FUN=sum)
names(pairs)[4] <- "n"
stopifnot(sum(pairs$n)==nrow(d))
# Only GRTS polygon centroid proxy; no true detector coordinates.
centers <- data.frame(grid=seq_along(gridnames),lon=NA_real_,lat=NA_real_)
getmat <- function(x){
 if(is.matrix(x) && ncol(x)>=2) return(x[,1:2,drop=FALSE])
 if(is.list(x)){
   a<-lapply(x,getmat);a<-a[vapply(a,function(z)!is.null(z),logical(1))]
   if(length(a))return(do.call(rbind,a))
 }
 NULL
}
if("geometry" %in% names(d)){
 ii <- match(gridnames,d$grts)
 for(i in seq_along(ii)){
  a <- getmat(d$geometry[[ii[i]]])
  if(!is.null(a)&&all(is.finite(a))&&all(abs(a[,1])<=180)&&all(abs(a[,2])<=90)){
   centers$lon[i] <- mean(range(a[,1]))
   centers$lat[i] <- mean(range(a[,2]))
  }
 }
}
write.csv(centers,"centers_tmp.csv",row.names=FALSE)
write.csv(unit,"units_tmp.csv",row.names=FALSE,na="")
write.csv(pairs,"pairs_tmp.csv",row.names=FALSE,na="")
cat("RDS_CENSUS",nrow(d),nrow(unit),nrow(pairs),length(gridnames),sum(is.finite(centers$lon)),"\n")
