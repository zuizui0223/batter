# Native data loading only, never source the published model code.
args <- commandArgs(trailingOnly=TRUE)
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
e <- new.env(parent=emptyenv())
nm <- load(args[1],envir=e)
describe <- function(x, depth=0) {
    d <- dim(x)
    z <- list(class=class(x),type=typeof(x),length=length(x),dim=if(is.null(d)) NULL else as.integer(d),names=head(names(x),80),dimnames=dimnames(x))
    if(is.numeric(x) || is.logical(x)) {
        v <- as.numeric(x); f <- v[is.finite(v)]
        z$finite <- length(f);z$missing <- sum(is.na(v));z$range <- if(length(f)) range(f) else NULL
        z$unique_first <- head(sort(unique(f)),40)
    }
    if(is.character(x) && length(x)<=200) z$values <- x
    if(is.list(x) && !is.data.frame(x) && depth<1) {
        zz <- lapply(head(x,40),function(v) describe(v,depth+1))
        z$children <- zz
    }
    if(is.data.frame(x)) z$columns <- names(x)
    z
}
receipt <- list(objects=nm,schemas=lapply(mget(nm,envir=e,inherits=FALSE),describe))
# R base writes exact dimensional schema without package dependencies.
dput(receipt,file=file.path(out,"schema.R.txt"))
cat("G28_OBJECTS=",paste(nm,collapse="|"),"\n",sep="")
for(n in nm) {
    cat("G28_SCHEMA_BEGIN ",n,"\n",sep="")
    dput(describe(get(n,envir=e)))
    cat("G28_SCHEMA_END ",n,"\n",sep="")
}
# Flatten arrays with explicit index/label columns; export only if exact dimensional matches.
stopifnot(identical(nm,"my.data"))
dat <- get("my.data",envir=e)
stopifnot(is.list(dat), all(c("X","nrep","env","terrain","coffee.dummy","D","VCOV") %in% names(dat)))
X <- dat$X; nrep <- dat$nrep
stopifnot(length(dim(X))==4,length(dim(nrep))==2,all(dim(X)[1:2]==dim(nrep)))
stopifnot(all(is.finite(nrep)),all(nrep>=0),all(nrep%%1==0),max(nrep)<=dim(X)[3])
if(!is.null(dimnames(X)[[1]]) && !is.null(rownames(nrep))) stopifnot(identical(dimnames(X)[[1]],rownames(nrep)))
if(!is.null(dimnames(X)[[2]]) && !is.null(colnames(nrep))) stopifnot(identical(dimnames(X)[[2]],colnames(nrep)))
getlabel <- function(x,d) { v <- dimnames(x)[[d]]; if(is.null(v)) as.character(seq_len(dim(x)[d])) else as.character(v) }
s <- getlabel(X,1);yr <- getlabel(X,2);rr <- getlabel(X,3);sp <- getlabel(X,4)
stopifnot(!anyDuplicated(s),!anyDuplicated(yr),!anyDuplicated(rr),!anyDuplicated(sp))
g <- expand.grid(si=seq_along(s),yi=seq_along(yr),ri=seq_along(rr),ti=seq_along(sp),KEEP.OUT.ATTRS=FALSE)
g$y <- as.vector(X)
g$valid <- g$ri<=nrep[cbind(g$si,g$yi)]
cat("G28_VALID_CELLS=",sum(g$valid),";PAD=",sum(!g$valid),";VISITS=",sum(nrep),"\n",sep="")
cat("G28_VALID_VALUES=",paste(sort(unique(g$y[g$valid]),na.last=TRUE),collapse="|"),"\n",sep="")
cat("G28_PADDING_VALUES=",paste(sort(unique(g$y[!g$valid]),na.last=TRUE),collapse="|"),"\n",sep="")
stopifnot(all(!is.na(g$y[g$valid])),all(g$y[g$valid] %in% c(0,1)))
v <- g[g$valid,]
v$site <- s[v$si];v$year <- yr[v$yi];v$visit <- rr[v$ri];v$taxon <- sp[v$ti]
write.csv(v[,c("si","yi","ri","ti","site","year","visit","taxon","y")],file.path(out,"detections.csv"),row.names=FALSE,na="")
write.csv(data.frame(si=rep(seq_along(s),times=length(yr)),yi=rep(seq_along(yr),each=length(s)),nrep=as.vector(nrep)),file.path(out,"visits.csv"),row.names=FALSE)
en <- dat$env
# Archive provides one standardized tree-cover vector, not a scale matrix.
stopifnot(is.numeric(en), length(en)==length(s), all(is.finite(en)))
en <- matrix(en,ncol=1)
if(!is.null(rownames(en)) && !is.null(dimnames(X)[[1]])) stopifnot(identical(rownames(en),dimnames(X)[[1]]))
terrain <- dat$terrain;coffee <- dat$coffee.dummy
stopifnot(length(terrain)==length(s),length(coffee)==length(s),all(is.finite(terrain)),all(coffee %in% c(0,1)))
cov <- data.frame(si=seq_along(s),site=s,terrain=as.numeric(terrain),coffee=as.numeric(coffee),check.names=FALSE)
colnames(en) <- paste0("cover_",seq_len(ncol(en)))
write.csv(cbind(cov,en),file.path(out,"site_covariates.csv"),row.names=FALSE)
D <- dat$D
stopifnot(is.matrix(D),all(dim(D)==length(s)),identical(rownames(D),s),identical(colnames(D),s),max(abs(D-t(D)))<1e-9)
write.csv(D,file.path(out,"distance.csv"),row.names=TRUE)
K <- dat$VCOV
stopifnot(all(dim(K)==c(length(sp),length(sp),100L)),identical(dimnames(K)[[1]],sp),identical(dimnames(K)[[2]],sp),all(is.finite(K)))
KK <- apply(K,c(1,2),mean)
stopifnot(max(abs(KK-t(KK)))<1e-9,max(abs(diag(KK)-1))<1e-9)
write.csv(KK,file.path(out,"phylo_mean.csv"),row.names=TRUE)
cat("G28_COFFEE=",sum(coffee),";COVER_MEAN=",mean(en),";COVER_SD=",sd(en),"\n",sep="")
cat("G28_EXPORT=",nrow(v),";DETECTIONS=",sum(v$y),";SITE_N=",length(s),";YEAR_N=",length(yr),";TAXA_N=",length(sp),";COVER_SCALES=",ncol(en),"\n",sep="")
cat("G28_TAXA=",paste(sp,collapse="|"),"\n",sep="")
cat("G28_SITE_LABELS=",paste(s,collapse="|"),";YEARS=",paste(yr,collapse="|"),"\n",sep="")
print(nrep)
