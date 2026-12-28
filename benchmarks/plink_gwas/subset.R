# Out-of-core GWAS on the PLINK tutorial data. No nonzero-effect list enters the fit.
suppressPackageStartupMessages(library(autoSelect))
argv <- commandArgs(trailingOnly=TRUE)
cmd <- commandArgs(trailingOnly=FALSE)
setwd(dirname(normalizePath(sub("--file=","",cmd[grepl("^--file=",cmd)]))))
trait <- argv[1]
panel <- argv[2]
use_pcs <- argv[3]=="pc"
ic <- argv[4]
stopifnot(trait %in% c("qual1","quant1"), panel %in% c(trait,"qwas","founders"), !use_pcs || panel=="founders")
pop <- read.table(paste0(panel,".fam"),colClasses="character",comment.char="")[[2]]
ph <- read.csv(paste0("simgwas_",trait,".pheno"),colClasses=c("character","numeric"))
ids <- match(pop,ph$IID)
stopifnot(!anyDuplicated(pop),!anyDuplicated(ph$IID),!anyNA(ids))
y <- ph[[2]][ids]
if (trait=="qual1") {
  stopifnot(all(y %in% c(1L, 2L)))
  y <- y-1L
}
stopifnot(all(is.finite(y)))
Z <- NULL
if(use_pcs){
  X <- read.table("pcs.eigenvec",header=TRUE,comment.char="",check.names=FALSE)
  idx <- match(pop,X$IID)
  stopifnot(!anyNA(idx))
  Z <- as.matrix(X[idx,paste0("PC",1:10)])
}
set.seed(20261228L)
invisible(gc())
t0 <- proc.time()[3L]
fit <- gselect(paste0(panel,".bed"),y,family=if(trait=="qual1")binomial()else gaussian(),
               ic=ic, alpha=0.05, covariates=Z, max_groups=128L, screen_k=1024L,
               max_isis=5L,ncores=12L,keep_data=FALSE)
seconds <- unname(proc.time()[3L]-t0)
stopifnot(fit$n_obs==length(y),fit$engine=="plink_isis_splicing")
called <- fit$selected
stopifnot(!anyDuplicated(called),setequal(called,fit$bim_selected$SNP))
ef <- read.csv(paste0("simgwas_",trait,".effects"))
truth <- ef$ID[ef$x!=0]
stopifnot(length(truth)>0L, !anyDuplicated(truth))
res <- data.frame(trait=trait,panel=panel,n=length(y),p=fit$G,adjusted=use_pcs,
                  method=paste0("autoSelect ",ic),seconds=seconds,
                  causal=length(truth),called=length(called),tp=sum(called%in%truth),
                  off_target=sum(!called%in%truth),saturated=length(called)>=fit$max_groups,
                  engine=fit$engine, status=fit$status)
tag <- paste("subset",trait,panel,argv[3],ic,sep="_")
write.csv(res,paste0(tag,".csv"),row.names=FALSE)
writeLines(called,paste0(tag,".ids"))
print(res)
