
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) stop("usage: prognosis.R TRAINING NEW_OUT smoke|full COX_WORKERS CV_WORKERS")
training <- args[1]
out <- args[2]
mode <- args[3]
cox_workers <- as.integer(args[4])
cv_workers <- as.integer(args[5])
if (!mode %in% c("smoke","full") || is.na(cox_workers) || cox_workers!=1L || is.na(cv_workers) || cv_workers<1L || cv_workers>10L) stop("invalid arguments")
if (file.exists(out) || !dir.exists(dirname(out))) stop("output must be new and parent must exist")
if (!dir.create(out)) stop("cannot create output")
Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(glmnet))
dat <- read.csv(training,check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(all(c("patient_id","sample_id","os_days","event") %in% names(dat)),!anyDuplicated(dat$patient_id),!anyDuplicated(dat$sample_id))
genes <- setdiff(names(dat),c("patient_id","sample_id","os_days","event"))
stopifnot(length(genes)==11L,all(is.finite(dat$os_days)),all(dat$os_days>0),all(dat$event %in% c(0,1)))
for (g in genes) stopifnot(is.numeric(dat[[g]]), all(is.finite(dat[[g]])), all(dat[[g]] >= 0))
set.seed(20261120)
if (mode=="smoke") {
  take <- c(head(which(dat$event==0),40L), head(which(dat$event==1),40L))
  dat <- dat[sort(take),,drop=FALSE]
}
if (nrow(dat)<20L || sum(dat$event)<10L || sum(dat$event==0)<10L) stop("insufficient samples or event strata for ten folds")
fold <- integer(nrow(dat))
for (v in c(0,1)) {
  ix <- which(dat$event==v)
  fold[ix] <- sample(rep(seq_len(10L),length.out=length(ix)))
}
write.csv(data.frame(patient_id=dat$patient_id,sample_id=dat$sample_id,event=dat$event,fold=fold),file.path(out,"folds.csv"),row.names=FALSE)

results <- list()
for (g in genes) {
  x <- dat[[g]]
  if (var(x)==0) { results[[length(results)+1L]] <- data.frame(symbol=g,HR=NA_real_,cox_p=NA_real_,ph_p=NA_real_,reason="zero_variance"); next }
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(coxph(Surv(dat$os_days,dat$event)~x,x=TRUE,ties="efron"),warning=function(w) {warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")}),error=function(e)e)
  if (inherits(fit,"error") || length(warnings)>0L) { results[[length(results)+1L]] <- data.frame(symbol=g,HR=NA_real_,cox_p=NA_real_,ph_p=NA_real_,reason="cox_error_or_warning"); next }
  s <- summary(fit)
  z <- tryCatch(cox.zph(fit),error=function(e)e)
  ph <- if (inherits(z,"error")) NA_real_ else z$table[1,"p"]
  hr <- unname(s$conf.int[1,"exp(coef)"])
  p <- unname(s$coefficients[1,"Pr(>|z|)"])
  ok <- is.finite(hr) && is.finite(p) && is.finite(ph) && hr!=1 && p<.05 && ph>.05
  results[[length(results)+1L]] <- data.frame(symbol=g,HR=hr,cox_p=p,ph_p=ph,reason=if(ok) "pass" else "excluded_or_unavailable")
}

results <- do.call(rbind,results)
write.csv(results,file.path(out,"cox_ph_all.csv"),row.names=FALSE)
pass <- results$symbol[results$reason=="pass"]
write.csv(data.frame(symbol=pass),file.path(out,"cox_ph_pass.csv"),row.names=FALSE)
fit_genes <- pass
if (mode=="smoke") {
  fit_genes <- character()
  for (g in genes) if (var(dat[[g]])>0) fit_genes <- c(fit_genes,g)
  if (length(fit_genes)<2L) stop("technical smoke has fewer than two variable inputs")
  writeLines("Technical smoke only: exercise Cox LASSO on the variable candidate inputs; this is not prognostic selection.",
             file.path(out,"smoke_fit_scope.txt"))
}
if (length(fit_genes)<2L) {
  write.csv(data.frame(symbol=character(),coefficient=numeric()),file.path(out,"prognostic_genes.csv"),row.names=FALSE)
  writeLines("LASSO not run: fewer than two eligible genes",file.path(out,"lasso_status.txt"))
  quit(save="no",status=0)
}
x <- as.matrix(dat[,fit_genes,drop=FALSE])
storage.mode(x) <- "double"
y <- Surv(dat$os_days,dat$event)

cl <- NULL
fit_warnings <- character()
fit <- tryCatch(
  withCallingHandlers({
    if (cv_workers>1L) {
      if (!requireNamespace("doParallel",quietly=TRUE)) stop("doParallel unavailable for requested workers")
      cl <- parallel::makePSOCKcluster(cv_workers)
      doParallel::registerDoParallel(cl)
    }
    cv.glmnet(x,y,family="cox",alpha=1,nfolds=10,foldid=fold,type.measure="deviance",standardize=TRUE,parallel=cv_workers>1L)
  },warning=function(w) {
    fit_warnings <<- c(fit_warnings,conditionMessage(w))
    invokeRestart("muffleWarning")
  }),
  error=function(e)e,
  finally=if (!is.null(cl)) parallel::stopCluster(cl)
)
diagnostics_path <- file.path(out,"lasso_diagnostics.txt")
if (inherits(fit,"error") || length(fit_warnings)>0L) {
  errors <- if (inherits(fit,"error")) conditionMessage(fit) else character()
  writeLines(c("failed",errors,fit_warnings),diagnostics_path)
  stop("Cox LASSO reported an error or warning; see lasso_diagnostics.txt")
}
glmnet_status <- fit$glmnet.fit$jerr
if (length(fit$lambda.min)!=1L || !is.finite(fit$lambda.min) || length(fit$lambda)==0L ||
    !all(is.finite(c(fit$lambda,fit$cvm,fit$cvsd,fit$nzero))) ||
    (!is.null(glmnet_status) && !isTRUE(glmnet_status==0))) {
  writeLines(c("failed","Nonfinite or incomplete cross-validation or glmnet failure code."),diagnostics_path)
  stop("invalid Cox LASSO diagnostics")
}
coeff <- as.matrix(coef(fit,s="lambda.min"))
if (!all(is.finite(coeff))) {
  writeLines(c("failed","Nonfinite lambda.min coefficients."),diagnostics_path)
  stop("invalid Cox LASSO coefficients")
}
tab <- data.frame(symbol=rownames(coeff),coefficient=as.numeric(coeff[,1]))
write.csv(tab,file.path(out,"lasso_coefficients_all.csv"),row.names=FALSE)
write.csv(tab[tab$coefficient!=0,,drop=FALSE],file.path(out,"prognostic_genes.csv"),row.names=FALSE)
write.csv(data.frame(lambda=fit$lambda,cvm=fit$cvm,cvsd=fit$cvsd,nzero=fit$nzero),file.path(out,"lambda_curve.csv"),row.names=FALSE)
writeLines(c(paste("lambda.min",fit$lambda.min),"TPM untransformed; Cox HR per one TPM; glmnet standardize=TRUE; seed=20261120",paste("patients",nrow(dat),"events",sum(dat$event)),capture.output(sessionInfo())),file.path(out,"analysis_manifest.txt"))
writeLines(c("completed","No Cox LASSO error or warning was returned; numeric checks passed."),diagnostics_path)
