# Fit only on training chromosomes. Validation chooses one cutoff per model.
# The test set keeps every center, including windows overlapping transitions.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "local-data/fourier"
path <- function(name) file.path(out, name)
save_table <- function(x, name) write.table(x, path(name), sep="\t", quote=FALSE, row.names=FALSE)
d <- read.delim(gzfile(path("windows.tsv.gz")), colClasses=c("character","character",rep("numeric",48)))
train <- d$split == "train"
valid <- d$split == "validation"
test <- d$split == "test"
stopifnot(!anyNA(d), length(unique(d$chr)) == 12, all(rowSums(table(d$chr, d$split) > 0) == 1))
aud <- grep("^audio_", names(d), value=TRUE)
dna <- grep("^dna_", names(d), value=TRUE)
inputs <- list(composition=dna[1:3], tones=aud[1:3], triplet="audio_third",
               shuffle=sub("audio_", "shuffle_", aud), audio=aud, dna=dna, both=c(aud,dna))
stopifnot(length(aud)==15, length(dna)==15)

# Tied scores enter together. AP is the recall-weighted precision staircase.
curve <- function(y, score) {
  o <- order(score, decreasing=TRUE)
  k <- which(!duplicated(score[o], fromLast=TRUE))
  tp <- cumsum(y[o])[k]
  fp <- k-tp
  pos <- sum(y)
  stopifnot(pos > 0, pos < length(y))
  data.frame(cut=score[o[k]], recall=tp/pos, precision=tp/k, fpr=fp/(length(y)-pos),
             f1=2*tp/(pos+k))
}
results <- coefs <- traces <- list()
pred <- d[,c("split","chr","center0","cds","gene")]
for (task in c("cds","gene")) {
  y <- d[[task]]
  for (model in names(inputs)) {
    id <- paste(task, model, sep="_")
    X <- cbind(intercept=1, as.matrix(d[inputs[[model]]]))
    fit <- glm.fit(X[train,,drop=FALSE], y[train], family=binomial())
    stopifnot(fit$converged, all(is.finite(fit$coefficients)))
    score <- plogis(drop(X %*% fit$coefficients))
    coefs[[id]] <- data.frame(task,model,term=colnames(X),estimate=unname(fit$coefficients))
    pred[[id]] <- score
    val <- curve(y[valid],score[valid])
    cutoff <- val$cut[which.max(val$f1)]
    for (group in c("validation","test",unique(d$chr[test]))) {
      rows <- d$split == group | d$chr == group
      pr <- curve(y[rows],score[rows])
      ap <- sum(diff(c(0,pr$recall))*pr$precision)
      auc <- sum(diff(c(0,pr$fpr))*(pr$recall+c(0,head(pr$recall,-1)))/2)
      call <- score[rows] >= cutoff
      tp <- sum(y[rows] == 1 & call)
      fp <- sum(y[rows] == 0 & call)
      fn <- sum(y[rows] == 1 & !call)
      tn <- sum(y[rows] == 0 & !call)
      results[[paste(id,group)]] <- data.frame(task, model, group, centers=sum(rows),
        prevalence=mean(y[rows]), ap, auc, cutoff, tp, fp, fn, tn,
        precision=if(tp+fp) tp/(tp+fp) else NA, recall=tp/(tp+fn), f1=2*tp/(2*tp+fp+fn))
      if (group=="test") {
        keep <- unique(findInterval(seq(0,1,by=0.001), pr$recall, left.open=TRUE)+1L)
        traces[[id]] <- data.frame(task,model,pr[keep,])
      }
    }
    cat(id, "\n")
  }
}
res <- do.call(rbind,results)
save_table(res,"metrics.tsv")
save_table(do.call(rbind,coefs),"coefficients.tsv")
save_table(do.call(rbind,traces),"curves.tsv")
# Keep full precision for reproducing the score threshold in the next step.
options(digits=17)
con <- gzfile(path("scores.tsv.gz"), "wt")
write.table(pred, con, sep="\t", quote=FALSE, row.names=FALSE)
close(con)
writeLines(c(capture.output(sessionInfo()), "", capture.output(tools::md5sum("gazing/studies/fit.R"))),path("fit-session.txt"))
print(res[res$group=="test",c("prevalence","ap","auc","tp","fp","fn","precision","recall","f1")],digits=4)
