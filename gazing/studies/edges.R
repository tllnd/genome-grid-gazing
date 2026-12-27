# A call is a change of thresholded state between consecutive grid centers.
# Match like directions in coordinate order, with one credit per edge.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "local-data/fourier"
path <- function(name) file.path(out, name)
save_table <- function(x, name) write.table(x, path(name), sep="\t", quote=FALSE, row.names=FALSE)
d <- read.delim(gzfile(path("scores.tsv.gz")), colClasses=c("character","character",rep("numeric",17)))
d <- subset(d, split=="test")
truth <- read.delim(path("truth.tsv"))
metrics <- subset(read.delim(path("metrics.tsv")), group=="test")
tol <- 64
stride <- 32
offsets <- seq(-384,384,stride)

pair_edges <- function(obs, ref) {
  # For sorted points, the earliest feasible match maximizes the count.
  i <- j <- 1L
  matched <- rep(NA_integer_,length(obs))
  while (i<=length(obs) && j<=length(ref)) {
    if (obs[i] < ref[j]-tol) i <- i+1L
    else if (ref[j] < obs[i]-tol) j <- j+1L
    else {
      matched[i] <- j
      i <- i+1L
      j <- j+1L
    }
  }
  matched
}
stopifnot(identical(pair_edges(c(1,2,8,180),c(1,91,145)), c(1L,NA_integer_,NA_integer_,3L)),
          identical(pair_edges(100,c(36,164)),1L), is.na(pair_edges(101,36)))

# Keep the actual call count and spacing in each tract under the null.
# Both directions receive the same translation. Never wrap across chromosomes.
shifts <- seq_len(99)/100
events <- profiles <- totals <- nulls <- contrasts <- list()
for (task in c("cds","gene")) for (model in c("audio","dna","shuffle")) {
  id <- paste(task, model, sep="_")
  cutoff <- metrics$cutoff[metrics$task==task & metrics$model==model]
  null <- numeric(length(shifts))
  changes <- numeric(length(shifts)+1L)
  n_edges <- 0L
  all_events <- list()
  for (chr in unique(d$chr)) {
    rows <- d$chr==chr
    x <- d$center0[rows]
    score <- d[[id]][rows]
    state <- as.integer(score >= cutoff)
    stopifnot(all(diff(x)==stride))
    low <- min(x)+1
    span <- max(x)-min(x)
    ann <- truth[truth$task==task & truth$chr==chr,]
    for (direction in c("enter","exit")) {
      sign <- if (direction=="enter") 1 else -1
      ref <- if (sign==1) ann$start0 else ann$end0
      ref <- ref[ref>=low & ref<low+span]
      obs <- x[which(diff(state)==sign)] + stride/2
      ix <- pair_edges(obs,ref)
      missing <- setdiff(seq_along(ref),ix)
      calls <- c(obs,rep(NA,length(missing)))
      actual <- c(ref[ix],ref[missing])
      status <- ifelse(is.na(calls),"miss",ifelse(is.na(actual),"extra","hit"))
      if (length(status)) all_events[[paste(chr,direction)]] <-
        data.frame(task,model,chr,direction,status,call0=calls,truth0=actual,error_bp=calls-actual)
      for (s in seq_along(shifts)) {
        shifted <- sort(low + (obs-low+round(shifts[s]*span)) %% span)
        null[s] <- null[s] + sum(!is.na(pair_edges(shifted,ref)))
      }
      # Align entries and reflected exits with outside on the left.
      # Include adjacent edges and short segments in this descriptive average.
      center <- round((ref-x[1])/stride)+1L
      center <- center[center>max(offsets)/stride & center<=length(x)-max(offsets)/stride]
      if (length(center)) {
        # Exploratory, cutoff-free check. Contrast 64 bp inside vs outside.
        # Move the entire set of edges within a tract for each null draw.
        translated <- (outer(center-1L,round(c(0,shifts)*length(x)),"+") %% length(x))
        inside <- (translated+2*sign) %% length(x)+1L
        outside <- (translated-2*sign) %% length(x)+1L
        changes <- changes + colSums(matrix(score[inside]-score[outside],nrow=length(center)))
        n_edges <- n_edges+length(center)
        idx <- outer(center,sign*offsets/stride,"+")
        profiles[[paste(id,chr,direction)]] <- data.frame(task,model,chr,direction,
          offset=offsets, edges=length(center), mean_score=colMeans(matrix(score[idx],nrow=length(center))))
      }
    }
  }
  e <- do.call(rbind,all_events)
  events[[id]] <- e
  hit <- sum(e$status=="hit")
  extra <- sum(e$status=="extra")
  miss <- sum(e$status=="miss")
  totals[[id]] <- data.frame(task,model,tolerance_bp=tol,hit,extra,miss,
    precision=if(hit+extra) hit/(hit+extra) else NA,recall=hit/(hit+miss),
    shifted_mean=mean(null), shifted_min=min(null),shifted_max=max(null))
  delta <- changes/n_edges
  contrasts[[id]] <- data.frame(task,model,n_edges,delta=delta[1],
    shifted_min=min(delta[-1]),shifted_max=max(delta[-1]))
  nulls[[id]] <- data.frame(task,model,shift=shifts,matches=null,delta=delta[-1])
}
save_table(do.call(rbind,events),"edges.tsv")
save_table(do.call(rbind,profiles),"profiles.tsv")
save_table(do.call(rbind,nulls),"shifts.tsv")
save_table(do.call(rbind,contrasts),"contrasts.tsv")
tab <- do.call(rbind,totals)
save_table(tab,"edge-metrics.tsv")
print(tab,digits=4)

# Audit the audio scan at segment level too. Clipping to the span of the
# evaluated centers avoids counting unscored sequence at either end.
cut <- metrics$cutoff[metrics$task=="cds" & metrics$model=="audio"]
peaks <- segments <- list()
for (chr in unique(d$chr)) {
  s <- d[d$chr==chr,]
  x <- s$center0
  ann <- truth[truth$task=="cds" & truth$chr==chr,]
  ann <- ann[ann$start0<=max(x) & ann$end0>min(x),]
  seg <- findInterval(x,ann$start0)
  seg[x >= ann$end0[pmax(seg,1)]] <- 0
  stopifnot(all((seg>0)==s$cds))
  call <- s$cds_audio>=cut
  ann$length_bp <- ann$end0-ann$start0
  ann$centers <- tabulate(seg,nrow(ann))
  ann$called <- tabulate(seg[call],nrow(ann))
  ann$max_score <- vapply(seq_len(nrow(ann)),function(i) {
    if (ann$centers[i]) max(s$cds_audio[seg==i]) else NA_real_
  },numeric(1))
  segments[[chr]] <- ann
  runs <- split(which(call), cumsum(diff(c(0L,as.integer(call)))==1)[call])
  peaks[[chr]] <- do.call(rbind,lapply(runs,function(ix) {
    j <- ix[which.max(s$cds_audio[ix])]
    data.frame(chr,first_center0=x[ix[1]],last_center0=x[tail(ix,1)],centers=length(ix),
      peak0=x[j],audio=s$cds_audio[j],dna=s$cds_dna[j],shuffle=s$cds_shuffle[j],
      peak_in_gene=s$gene[j],peak_in_cds=s$cds[j],cds_centers=sum(s$cds[ix]),
      cds_in_peak_window=any(ann$start0<x[j]+128 & ann$end0>x[j]-128))
  }))
}
peaks <- do.call(rbind,peaks)
segments <- do.call(rbind,segments)
save_table(peaks[order(-peaks$audio),],"peaks.tsv")
save_table(segments,"segments.tsv")
stopifnot(sum(segments$called)==metrics$tp[metrics$task=="cds" & metrics$model=="audio"],
          sum(peaks$cds_centers)==sum(segments$called))
cat(sum(segments$called>0),"of",nrow(segments),"CDS segments have at least one positive center.\n")
cat(sum(peaks$cds_centers==0),"of",nrow(peaks),"positive runs have no center in a CDS.\n")
