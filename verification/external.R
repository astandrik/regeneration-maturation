# Additional standalone check using only base R. Run from the packet root.
options(stringsAsFactors=FALSE, digits=13)
read <- function(f) read.csv(f,check.names=FALSE,colClasses="character")
rat <- function(s) vapply(strsplit(s,"/",fixed=TRUE),function(v) {
  if(length(v)==1) return(as.numeric(v[1]))
  if(length(v)==2) return(as.numeric(v[1])/as.numeric(v[2]))
  stop("not a fraction")
},numeric(1))
p <- read("certificates/reversal.csv")
out <- read("results/reversal.csv")
observed <- read("inputs/reference.csv")
cal <- function(y) weekdays(as.Date("2025-01-29")+as.numeric(y))
allowed <- function(z) as.POSIXlt(as.Date("2025-01-29")+z)$wday %in% c(2L,5L)
nchecks <- 0
for(s in c("base3","all6")) {
  u <- p[p$scenario==s,]
  for(g in c("2H","2C")){
    q <- u[u$arm==g,]
    m <- as.numeric(q$obs_M); d <- as.numeric(q$obs_T)
    stopifnot(length(m)==16, all(m<d), all(allowed(m)), all(allowed(d)))
    stopifnot(median(m)==if(g=="2H")412 else 279,median(d)==if(g=="2H")415 else 282)
    for(k in c("M","T")){
      x <- if(k=="T")d else m
      prev <- as.numeric(q[[paste0("prev_",k)]])
      stopifnot(all(allowed(prev)),all(prev<x),all(x-prev<=4))
      for(i in 1:16)stopifnot(!any(allowed(seq(prev[i]+1,x[i]-1))))
    }
    for(lag in 4:6) {
      for(fixed in c("M","T")) {
        y <- as.numeric(if(fixed=="T")q[[paste0("M_if_",lag)]] else q$same_M)-0.5
        z <- as.numeric(if(fixed=="M")q[[paste0("T_if_",lag)]] else q$same_T)-0.5
        stopifnot(all(y>as.numeric(q$prev_M)),all(y<m),
                  all(z>as.numeric(q$prev_T)),all(z<d),all(z-y==lag))
        nchecks <- nchecks+length(m)
      }
    }
  }
}
cat("PASS calendar and",nchecks,"strict interior assignments\n")
# Direct coefficient recursion over the chosen treatment group, no use of
# conditional swap probabilities. Each partial coefficient is <2^34.
tailcount <- function(ages, n, cutoff) {
  x <- ages-min(ages)
  target <- cutoff-n*min(ages)
  M <- sum(x)+1L
  a <- matrix(0,nrow=n+1L,ncol=M)
  a[1,1] <- 1
  for(i in seq_along(x)){
    K <- min(i,n)
    cols <- seq_len(M-x[i])
    a[1+seq_len(K),cols+x[i]] <- a[1+seq_len(K),cols+x[i],drop=FALSE] +
                                     a[seq_len(K),cols,drop=FALSE]
  }
  stopifnot(sum(a[n+1L,])==round(choose(length(ages),n)))
  sum(a[n+1L,(target+1):M])
}
dates <- read("certificates/date_test.csv")
ends <- read("results/date_test.csv")
for(last in c(658,659)){
 q <- dates[dates$extra_C==last,]
 h <- as.integer(q$D[q$arm=="2H"])
 c0 <- as.integer(q$D[q$arm=="2C"])
 stopifnot(h[17]==182,c0[17]==last)
 k <- tailcount(c(h,c0),17,sum(h))
 want <- rat(ends$p_exact[ends$metric=="T" & ends$scenario=="med_strict" &
                        ends$extra_H==182 & ends$extra_C==last])
 stopifnot(k==round(choose(34,17)*want))
 cat("PASS extra control age",last,"tail count",k,"of",round(choose(34,17)),"\n")
}
equal <- read("certificates/equal.csv")
for(g in unique(equal$g)) {
 q <- equal[equal$g==g,]
 x <- as.numeric(q$m);y <- as.numeric(q$d)
 stopifnot(mean(y-x)==2.5,all((y>x)==(q$mat=="1")))
 for(event in c("T","U","R","M")){
    dat <- observed[observed$series==g & observed$kind==event,]
    v <- sort(if(event=="T")y else if(event=="U")x else x[q$mat=="1"])
    w <- (3+2*(dat$reading %in% c("thin","first","edge")))*as.numeric(dat$days_per_px)+1
    delta <- v-as.numeric(dat$day)
    flag <- dat$reading=="covered"
    stopifnot(length(v)==nrow(dat),all(flag | delta>=-w-1e-8),
              all(flag | dat$reading=="edge" | delta<=w+1e-8))
 }
}
cat("PASS all ranks in the equal post-duration example\n")

