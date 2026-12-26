# Independent code using ordinary dates and enumeration of visit lines, not paired recursions.
# The recurrence below visits all possible maturation vectors, then all compatible
# death vectors with exact reported medians. Summaries have no random weights.
options(stringsAsFactors=FALSE)
v <- as.POSIXlt(as.Date("2025-01-29")+176:700)$wday
visit <- (176:700)[v %in% c(2,5)]
prev <- setNames(visit[-length(visit)],visit[-1])
grid <- visit[visit>=181]
dat <- read.csv("inputs/reference.csv")
read2 <- read.csv("inputs/second.csv")
schedule <- function(g,type){
  panels <- if(type=="primary3")list(dat)else list(dat, read2, dat, dat)
  M <- matrix(TRUE,nrow=16,ncol=length(grid))
  D <- M
  for(stream in c("T","M","U","R")){
    lo <- rep(700,16)
    hi <- rep(181,16)
    for(index in seq_along(panels)){
      df <- panels[[index]]
      q <- df[df$series==g & df$kind==stream,]
      stopifnot(all(q$rank==1:16))
      if(index>=3 && stream=="T"){
        if(index==3){
          q$days_per_px <- 200/280
          q$day <- 300+(q$px-233.5)*200/280
        }else{
          good <- which(!is.na(q$px)&q$px>368.5)
          q$days_per_px[good] <- 100/145
          q$day[good] <- 400+(q$px[good]-368.5)*100/145
        }
      }
      w <- 1+q$days_per_px*(3+2*as.numeric(q$reading %in% c("first","thin","edge")))
      # Roundoff tolerance only for exact thirds or other rational tick transforms.
      left <- ifelse(q$reading=="covered",181,ceiling(q$day-w-1e-10))
      right <- ifelse(q$reading %in% c("covered","edge"),700,floor(q$day+w+1e-10))
      lo <- pmin(lo,left)
      hi <- pmax(hi,right)
    }
    ok <- outer(lo,grid,"<=") & outer(hi,grid,">=")
    if(stream=="T")D <- ok else M <- M & ok
  }
  mp <- if(g=="2C")279 else 412
  dp <- if(g=="2C")282 else 415
  assertLists <- function(allowed,md,base=rep(180,16)){
    tables <- matrix(nrow=1,ncol=0)
    for(i in seq_len(16)){
      w <- grid[allowed[i,] & grid>base[i]]
      if(length(w)==0 || nrow(tables)==0)return(matrix(nrow=0,ncol=16))
      tables <- cbind(tables[rep(seq_len(nrow(tables)),each=length(w)),,drop=FALSE],
                      rep(w,nrow(tables)))
      if(i>1)tables <- tables[tables[,i]>=tables[,i-1],,drop=FALSE]
      if(i==9)tables <- tables[tables[,8]+tables[,9]==2*md,,drop=FALSE]
    }
    tables
  }
  mat <- assertLists(M,mp)
  a <- lapply(seq_len(nrow(mat)),function(i){
    m <- mat[i,]
    d <- assertLists(D,dp,m)
    if(nrow(d)==0)return(NULL)
    mw <- m-prev[as.character(m)]
    dw <- d-matrix(prev[as.character(d)],ncol=16)
    g0 <- rowSums(d)-sum(m)
    stopifnot(all(mw %in% 3:4), all(dw %in% 3:4))
    data.frame(A=sum(m)-sum(mw),B=sum(m),C=rowSums(d)-rowSums(dw),D=rowSums(d),S=g0,lo=g0-rowSums(dw),hi=g0+sum(mw),wM=sum(mw),wD=rowSums(dw),
               short=sum(mw==3)+rowSums(dw==3))
  })
  do.call(rbind,a)
}
frac <- function(z) {
  r <- as.numeric(strsplit(z,"/",fixed=TRUE)[[1]])
  if(length(r)==1) r[1] else r[1]/r[2]
}
summary <- read.csv("results/expanded.csv",colClasses="character")
for(type in c("primary3","hull3")){
  h <- schedule("2H",type);c0 <- schedule("2C",type)
  entry <- summary[summary$mode==type,]
  stopifnot(nrow(h)==as.numeric(entry$nH),nrow(c0)==as.numeric(entry$nC))
  worst <- c(min(c0$hi)-max(h$lo),min(h$hi)-max(c0$lo),min(h$wM)+min(c0$wM),
             min(h$wD)+min(c0$wD))/16
  want <- vapply(entry[1,c('left_tail','right_tail','width_M','width_D')],frac,numeric(1))
  stopifnot(all(worst==want),min(worst)/2==frac(entry$center_slack))
  scalar <- read.csv("results/common_scalar.csv",colClasses="character")
  fixed <- scalar[scalar$model==if(type=="primary3") "reference" else "widened",]
  lower <- c(max(h$A)-min(c0$B),max(h$C)-min(c0$D))/16
  upper <- c(min(h$B)-max(c0$A),min(h$D)-max(c0$C))/16
  stopifnot(all(vapply(fixed[c('lo_M','lo_D','hi_M','hi_D')],frac,numeric(1))==c(lower,upper)))
  stopifnot(max(lower)==frac(fixed$lo),min(upper)==frac(fixed$hi))
  cat("PASS common contrast",type,max(lower),min(upper),"\n")
  balance <- read.csv("results/balance.csv",colClasses="character")
  b <- balance[balance$bands==if(type=="primary3") "reference" else "widened",]
  # Check each boundary from independent enumeration of one-arm extrema.
  stopifnot(all(b$held==c("D","M")))
  direct <- rbind(c(min(c0$hi)-max(h$S),min(h$hi)-max(c0$S)),
                  c(min(c0$S)-max(h$lo),min(h$S)-max(c0$lo)))/16
  recorded <- c(min(h$S)-max(c0$S),max(h$S)-min(c0$S))/16
  stopifnot(all(vapply(b$left,frac,numeric(1))==direct[,1]),
            all(vapply(b$right,frac,numeric(1))==direct[,2]),
            all(vapply(b$recorded_min,frac,numeric(1))==recorded[1]),
            all(vapply(b$recorded_max,frac,numeric(1))==recorded[2]))
  cat("PASS held dates",type,"left/right",as.vector(t(direct)),"observed",recorded,"\n")
  short <- min(h$short)+min(c0$short)
  long <- max(h$short)+max(c0$short)
  stopifnot(short==as.integer(entry$min_short),long==as.integer(entry$max_short))
  cat("PASS",type,"sizes",nrow(c0),nrow(h),"components",worst,"3-day",short,long,"\n")
}

