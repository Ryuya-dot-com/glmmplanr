# Two non-overlapping, fixed forms assembled from recognition 2PL refits only.
# Content and calibration uncertainty are not identified by the item parameters.
library(glmmplanr)
bank <- subset(read.csv("validation/l2_empirical_bank/items.csv"),
               format=="Recognition" & model=="2PL")
stopifnot(nrow(bank)==50L,!anyDuplicated(bank$item_id),all(table(bank$frequency_band)==10L),
  all(bank$a>0),sum(bank$observed)==36600L)
gh <- glmmplanr:::gh_quad_1d(161L)
prob <- function(theta,items,shift=0) {
  eta <- outer(theta,bank$a[items])
  plogis(sweep(eta,2,bank$a[items]*bank$b[items],"-")+shift)
}
points <- seq(-2,2,.5)
# Search a deterministic set of 50,000 complementary splits. Each band contributes
# exactly five items per form. Choose on model expectations, not simulated answers.
select_pairs <- function() {
  set.seed(7620000,"Mersenne-Twister","Inversion","Rejection")
  B <- 50000L
  sign <- matrix(-1,B,nrow(bank))
  comb <- combn(10L,5L)
  for(ids in split(seq_len(nrow(bank)),bank$frequency_band)) {
    m <- comb[,sample.int(ncol(comb),B,replace=TRUE)]
    sign[cbind(rep(seq_len(B),each=5L),ids[m])] <- 1
  }
  pop <- drop(crossprod(gh$weights,prob(gh$nodes,1:50)))
  gap <- drop(sign%*%pop)*4
  keep <- which(abs(gap)<.25)
  curves <- sign[keep,,drop=FALSE]%*%t(prob(points,1:50))*4
  deviations <- apply(abs(curves),1,max)
  chosen <- keep[c(which.min(deviations),which.max(deviations))]
  stopifnot(length(unique(chosen))==2L)
  pairs <- lapply(chosen,function(i) {
    A <- which(sign[i,]<0)
    B <- which(sign[i,]>0)
    stopifnot(all(table(bank$frequency_band[A])==5),all(table(bank$frequency_band[B])==5),
              !length(intersect(A,B)),length(A)==25,length(B)==25)
    list(A=A,B=B)
  })
  names(pairs) <- c("matched","stress")
  list(forms=pairs,draw=chosen,eligible=length(keep))
}

# Exact conditional total-score distributions by recursion for independent items.
score_pmf <- function(p) {
  mass <- matrix(1,nrow(p),1L)
  for(k in seq_len(ncol(p))) mass <- cbind(mass*(1-p[,k]),0)+cbind(0,mass*p[,k])
  stopifnot(max(abs(rowSums(mass)-1))<1e-12,
            max(abs(drop(mass%*%(0:ncol(p)))-rowSums(p)))<1e-10)
  mass
}

settings_forms <- function() {
  sel <- select_pairs()
  a <- sel$forms$matched
  gap <- function(z) sum(gh$weights*(rowMeans(prob(gh$nodes,a$B,z))-rowMeans(prob(gh$nodes,a$A))))*100
  offsets <- vapply(c(0,-5,5),function(d) uniroot(function(z) gap(z)-d,c(-3,3),tol=1e-12)$root,0.)
  cases <- data.frame(case=c("matched","stress","zero","minus","plus","balanced","AB_only"),
    pair=c("matched","stress",rep("matched",5)),shift=c(0,0,offsets,0,0),
    practice=c(rep(0,5),.4,.4),balanced=c(rep(TRUE,6),FALSE))
  list(selected=sel,cases=cases)
}

form_expectations <- function(a,pair) {
  # BA reverses the period increment. A fixed AB arm cannot identify a form effect.
  seqs <- if(a$balanced) c("AB","BA") else "AB"
  one <- function(order) {
    x <- prob(gh$nodes,pair$A,a$practice*(order=="BA"))
    y <- prob(gh$nodes,pair$B,a$shift+a$practice*(order=="AB"))
    px <- score_pmf(x)
    py <- score_pmf(y)
    average <- function(z) sum(z*gh$weights)
    gap <- 100*average(rowMeans(y)-rowMeans(x))
    do.call(rbind,lapply(c(15,18,20),function(k) {
      pass_x <- rowSums(px[,(k+1):26])
      pass_y <- rowSums(py[,(k+1):26])
      data.frame(cut=k,mean_A=100*average(rowMeans(x)),mean_B=100*average(rowMeans(y)),gap,
        pass_A=average(pass_x),pass_B=average(pass_y),A_only=average(pass_x*(1-pass_y)),
        B_only=average(pass_y*(1-pass_x)),disagree=average(pass_x+pass_y-2*pass_x*pass_y),
        repeat_A=average(2*pass_x*(1-pass_x)),repeat_B=average(2*pass_y*(1-pass_y)))
    }))
  }
  z <- Reduce("+",lapply(seqs,one))/length(seqs)
  data.frame(case=a$case,z)
}

curve <- function(pair) {
  one <- function(ids) {
    p <- prob(points,ids)
    cbind(accuracy=rowMeans(p)*100,se=1/sqrt(drop((p*(1-p))%*%bank$a[ids]^2)))
  }
  x <- one(pair$A)
  y <- one(pair$B)
  data.frame(theta=points,mean_A=x[,1],mean_B=y[,1],gap=y[,1]-x[,1],
             ability_se_A=x[,2],ability_se_B=y[,2])
}

# Independent local responses given ability. Studentize paired scores within order
# and average the two sequence means equally, with Satterthwaite degrees of freedom.
sim_form <- function(a,pair,n,seed,reps=4096L) {
  set.seed(seed,"Mersenne-Twister","Inversion","Rejection")
  stopifnot(n%%2L==0,reps%%64L==0)
  do.call(rbind,lapply(seq_len(reps/64L),function(batch) {
    theta <- rnorm(n*64L)
    ba <- rep(rep(c(FALSE,TRUE),each=n/2L),64L) & a$balanced
    total <- function(items,extra) {
      p <- prob(theta,items,extra)
      matrix(rowSums(matrix(runif(length(p)),nrow(p))<p),n)
    }
    A <- total(pair$A,a$practice*ba)
    B <- total(pair$B,a$shift+a$practice*(!ba))
    D <- 4*(B-A)
    if(a$balanced) {
      h <- n/2L
      v1 <- apply(D[1:h,,drop=FALSE],2,var)/h
      v2 <- apply(D[h+1:h,,drop=FALSE],2,var)/h
      se <- sqrt(v1+v2)/2
      df <- (h-1)*(v1+v2)^2/(v1^2+v2^2)
    } else {
      se <- sqrt(apply(D,2,var)/n)
      df <- rep(n-1,64L)
    }
    data.frame(estimate=colMeans(D),se,df,
      A_only=colSums(A>=18 & B<18),B_only=colSums(A<18 & B>=18),
      A20_only=colSums(A>=20 & B<20),B20_only=colSums(A<20 & B>=20))
  }))
}

if(sys.nframe()==0L) {
  out <- commandArgs(TRUE)[1]
  cfg <- settings_forms()
  grid <- expand.grid(scenario=seq_len(nrow(cfg$cases)),n=c(80L,320L,1280L))
  grid$seed <- 7630000L+seq_len(nrow(grid))
  cores <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("STUDY_CORES","4"))
  draws <- parallel::mclapply(seq_len(nrow(grid)),function(i) {
    a <- cfg$cases[grid$scenario[i],]
    z <- sim_form(a,cfg$selected$forms[[a$pair]],grid$n[i],grid$seed[i])
    cat(format(Sys.time(),"%T"),i,a$case,grid$n[i],nrow(z),"\n")
    z
  },mc.cores=cores,mc.set.seed=FALSE,mc.preschedule=FALSE)
  stopifnot(all(vapply(draws,is.data.frame,TRUE)))
  saveRDS(list(cfg=cfg,grid=grid,bank=bank,draws=draws,R=R.version.string,
    code=tools::md5sum("validation/parallel_forms.R")),file.path(out,"parallel_forms.rds"))
}
