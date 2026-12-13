# Run at the repository root with Rscript --vanilla validation/fit_parameter_references.R INPUT_DIR
# Supply the three downloads below as vst.xlsx, afc.csv, elp.zip. Only summaries are distributed.
# The public view link for the second file is in Senaldi et al., Data availability.
library(lme4)
source("R/utils_math.R")
root <- commandArgs(TRUE)[1]
sources <- data.frame(
  file = c("vst.xlsx","afc.csv","elp.zip"),
  doi = c("10.1093/applin/amae087","10.1017/S1366728926101059","10.3758/BF03193014"),
  url = c("https://osf.io/download/rvcfs/",
          "https://osf.io/download/2gaum/?view_only=043e6461d25f4e73a6761bf46224d2ad",
          "https://osf.io/eu5ca/download"),
  md5 = c("462e360b1a4ffc0a76e742225e69ff8d","048e49e3f120b768168a3ebc14811b6e","67df415df13d5cd91751128de147de3e"))
files <- file.path(root,sources$file)
stopifnot(identical(unname(tools::md5sum(files)),sources$md5))
estimate <- function(d, task, format, src, chance=0) {
  stopifnot(!anyNA(d), !anyDuplicated(d[c("person","item")]), all(d$y %in% 0:1))
  m <- glmer(y ~ 1 + (1|person) + (1|item), data=d, family=mafc_binomial(chance),
             control=glmerControl(optimizer="bobyqa", calc.derivs=TRUE))
  stopifnot(m@optinfo$conv$opt==0, is.null(m@optinfo$conv$lme4$messages), !isSingular(m))
  b <- unname(fixef(m)[1])
  sd <- vapply(VarCorr(m),function(v) sqrt(v[1,1]),0.)
  # For independent random intercepts the first two optimizer parameters are SDs.
  stopifnot(isTRUE(all.equal(unname(sd),unname(getME(m,"theta")))))
  H <- m@optinfo$derivs$Hessian
  stopifnot(min(eigen(H,symmetric=TRUE)$values)>0)
  se <- sqrt(diag(2*solve(H)))
  names(se) <- c(names(sd),"intercept")
  p <- integrate(function(z) mafc_plogis(b+sqrt(sum(sd^2))*z,chance)*dnorm(z),
                 -Inf,Inf,rel.tol=1e-11)$value
  row <- data.frame(task,format,participants=length(unique(d$person)),items=length(unique(d$item)),
    trials=nrow(d),correct=sum(d$y),observed=mean(d$y),cell_probs=p,chance,intercept=b,
    subj_sd=sd[["person"]],item_sd=sd[["item"]],subj_sd_se=se[["person"]],item_sd_se=se[["item"]],
    sources[src,c("doi","url","md5")],lme4=as.character(packageVersion("lme4")),row.names=NULL)
  print(row[1:14])
  row
}
vocabulary <- lapply(c("Recognition","Recall"),function(sheet){
  a <- readxl::read_excel(files[1],sheet=sheet,na=c("","NA"))
  z <- vapply(a[-(1:2)],function(x){
    x <- trimws(as.character(x),whitespace="[\\h\\v]")
    stopifnot(all(is.na(x)|x %in% c("","0","1")))
    as.numeric(x)
  },numeric(nrow(a)))
  ij <- which(!is.na(z),arr.ind=TRUE)
  estimate(data.frame(person=ij[,1],item=ij[,2],y=z[ij]),"l2_vocabulary",tolower(sheet),1)
})
cols <- c("title","day","trial_type","awareness","participant","target_word","trial_num","correct")
x <- read.csv(files[2],colClasses=ifelse(names(read.csv(files[2],nrows=0)) %in% cols,NA,"NULL"))
x <- subset(x,grepl("^3AFC",title) & trial_type=="experimental" & day==1 & awareness=="explicit")
# Require one unambiguous 32-trial session per ID. Keep the first encounter per word.
x <- x[ave(x$trial_num,x$participant,FUN=length)==32,]
stopifnot(!anyDuplicated(x[c("participant","trial_num")]))
x <- x[order(x$trial_num),]
x <- x[!duplicated(x[c("participant","target_word")]),]
afc <- estimate(data.frame(person=x$participant,item=x$target_word,y=x$correct),"3afc","explicit_day1",2,1/3)
# ELP LDT six-field records (see JackEdTaylor/read-elp for the format).
# Systematic 1-in-100 item sample selected before fitting. Keep distinct, unambiguous trials.
read_ldt <- function(file){
  con <- unz(files[3],file)
  on.exit(close(con))
  z <- readLines(con,warn=FALSE,encoding="latin1")
  header <- grep("^Univ,",z)
  session <- strsplit(z[header+1],",",fixed=TRUE)
  id <- vapply(session,function(x) paste(x[1],x[4],sep="_"),"")
  ix <- grep("^[0-9]+,[0-9]+00,[01],[01],[0-9]+,[^,]+$",z)
  if (!length(ix)) return(NULL)
  f <- do.call(rbind,strsplit(z[ix],",",fixed=TRUE))
  data.frame(person=id[findInterval(ix,header)],item=f[,2],word=f[,3],y=as.integer(f[,4]))
}
archive <- unzip(files[3],list=TRUE)$Name
tr <- do.call(rbind,lapply(grep("[.]LDT$",archive,value=TRUE,ignore.case=TRUE),read_ldt))
keys <- tr[c("person","word","item")]
tr <- tr[!duplicated(keys) & !duplicated(keys,fromLast=TRUE),]
lex <- lapply(c("word","nonword"),function(kind){
  d <- tr[tr$word==as.integer(kind=="word"),c("person","item","y")]
  estimate(d,"lexical_decision",kind,3)
})
out <- do.call(rbind,c(vocabulary,list(afc),lex))
for (unit in c("subj","item")) {
  limits <- Map(sd_to_prob_range, out[[paste0(unit,"_sd")]], out$intercept, out$chance)
  out[[paste0(unit,"_low")]] <- vapply(limits,`[[`,0.,1)
  out[[paste0(unit,"_high")]] <- vapply(limits,`[[`,0.,2)
}
write.csv(out,"inst/extdata/parameter_references.csv",row.names=FALSE)
