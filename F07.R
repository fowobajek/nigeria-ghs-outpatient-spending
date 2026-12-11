#!/usr/bin/env Rscript
# Nigeria GHS-Panel Wave 5 | F07 | Standalone SAP implementation | v0.3 | 2026-12-11
study <- "F07"
# Public copy omits the private audit targets in record() calls.
# Run from any directory. Each script includes all of its own derivation and validation code.
args <- commandArgs(trailingOnly = TRUE)
test <- identical(args, "--self-test")
if (!test && (length(args) < 3 || args[1] != "--run" || length(args) > 4)) {
  cat("Usage: Rscript study.R --self-test\n",
      "       Rscript study.R --run RELEASE_DIRECTORY NEW_OUTPUT_DIRECTORY [OPTIONAL_STUDY_INPUT]\n")
  quit(status = if (length(args) && !identical(args, "--help")) 2 else 0)
}
if (!requireNamespace("haven", quietly = TRUE)) stop("Install the haven package.")
stopifnot(length(args) != 4 || study %in% c("F07","F15"))
frame <- NULL
psus <- NULL
design_df <- NA_integer_
read_log <- list()
checks <- list()
linkage <- list()
estimates <- list()
record <- function(label, actual, expected = NA_real_) {
  checks[[length(checks)+1L]] <<- data.frame(check=label, observed=actual, audited=expected)
  if (!test && is.finite(expected) && actual != expected)
    stop(sprintf("%s: observed %s, expected %s for v03. Reconcile release or derivation.", label, actual, expected))
}
read_module <- function(name) {
  path <- file.path(input, paste0(name, ".sav"))
  if (!file.exists(path)) stop("Missing input: ", path)
  read_log[[name]] <<- data.frame(file=basename(path), md5=unname(tools::md5sum(path)))
  as.data.frame(haven::read_sav(path, user_na=FALSE))
}
save_table <- function(x, name) write.csv(x, file.path(stage, paste0(name,".csv")), row.names=FALSE, na="")
keys <- function(x, cols) {
  stopifnot(all(cols %in% names(x)), !anyNA(x[cols]))
  do.call(paste, c(unname(as.list(x[cols])), sep="/"))
}
join <- function(x, y, cols, add, label) {
  stopifnot(all(add %in% names(y)), !any(add %in% names(x)))
  left <- keys(x,cols); right <- keys(y,cols)
  if (anyDuplicated(right)) stop(label, ": duplicated source key")
  i <- match(left,right)
  linkage[[length(linkage)+1L]] <<- data.frame(join=label, rows=nrow(x), matched=sum(!is.na(i)), unmatched=sum(is.na(i)))
  for (v in add) x[[v]] <- y[[v]][i]
  x
}
person_key <- c("hhid","indiv")
roster <- function(visit) {
  x <- read_module(paste0("sect1_",visit,"w5"))
  stopifnot(!anyDuplicated(keys(x,person_key)))
  x[x$NEWMEMBER %in% 1 | (x$NEWMEMBER %in% 0 & x$s1q4 %in% 1),,drop=FALSE]
}
binary <- function(x) ifelse(x %in% 1,1,ifelse(x %in% 2,0,NA_real_))
nonneg <- function(x) is.finite(x) & x >= 0
init_frame <- function() {
  cv <- read_module("secta_plantingw5")
  stopifnot(!anyDuplicated(keys(cv,"hhid")))
  f <- cv[is.finite(cv$wt_cross_wave5) & cv$wt_cross_wave5>0,,drop=FALSE]
  f$ps <- keys(f,c("strata","cluster"))
  psus <<- unique(f[c("ps","strata")])
  counts <- table(psus$strata)
  stopifnot(all(counts >= 2))
  design_df <<- nrow(psus) - length(counts)
  record("Positive-weight households",nrow(f))
  record("Original planting PSUs",nrow(psus))
  record("Full-design degrees of freedom",design_df)
  frame <<- f
}
design_fields <- function(x) {
  i <- match(x$hhid,frame$hhid)
  x$w <- frame$wt_cross_wave5[i]
  x$ps <- frame$ps[i]
  x
}

# First-stage Taylor linearisation of weighted domain means. Every original PSU
# receives an influence total, including zero for absent/out-of-domain records.
# Adding influence vectors before computing variance retains paired covariance.
ratio <- function(d, value, domain=TRUE) {
  ok <- rep_len(domain,nrow(d)) %in% TRUE & is.finite(value) & is.finite(d$w)
  stopifnot(length(value)==nrow(d))
  x <- as.numeric(value[ok]); w <- d$w[ok]; p <- d$ps[ok]
  u <- rep(0,nrow(psus)); m <- NA_real_
  if (length(w)) {
    m <- weighted.mean(x,w)
    a <- rowsum(w*(x-m)/sum(w),p,reorder=FALSE)
    u[match(rownames(a),psus$ps)] <- a[,1]
  }
  list(m=m,u=u,rows=which(ok), ps=unique(p), event=unique(p[x!=0]), other=unique(p[x==0]),
       cases=sum(x!=0),hh=unique(d$hhid[ok]))
}
linear_se <- function(u) {
  by_stratum <- split(u, psus$strata)
  sqrt(sum(vapply(by_stratum,function(v) length(v)*var(v),numeric(1))))
}
# For quantitative means, strictly positive observations in two distinct
# PSUs support reporting. A zero observation is not required for amounts.
mean_supported <- function(r) length(r$event)>=2
report <- function(label,r,unit="mean",multiplier=1,ref=NULL,binary_terms=FALSE,flow=FALSE) {
  m <- r$m; u <- r$u
  binary <- unit=="percent" || binary_terms
  supported <- function(z) mean_supported(z) && (!binary || length(z$other)>=2)
  suppressed <- !supported(r)
  boundary_flow <- flow && length(r$rows)>0 && r$m %in% c(0,1)
  if(boundary_flow) suppressed <- FALSE
  allrows <- r$rows; allps <- r$ps; allhh <- r$hh
  if (!is.null(ref)) {
    m <- m-ref$m; u <- u-ref$u
    suppressed <- suppressed || !supported(ref)
    allrows <- union(allrows,ref$rows); allps <- union(allps,ref$ps); allhh <- union(allhh,ref$hh)
  }
  se <- linear_se(u)
  crit <- qt(.975,design_df)
  ci <- c(NA_real_,NA_real_)
  if (is.finite(m) && !suppressed && length(allps)>=2) {
    if (unit=="percent") {
      if (m>0 && m<1) ci <- plogis(qlogis(m)+c(-1,1)*crit*se/(m*(1-m)))
    } else ci <- m+c(-1,1)*crit*se
  }
  estimates[[length(estimates)+1L]] <<- data.frame(measure=label,unit=unit,n=length(allrows),
    households=length(allhh),PSUs=length(allps),nonzero_n=r$cases,nonzero_PSUs=length(r$event),
    zero_PSUs=length(r$other),reference_n=if(is.null(ref)) NA_integer_ else length(ref$rows),
    reference_nonzero_PSUs=if(is.null(ref)) NA_integer_ else length(ref$event),
    reference_zero_PSUs=if(is.null(ref)) NA_integer_ else length(ref$other),
    estimate=if(suppressed) NA_real_ else m*multiplier,lower95=ci[1]*multiplier,upper95=ci[2]*multiplier,
    status=if (!is.finite(m)) "empty domain" else if(suppressed) "sparse; internal counts only" else if(boundary_flow) "observed coverage boundary; interval unavailable" else if(anyNA(ci)) "precision unavailable" else "estimated")
  invisible(r)
}
average <- function(label,d,x,domain=TRUE) report(label,ratio(d,x,domain))
prop <- function(label,d,x,domain=TRUE) report(label,ratio(d,x,domain),"percent",100)
same <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-9)))
# Optional synthetic cross-check of variance against a separately implemented
# stratified svymean, including PSUs with zero domain contribution.
check_engine <- function() {
  if (!requireNamespace("survey",quietly=TRUE)) stop("Self-test requires the survey package.")
  g <- design_fields(frame); g$v <- seq_len(nrow(g)) %% 5; g$in_domain <- seq_len(nrow(g)) %% 4 != 0 & g$ps != psus$ps[1]
  z <- ratio(g,g$v,g$in_domain)
  des <- survey::svydesign(~cluster,strata=~strata,weights=~w,nest=TRUE,data=g)
  independent <- survey::svymean(~v,subset(des,in_domain))
  same(z$m,coef(independent)); same(linear_se(z$u),survey::SE(independent))
  g$den1 <- as.integer(g$in_domain); g$den2 <- as.integer(g$sector==1)
  g$num1 <- g$v*g$den1; g$num2 <- g$v*g$den2
  gdes <- survey::svydesign(~cluster,strata=~strata,weights=~w,nest=TRUE,data=g)
  totals <- survey::svytotal(~num1+den1+num2+den2,gdes)
  ref <- survey::svycontrast(totals,quote(num1/den1-num2/den2))
  z2 <- ratio(g,g$v,g$den2==1)
  same(z$m-z2$m,coef(ref)); same(linear_se(z$u-z2$u),survey::SE(ref))
  # Exercise the actual reporter, then discard fixture-only report rows.
  prior <- estimates
  on.exit(estimates <<- prior,add=TRUE)
  h <- g[!duplicated(g$ps),]
  amount <- as.numeric(seq_len(nrow(h))==1L)*5
  limited <- average("test sparse amount",h,amount)
  last <- function() tail(estimates,1)[[1]]
  stopifnot(is.na(last()$estimate),is.na(last()$lower95),last()$nonzero_PSUs==1)
  ample <- average("test positive-only amount",h,seq_len(nrow(h)))
  stopifnot(is.finite(last()$estimate),is.finite(last()$upper95),last()$zero_PSUs==0)
  report("test reference arm",ample,ref=limited)
  stopifnot(is.na(last()$estimate))
  prop("test substantive proportion",h,rep(TRUE,nrow(h)))
  stopifnot(is.na(last()$estimate))
  report("test perfect coverage",ratio(h,rep(TRUE,nrow(h))),"percent",100,flow=TRUE)
  stopifnot(last()$estimate==100,is.na(last()$upper95))
  report("test zero coverage",ratio(h,rep(FALSE,nrow(h))),"percent",100,flow=TRUE)
  stopifnot(last()$estimate==0,is.na(last()$lower95))

}

# Row identifiers are confined to this owner-only subdirectory. Ordinary
# output tables contain aggregate counts.
restricted_rows <- function(data, excluded, reason, name) {
  stopifnot(length(excluded)==nrow(data),!anyNA(excluded),length(reason)==nrow(data))
  id <- intersect(c("hhid","indiv"),names(data))
  rows <- data[excluded,id,drop=FALSE]
  rows$reason <- as.character(reason[excluded])
  rows$positive_design_weight <- is.finite(data$w[excluded])
  stopifnot(!anyDuplicated(keys(rows,id)),all(!is.na(rows$reason) & nzchar(rows$reason)))
  folder <- file.path(stage,"restricted")
  if (!dir.exists(folder) && !dir.create(folder,mode="0700")) stop("Cannot create restricted audit directory")
  target <- file.path(folder,paste0(name,".csv"))
  write.csv(rows,target,row.names=FALSE)
  if (.Platform$OS.type=="unix" && !Sys.chmod(target,"0600")) stop("Cannot protect exclusion log")
  if(test) {
    saved <- read.csv(target,stringsAsFactors=FALSE)
    stopifnot(nrow(saved)==sum(excluded),identical(as.character(saved$reason),rows$reason),
              identical(names(saved),c(id,"reason","positive_design_weight")))
  }
}
illness_reason <- function(linked,classified,q5_no,reason,downstream) {
  why <- rep("unresolved illness screen",length(linked))
  why[q5_no & downstream] <- "Q5 no with downstream illness or provider"
  why[q5_no & reason] <- "Q5 no with illness or injury consultation reason"
  why[!linked] <- "no linked health interview"
  why[classified] <- NA_character_
  why
}
get_health <- function() {
  r <- roster("planting")
  h <- read_module("sect3_plantingw5"); h$linked_health <- TRUE
  vars <- grep("^s3q",names(h),value=TRUE)
  a <- design_fields(join(r,h,person_key,c(vars,"linked_health"),"current roster to planting health"))
  reasons <- as.matrix(a[paste0("s3q4_",1:3)])
  reason <- a$s3q3 %in% 1 & rowSums(reasons==1 | reasons==2,na.rm=TRUE)>0
  conflict <- a$s3q5 %in% 2 & (reason | !is.na(a$s3q6_1) | !is.na(a$s3q9_1))
  a$ill <- !conflict & (reason | a$s3q5 %in% 1)
  a$classified <- !conflict & (a$ill | a$s3q5 %in% 2)
  a$illness_exclusion <- illness_reason(a$linked_health %in% TRUE,a$classified,
    a$s3q5 %in% 2,reason,!is.na(a$s3q6_1) | !is.na(a$s3q9_1))
  restricted_rows(a,!a$classified,a$illness_exclusion,"illness_exclusions")
  if(test) {
    probe <- illness_reason(c(TRUE,TRUE,FALSE,TRUE,TRUE),c(FALSE,FALSE,FALSE,FALSE,TRUE),
      c(TRUE,TRUE,FALSE,FALSE,FALSE),c(TRUE,FALSE,FALSE,FALSE,FALSE),c(TRUE,TRUE,FALSE,FALSE,FALSE))
    stopifnot(identical(probe,c("Q5 no with illness or injury consultation reason",
      "Q5 no with downstream illness or provider","no linked health interview","unresolved illness screen",NA_character_)))
  }
  codes <- attr(h$s3q9_1,"labels")
  if (!all(c(1,3,8,11) %in% codes)) stop("Unexpected provider dictionary")
  a$provider <- a$s3q9_1 %in% setdiff(codes,1)
  a$nobody <- a$s3q9_1 %in% 1 & is.na(a$s3q9_2)
  a$B <- ifelse(a$provider,1,ifelse(a$nobody,0,NA_real_))
  a$cost <- ifelse(a$provider,0,ifelse(a$nobody,binary(a$s3q9a__3),NA_real_))
  record("Roster in design",sum(is.finite(a$w)))
  record("Unresolved Q5 or downstream conflict",sum(!a$classified & is.finite(a$w)))
  record("Ill members in design",sum(a$ill & is.finite(a$w)))
  record("Q5 skipped after consultation for illness",sum(reason & is.na(a$s3q5)))
  record("Q5 no with illness reason",sum(a$s3q5 %in% 2 & reason))
  record("Q5 no with downstream illness/provider but no illness reason",sum(conflict & !reason))
  record("Unlinked current members",sum(!(a$linked_health %in% TRUE)))
  record("Conflicting provider positions",sum(a$s3q9_1 %in% 1 & !is.na(a$s3q9_2)))
  a
}

analyse <- function() {
  d <- get_health(); cv <- read_module("secta_plantingw5"); welfare <- read_module("totcons_final")
  h <- design_fields(join(cv[cv$interview_result %in% 1,"hhid",drop=FALSE],welfare,"hhid",
    c("health31","totcons_adj","hhsize"),"completed households to consumption"))
  named <- d$ill & d$provider
  drug <- ifelse(d$s3q16 %in% 2,0,
    ifelse(d$s3q16 %in% 1 & nonneg(d$s3q17) & nonneg(d$s3q17a),d$s3q17+d$s3q17a,NA_real_))
  outlay <- ifelse(named & nonneg(d$s3q12),d$s3q12+drug,
                   ifelse((d$classified & !d$ill) | (d$ill & d$nobody),0,NA_real_))
  inpatient <- ifelse(d$s3q18 %in% 2,0,ifelse(d$s3q18 %in% 1 & nonneg(d$s3q20),d$s3q20,NA_real_))
  transport <- ifelse(!named | d$s3q10 %in% 9,0,
    ifelse(is.finite(d$s3q10) & nonneg(d$s3q13),d$s3q13,NA_real_))
  barrier <- ifelse(d$classified & !d$ill,0,ifelse(d$ill,d$cost,NA_real_))
  # Sums propagate any unresolved required amount. Empty routes contribute to
  # recorded sums while a separate indicator preserves their structural status.
  summarize <- function(x,fun) {
    v <- tapply(x,d$hhid,fun); as.numeric(v[as.character(h$hhid)])
  }
  h$out <- summarize(outlay,sum); h$inpatient <- summarize(inpatient,sum)
  h$transport <- summarize(transport,sum); h$route <- summarize(named,any)
  h$barrier <- summarize(barrier,max)
  all_ok <- summarize(d$linked_health %in% TRUE & is.finite(outlay) & is.finite(inpatient) & is.finite(barrier),all)
  dom <- all_ok %in% 1 & is.finite(h$totcons_adj) & h$totcons_adj>0 & is.finite(h$hhsize) & h$hhsize>0
  member_complete <- d$linked_health %in% TRUE & is.finite(barrier) & is.finite(outlay) & is.finite(inpatient)
  member_reason <- ifelse(!is.finite(barrier),"unresolved barrier",
    ifelse(!is.finite(outlay),"unresolved outpatient route or amount","unresolved inpatient route or amount"))
  member_reason[!d$classified] <- d$illness_exclusion[!d$classified]
  restricted_rows(d,!member_complete,member_reason,"incomplete_members")
  hh_reason <- ifelse(!is.finite(h$w),"outside positive-weight design",
    ifelse(!h$hhid %in% d$hhid,"no current roster member",
    ifelse(!(all_ok %in% 1),"at least one incomplete member","missing or invalid welfare denominator")))
  restricted_rows(h,!(dom & is.finite(h$w)),hh_reason,"primary_household_exclusions")
  category <- ifelse(h$route==0,"no routed observation",ifelse(h$out==0,"observed zero","positive"))
  primary <- h$barrier==1 & h$out==0
  record("Joint welfare, affordability and spending domain",sum(dom & is.finite(h$w)))
  record("Homes with unresolved member data among design-linked welfare households",
    sum(is.finite(h$w) & is.finite(h$totcons_adj) & !dom))
  main <- prop("Primary: cost barrier and zero recorded outpatient spending",h,primary,dom)
  for (cat in c("positive","observed zero","no routed observation")) {
    for (b in 0:1) prop(paste("Barrier",b,"and",cat),h,h$barrier==b & category==cat,dom)
    prop(paste("Among barrier households:",cat),h,category==cat,dom & h$barrier %in% 1)
  }
  component <- lapply(c("observed zero","no routed observation"),function(cat)
    ratio(h,h$barrier==1 & category==cat,dom))
  same(sum(vapply(component,function(z) z$m,numeric(1))),main$m)
  same(sum(vapply(component,function(z) z$cases,numeric(1))),main$cases)
  # Reconcile the person-level amounts separately for each eligible household.
  totals <- rowsum(outlay,d$hhid,reorder=FALSE)
  same(h$out[dom],totals[match(h$hhid[dom],rownames(totals)),1])
  stopifnot(!anyDuplicated(h$hhid))
  joint <- do.call(rbind,estimates)
  joint <- joint[startsWith(joint$measure,"Barrier ") | startsWith(joint$measure,"Primary:"),]
  joint$contributes_to_joint <- joint$measure %in% c("Barrier 1 and observed zero","Barrier 1 and no routed observation")
  save_table(joint,"primary_household_table")
  prop("Joint flag among households reaching spending questions",h,primary,dom & h$route %in% 1)
  prop("Joint flag including travel",h,h$barrier==1 & h$out+h$transport==0,dom & is.finite(h$transport))
  prop("Admitted in previous 12 months",d,binary(d$s3q18))
  average("12-month inpatient payment per admitted member, naira",d,d$s3q20,d$s3q18 %in% 1 & nonneg(d$s3q20))
  average("Annual recorded inpatient payments per eligible household, naira",h,h$inpatient,dom)
  average("Released health31 welfare component, released units",h,h$health31,dom & nonneg(h$health31))
  if (length(args)==4 || test) {
    # Optional household-specific calibration supplied after price and
    # reimbursement verification. Separate factors allow differing recall windows.
    path <- if(test) file.path(input,"calibration.csv") else args[4]
    cal <- read.csv(path); read_log[["calibration"]] <<- data.frame(file=basename(path),md5=unname(tools::md5sum(path)))
    fields <- c("outpatient_price_factor","inpatient_price_factor","outpatient_reimb_28d","inpatient_reimb_12m","basis_note")
    h <- join(h,cal,"hhid",fields,"optional harmonisation to households")
    ok <- is.finite(h$outpatient_price_factor) & h$outpatient_price_factor>0 &
          is.finite(h$inpatient_price_factor) & h$inpatient_price_factor>0 &
          nonneg(h$outpatient_reimb_28d) & h$outpatient_reimb_28d<=h$out &
          nonneg(h$inpatient_reimb_12m) & h$inpatient_reimb_12m<=h$inpatient &
          !is.na(h$basis_note) & nzchar(trimws(h$basis_note))
    if(any(dom & !ok)) stop("Incomplete or inconsistent harmonisation for eligible households")
    adjusted <- (h$out-h$outpatient_reimb_28d)*365/28*h$outpatient_price_factor +
                (h$inpatient-h$inpatient_reimb_12m)*h$inpatient_price_factor
    for(th in c(.10,.25)) prop(paste("Projected recorded net spending share above",th),
      h,adjusted/(h$totcons_adj*h$hhsize)>th,dom)
    writeLines(unique(h$basis_note[dom]),file.path(stage,"price_and_reimbursement_basis.txt"))
  } else writeLines("No documented household price/reimbursement calibration supplied. Threshold estimates withheld.",
                    file.path(stage,"financial_thresholds.txt"))
  if(test) {
    stopifnot(all(c("positive","observed zero","no routed observation") %in% category[dom]))
    stopifnot(!dom[h$hhid==2],dom[h$hhid==6],h$route[h$hhid==6]==0,
              dom[h$hhid==7],h$route[h$hhid==7]==1,h$out[h$hhid==7]==0,
              h$out[h$hhid==8]==120)
  }
}

# Standalone fictional fixture. Source records are written to R's temporary
# directory as SPSS files, so self-test exercises the actual reader and joins.
make_fixture <- function() {
  cv <- data.frame(hhid=1:48,cluster=rep(1:8,each=6),strata=rep(1:2,each=24),
    wt_cross_wave5=1+((1:48)%%3)/4,sector=1+(1:48)%%2,interview_result=1,zone=rep(1:2,each=24))
  save_sav <- function(name,x) haven::write_sav(x,file.path(input,paste0(name,".sav")))
  save_sav("secta_plantingw5",cv)
  p <- cv[rep(1:48,each=3),c("hhid","zone","sector")]
  p$indiv <- rep(1:3,48); p$NEWMEMBER <- as.numeric(p$indiv==3); p$s1q4 <- ifelse(p$NEWMEMBER==0,1,NA_real_)
  p$s1q2 <- 1+(p$hhid+p$indiv)%%2; p$s1q6 <- c(34,66,15)[p$indiv]
  p$s1q6[p$hhid==1 & p$indiv==1] <- 14

  save_sav("sect1_plantingw5",p)
  h <- p[person_key]; id <- seq_len(nrow(h)); kind <- h$hhid %% 6
  # Houses in group 0 have no spending route. Group 1 mixes a zero-cost
  # provider with a nonconsulter; group 2 has multiple positive outlays.
  provider <- kind %in% c(2,3,4) | (kind==1 & h$indiv!=1)
  ill <- !(kind==5 & h$indiv!=1)
  nobody <- ill & !provider
  h$s3q1 <- 1+id%%2; h$s3q3 <- ifelse(provider | id%%4==0,1,2)
  h$s3q4_1 <- ifelse(h$s3q3==1,ifelse(provider & id%%2==0,1,4),NA_real_)
  h$s3q4_2 <- h$s3q4_3 <- NA_real_
  h$s3q5 <- ifelse(h$s3q4_1 %in% 1,NA_real_,ifelse(ill,1,2))
  h$s3q6_1 <- ifelse(ill,2,NA_real_)
  pc <- ifelse(provider,ifelse(id%%3==0,11,3),ifelse(nobody,1,NA_real_))
  h$s3q9_1 <- haven::labelled(pc,c(nobody=1,doctor=3,pharmacist=8,chemist=11))
  h$s3q9_2 <- NA_real_; h$s3q10 <- haven::labelled(ifelse(provider,ifelse(id%%2==0,9,1),NA_real_),c(home=9,hospital=1))
  h$s3q7 <- ifelse(ill,1+id%%2,NA_real_); h$s3q8 <- ifelse(h$s3q7==1,id%%25,NA_real_)
  h$s3q18 <- ifelse(id%%13==0,1,2); h$s3q19 <- ifelse(h$s3q18==1,3,NA_real_)
  for(j in 1:11) h[[paste0("s3q9a__",j)]] <- ifelse(nobody,ifelse((id+j)%%3==0,1,2),NA_real_)
  h$s3q9a__3 <- ifelse(nobody,ifelse(h$indiv==1,1,2),NA_real_)
  h$s3q12 <- ifelse(provider,ifelse(kind==1,0,20),NA_real_)
  h$s3q13 <- ifelse(provider & h$s3q10 %in% 1,5,NA_real_)
  h$s3q16 <- ifelse(provider,ifelse(kind==1,2,1),NA_real_)
  h$s3q17 <- ifelse(h$s3q16 %in% 1,10,NA_real_); h$s3q17a <- h$s3q17
  h$s3q20 <- ifelse(h$s3q18==1,50,NA_real_)
  h$s3q5[1] <- 2  # contradiction with downstream illness/provider
  save_sav("sect3_plantingw5",h)

  welfare <- data.frame(hhid=cv$hhid,totcons_adj=5000,hhsize=3,health31=50)
  save_sav("totcons_final",welfare)
  cal <- data.frame(hhid=cv$hhid,outpatient_price_factor=1,inpatient_price_factor=1,
    outpatient_reimb_28d=0,inpatient_reimb_12m=0,basis_note="Synthetic same-price unreimbursed payments")
  write.csv(cal,file.path(input,"calibration.csv"),row.names=FALSE)
  # A separate household has a missing required drug payment.
  h$s3q17[h$hhid==2 & h$indiv==2] <- NA_real_; save_sav("sect3_plantingw5",h)
}

run <- function() {
  if(test) {
    input <<- tempfile(paste0(study,"_fictional_")); dir.create(input)
    on.exit(unlink(input,recursive=TRUE),add=TRUE)
    make_fixture()
    destination <- file.path(input,"synthetic_results")
  } else {
    input <<- normalizePath(args[2],mustWork=TRUE)
    if(!dir.exists(input)) stop("Expected a release directory")
    destination <- path.expand(args[3])
  }
  if(file.exists(destination)) stop("Output already exists. Supply a new directory.")
  parent <- dirname(destination)
  if(!dir.exists(parent) && !dir.create(parent,recursive=TRUE)) stop("Cannot create output parent")
  stage <<- tempfile(paste0(".",study,"_"),tmpdir=parent)
  if(!dir.create(stage,mode="0700")) stop("Cannot create staging directory")
  on.exit(if(dir.exists(stage)) unlink(stage,recursive=TRUE),add=TRUE)
  diagnose <- function(e) {
    if (!test) {
      folder <- paste0(destination,"_diagnostics")
      if (file.exists(folder)) folder <- tempfile(paste0(basename(folder),"_"),tmpdir=parent)
      if (dir.create(folder,mode="0700")) {
        message("Failure diagnostics: ",folder)
        if(length(checks)) write.csv(do.call(rbind,checks),file.path(folder,"checks.csv"),row.names=FALSE)
        private <- file.path(stage,"restricted")
        if(dir.exists(private) && !file.rename(private,file.path(folder,"restricted")))
          warning("Could not retain restricted exclusions in failure diagnostics")
        writeLines(conditionMessage(e),file.path(folder,"failure.txt"))
      }
    }
    stop(conditionMessage(e),call.=FALSE)
  }
  tryCatch({
  init_frame()
  if(test && study!="F42") check_engine()
  analyse()
  },error=diagnose)
  save_table(do.call(rbind,checks),"denominator_checks")
  save_table(do.call(rbind,linkage),"linkage")
  save_table(do.call(rbind,read_log),"input_manifest")
  # Freeze a per-study snapshot of the investigator-maintained history.
  history_path <- Sys.getenv("GHS_STUDY_HISTORY_CSV")
  history <- data.frame(study=study,date_utc="2026-12-11",event="protocol amendment",
    inspection_stage="before primary analysis",detail="Pre-analysis reporting and audit revision",
    basis="Final pre-analysis check",stringsAsFactors=FALSE)
  if (nzchar(history_path)) {
    ledger <- read.csv(history_path,colClasses="character",na.strings=character())
    stopifnot(all(names(history) %in% names(ledger)))
    history <- ledger[ledger$study %in% c(study,"ALL"),names(history),drop=FALSE]
    if(!nrow(history)) stop("Study history contains no entries for ",study)
  }
  save_table(history,"study_history")
  save_table(history[history$event=="deviation",,drop=FALSE],"deviation_log")
  if(length(estimates)) save_table(do.call(rbind,estimates),"survey_estimates")
  writeLines(c(paste("Study",study),"Nigeria GHS-Panel Wave 5 v03",
    paste("Execution time (UTC)",format(Sys.time(),tz="UTC",usetz=TRUE)),
    paste("Synthetic fixture",test),paste("haven",packageVersion("haven")),
    "Restricted exclusion logs contain roster keys. Keep them within controlled storage. Review aggregate cells and related margins before release.",
    capture.output(sessionInfo())),file.path(stage,"run_record.txt"))
  if(file.exists(destination) || !file.rename(stage,destination)) stop("Could not commit completed outputs")
  message(if(test) paste(study,"synthetic end-to-end checks passed") else paste("Completed",study,"in",destination))
}
run()
