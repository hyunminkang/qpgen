# Rscript --vanilla tests/mvsusie.R bin/qpgentools [--reference]
# --reference compares with mvsusieR: exactly with 0.0.3.0518 (published commit
# 9f28916), loosely with >= 0.3. QPGEN_TEST_RLIB selects the R library.
# run() pins the published model (--mvsusie-residual total --mvsusie-pip-min-lbf 0)
# unless legacy=FALSE, and the null start (--mvsusie-start default) unless start is
# given; the defaults are checked against testlib/mvsusie_ref.R.
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
source(file.path(qp_tests_dir(), "testlib", "mvsusie_ref.R"))
a <- test_args()
exe <- a$exe
use_reference <- a$reference
need_tool("bgzip", "tabix")
test_workdir("mvsusie-test-")
set.seed(93782)
n <- 600
p <- 18
iid <- sprintf("S%04d", seq_len(n))
G <- matrix(rbinom(n*p, 2, 0.35), n, p)
G[,2] <- G[,1]  # Deliberately indistinguishable candidate variants.
covar <- rnorm(n)
noise <- qr.resid(qr(cbind(1, covar, G)), matrix(rnorm(2*n), n, 2))
noise[,2] <- .35*noise[,1] + sqrt(1-.35^2)*noise[,2]
# A shared signal with a much weaker second effect, plus one singleton per trait.
x <- 1 + 1.5*covar + as.numeric(.70*scale(G[,1]) + .43*scale(G[,7])) + noise[,1]
y <- 10 + 1.9*(-.9*covar + as.numeric(.13*scale(G[,1]) + .75*scale(G[,4])) + noise[,2])
x[1:7] <- NA
y[8:13] <- NA
keep <- complete.cases(x,y)
dsg <- qr(cbind(1,covar[keep]))
gr <- qr.resid(dsg,G[keep,])
yr <- qr.resid(dsg,cbind(x[keep],y[keep]))
trait_sd <- apply(yr,2,sd)
Y <- scale(yr)
tab <- write_table
phenos <- function(x,y,path) tab(data.frame(FID=0,IID=iid,X=x,Y=y),path)
phenos(x,y,"pheno")
tab(data.frame(FID=0,IID=iid,C=covar),"cov")
write_plink1(cbind(G,0L), iid=iid)

legacy_flags <- c("--mvsusie-residual","total","--mvsusie-pip-min-lbf","0")
run <- function(prefix,extra=character(),pheno="pheno",trait1="X",trait2="Y",ok=TRUE,
                region=paste0("1:1-",p),L=5L,legacy=TRUE,start="default")
    run_twotraits(exe,prefix,c("--pgen","sim.bed","--psam","sim.psam",
        "--pivar","idx.gz","--pheno",pheno,"--cov","cov","--region",region,
        "--trait1",trait1,"--trait2",trait2,"--mvsusie","--susie-L",L,
        "--susie-tol","1e-8","--mvsusie-start",start,if (legacy) legacy_flags,extra),ok=ok)
read_tab <- function(prefix,suffix) read_out(prefix,paste0(".mvsusie.",suffix,".tsv.gz"))
log_of <- function(prefix) paste(readLines(paste0(prefix,".log")),collapse="\n")
run("base","--output-lbf")
s <- read_tab("base","signals")
v <- read_tab("base","snp")
cs <- read_tab("base","cs")
prior <- read_tab("base","prior")
live <- which(s$status!="inactive")
stopifnot(nrow(s)==5L, nrow(v)==p, all(s$n_fit==sum(keep)), all(s$converged==1),
          all(s$status[live]=="reported"), all(is.na(s$p_shared[-live])),
          identical(v$variant,sprintf("1:%d:A:C",seq_len(p))),
          all(v$AN==2*sum(keep)), all(v$n_genotyped==sum(keep)))
near(prior$weight,rep(1/7,7))
near(prior$var_trait1,c(1,0,rep(1,5)))
near(prior$var_trait2,c(0,1,rep(1,5)))
near(prior$cov_12,c(0,0,0,.25,.5,.75,1))
near(s$residual_corr,rep(cor(Y)[1,2],5))
stopifnot(all(s$residual_mode=="total"), all(s$residual_var_trait1==1), all(s$residual_var_trait2==1),
          identical(s$in_pip,as.integer(s$status!="inactive")))
near(v$pip_any_all,v$pip_any,1e-12)
# Golden reference values from the pinned R model. This also tests the command
# when that optional package isn't installed.
near(s$prior_variance,c(.33222866778317,.18225400013972,.09164493943027,0,0),2e-6)
near(s$p_shared[live], c(1-.7912319929,1-.08505636914,1-.6691575902),1e-5)
near(v$pip_any[c(1,2,4,7)],c(.5,.5,1,1))
stopifnot(identical(sort(cs$variant),sort(v$variant[c(1,2,4,7)])),
          all(v$pip_both_traits <= pmin(v$pip_trait1,v$pip_trait2)+1e-9))
near(cs$prob_given_active[cs$cs_size==2],c(.5,.5))
near(s$p_trait1_only[live]+s$p_trait2_only[live]+s$p_shared[live],rep(1,3))

# Round trip the exported covariance matrix file and exercise symmetric trait ordering.
run("swap",c("--mvsusie-prior","base.mvsusie.prior.tsv.gz"),trait1="Y",trait2="X")
reverse <- read_tab("swap","snp")
near(reverse$mean_beta_trait1,v$mean_beta_trait2)
near(reverse$pip_trait2,v$pip_trait1)

# Custom negative rank-one kernel, exact zero slab, and a noncanonical noise covariance.
custom <- data.frame(name=c("null","axis1","axis2","opposite"),
                     weight=c(.25,.2,.15,.4),var_trait1=c(0,1,0,1),
                     cov_12=c(0,0,0,-.25),var_trait2=c(0,0,1,.0625))
tab(custom,"custom.tsv")
run("custom", c("--mvsusie-prior","custom.tsv","--mvsusie-residual-corr","-0.2","--output-lbf"))
custom_s <- read_tab("custom","signals")
live_c <- which(custom_s$status!="inactive")
near(rowSums(custom_s[live_c,c("p_null","p_trait1_only","p_trait2_only","p_shared")]),
     rep(1,length(live_c)))
near(custom_s$residual_corr,rep(-.2,5))
stopifnot(all(custom_s$residual_mode=="fixed"))
stopifnot(all(custom_s$p_null[live_c]>=0))

# Integrate a one-step, multi-SNP Gaussian mixture independently. Includes a null
# that competes for probability, an exactly rank-one slab, and identical LD columns.
weak <- cbind(.12*as.numeric(scale(G[,1]))+noise[,1],-.09*as.numeric(scale(G[,1]))+noise[,2])
weak[!keep,] <- NA
phenos(weak[,1],weak[,2],"weak")
run("explicit_null",c("--mvsusie-prior","custom.tsv","--mvsusie-residual-corr","-0.2",
                      "--mvsusie-max-iter",1,"--susie-min-abs-corr",1,
                      "--output-lbf"),L=1L,pheno="weak")
one <- read_tab("explicit_null","signals")
S <- matrix(c(1,-.2,-.2,1),2) / (sum(keep)-1)
bhat <- crossprod(scale(gr),scale(qr.resid(dsg,weak[keep,])))/(sum(keep)-1)
slab_bfs <- sapply(seq_len(nrow(custom)),function(k) {
    U <- matrix(c(custom$var_trait1[k],rep(custom$cov_12[k],2),custom$var_trait2[k]),2)
    .5*(log(det(S)/det(S+U)) + rowSums((bhat %*% (solve(S)-solve(S+U)))*bhat))
})
weighted <- sweep(exp(slab_bfs-max(slab_bfs)),2,custom$weight,"*")
q <- weighted/sum(weighted)
near(as.numeric(one[1,paste0("p_pattern.",custom$name)]),colSums(q))
# the pattern file against the same integral: per pattern, the mean BF over the variants
one_pat <- read_tab("explicit_null","patterns")
stopifnot(identical(as.character(one_pat$pattern),custom$name), all(one_pat$signal_id==1), all(one_pat$status=="low_purity"))
near(one_pat$pattern_lbf,apply(slab_bfs,2,function(b) max(b)+log(mean(exp(b-max(b))))),1e-8)
near(one_pat$p_pattern,colSums(q),1e-8)
near(one_pat$prior_weight,custom$weight,1e-15)
stopifnot(one_pat$pattern_lbf[1]==0)
near(one$component_lbf,max(slab_bfs)+log(sum(weighted)/p))
stopifnot(one$p_null>.05,one$p_null<.995,one$converged==0,
          one$status=="low_purity",nrow(read_tab("explicit_null","cs"))==0)
zrows <- read_tab("explicit_null","snp")
near(zrows$pip_any,rowSums(q[,-1]))
near(zrows$pip_trait1,q[,2]+q[,4])
near(zrows$pip_trait2,q[,3]+q[,4])
near(zrows$pip_both_traits,q[,4])

bad <- custom
bad$cov_12[4] <- -.6
tab(bad,"bad.tsv")
run("invalid",c("--mvsusie-prior","bad.tsv"),ok=FALSE)
stopifnot(!file.exists("invalid.mvsusie.signals.tsv.gz"))

# Exact null: neither phenotype has any projection onto a genotype column.
phenos(noise[,1],noise[,2],"null")
run("null", pheno="null")
null_pat <- read_tab("null","patterns")
stopifnot(all(read_tab("null","signals")$status=="inactive"),nrow(read_tab("null","cs"))==0,
          all(read_tab("null","snp")$pip_any==0),
          nrow(null_pat)==5*7, all(null_pat$status=="inactive"), all(is.na(null_pat$pattern_lbf)), all(is.na(null_pat$p_pattern)))
for (j in c(p+1L,100L)) {
    run("empty","--output-lbf",region=sprintf("1:%d-%d",j,j))
    stopifnot(all(vapply(c("signals","cs","snp","lbf","patterns"),
                        function(name)nrow(read_tab("empty",name))==0,logical(1))))
}

# The pattern file (.mvsusie.patterns): one row per signal and prior pattern, in the
# order of the signals and of the prior file. For every active signal the pattern
# log BFs and prior weights reproduce the signal's component_lbf and its p_pattern.*;
# with a reference fit f they also equal its pattern log BFs.
check_patterns <- function(prefix, f=NULL, tol=1e-8) {
    sig <- read_tab(prefix,"signals"); pat <- read_tab(prefix,"patterns"); pr <- read_tab(prefix,"prior")
    K <- nrow(pr); L <- nrow(sig); each <- rep(seq_len(L),each=K)
    stopifnot(nrow(pat)==L*K, identical(pat$signal_id,sig$signal_id[each]),
              identical(as.character(pat$pattern),rep(as.character(pr$name),L)),
              identical(as.character(pat$status),as.character(sig$status)[each]),
              all(pat$trait1==sig$trait1[1]), all(pat$trait2==sig$trait2[1]), all(pat$region==sig$region[1]),
              identical(pat$prior_variance,sig$prior_variance[each]),
              identical(pat$component_lbf,sig$component_lbf[each]))
    near(pat$prior_weight,rep(pr$weight,L),1e-15)
    lbf <- matrix(pat$pattern_lbf,L,K,byrow=TRUE); post <- matrix(pat$p_pattern,L,K,byrow=TRUE)
    live <- sig$status!="inactive"; fitted <- pr$weight>0
    # NA: every pattern of an inactive signal, and the log BF of a pattern of weight 0
    stopifnot(all(is.na(lbf[!live,])), all(is.na(post[!live,])), all(is.na(lbf[live,!fitted])),
              all(post[live,!fitted]==0), !anyNA(lbf[live,fitted]), !anyNA(post[live,fitted]))
    w <- pr$weight[fitted]/sum(pr$weight[fitted])
    for (l in which(live)) {
        wide <- unlist(sig[l,paste0("p_pattern.",pr$name[fitted])],use.names=FALSE)
        a <- log(w)+lbf[l,fitted]
        near(max(a)+log(sum(exp(a-max(a)))),sig$component_lbf[l],tol)
        near(w*exp(lbf[l,fitted]-sig$component_lbf[l]),wide,tol)
        near(post[l,fitted],wide,1e-12)
    }
    if (!is.null(f)) near(c(lbf[live,fitted]),c(f$pattern_lbf[which(live),]),1e-6)
    invisible(sum(live))
}
# Package-free R reference (tests/testlib/mvsusie_ref.R) for the fitted numbers.
# snp: SNP-level summaries of the reference when they are not over all signals.
check_mvs <- function(prefix, f, tol=1e-8, snp_ref=f) {
    sig <- read_tab(prefix,"signals")
    snp <- read_tab(prefix,"snp")
    ix <- which(sig$status!="inactive")
    stopifnot(sig$niter[1]==f$niter, sig$converged[1]==f$converged, length(ix)==sum(f$V>1e-9))
    near(c(sig$residual_var_trait1[1],sig$residual_var_trait2[1],sig$residual_corr[1]),
         c(diag(f$Sigma),cov2cor(f$Sigma)[1,2]),tol)
    near(snp$pip_any_all,f$pip_any,tol)
    for (name in c("pip_any","pip_trait1","pip_trait2","pip_both","mean_beta")) f[[name]] <- snp_ref[[name]]
    near(sig$prior_variance,f$V,tol)
    near(sig$component_lbf[ix],f$lbf[ix],1e-6)
    near(sig$elbo[1],tail(f$elbo,1),1e-6)
    near(c(sig$lfsr_trait1[ix],sig$lfsr_trait2[ix]),c(f$lfsr[ix,]),tol)
    near(c(sig$lbf_trait1[ix],sig$lbf_trait2[ix]),c(f$lbf_trait[ix,]),1e-6)
    members <- read_tab(prefix,"cs")
    at <- cbind(members$signal_id,match(members$variant,snp$variant))
    if (nrow(members)) near(c(members$clfsr_trait1,members$clfsr_trait2),c(f$clfsr[,,1][at],f$clfsr[,,2][at]),tol)
    near(c(snp$lfsr_trait1,snp$lfsr_trait2),c(snp_ref$snp_lfsr),tol)
    near(unlist(sig[ix,paste0("p_pattern.",colnames(f$pattern))]),c(f$pattern[ix,]),tol)
    stopifnot(check_patterns(prefix, f) == length(ix))
    near(snp$pip_any,f$pip_any,tol)
    near(snp$pip_trait1,f$pip_trait1,tol)
    near(snp$pip_trait2,f$pip_trait2,tol)
    near(snp$pip_both_traits,f$pip_both,tol)
    near(snp$mean_beta_trait1,f$mean_beta[,1],tol)
    near(snp$mean_beta_trait2,f$mean_beta[,2],tol)
}
suff <- mvs_suff(gr, yr)
check_mvs("base", mvs_fit(suff, L=5, tol=1e-8))
custom_prior <- mvs_patterns(custom)
check_mvs("custom", mvs_fit(suff, custom_prior$U, custom_prior$w, Sigma=matrix(c(1,-.2,-.2,1),2), L=5, tol=1e-8))
# The same joint fit with a preceding SuSiE fit (shared design) and without.
run("with_susie",c("--susie","--output-lbf"))
for (suffix in c("signals","snp","cs","lbf")) {
    alone <- read_tab("base",suffix); joint <- read_tab("with_susie",suffix)
    # with --susie the links to the SuSiE credible sets are filled in
    linked <- grep("susie_cs_",names(alone),value=TRUE)
    if (suffix=="signals") stopifnot(length(linked)==5, all(is.na(alone[linked])), !anyNA(joint[live,linked]),
                                     all(alone$start_status=="default_only"), all(joint$start_status=="default_only"))
    alone <- alone[setdiff(names(alone),linked)]; joint <- joint[setdiff(names(joint),linked)]
    num <- vapply(alone, is.numeric, logical(1))
    stopifnot(identical(alone[!num], joint[!num]), isTRUE(all.equal(alone[num], joint[num], tolerance=1e-8)))
}

# Defaults: residual covariance estimated each sweep; SNP-level PIPs over signals
# with a credible set or component lbf >= 2.
check_default <- function(prefix, suff, min_lbf=2, ...) {
    f <- mvs_fit(suff, est_resid="full", ...)
    stopifnot(all(diff(f$elbo) > -1e-9))
    keep <- mvs_eligible(f, suff$R, min_lbf)
    check_mvs(prefix, f, snp_ref=mvs_snp(f, suff, keep))
    sig <- read_tab(prefix,"signals")
    stopifnot(all(sig$residual_mode=="estimate"), identical(which(sig$in_pip==1), keep))
    invisible(f)
}
run("estimate","--output-lbf",legacy=FALSE)
est <- check_default("estimate", suff, L=5, tol=1e-8)
stopifnot(est$Sigma[1,1] < .9, est$Sigma[2,2] < .9)
near(read_tab("estimate","lbf")$pip_any, read_tab("estimate","snp")$pip_any, 1e-12)
# A signal without a credible set counts in the SNP-level PIPs only from the lbf threshold.
weak_suff <- mvs_suff(gr, qr.resid(dsg,weak[keep,]))
f_weak <- mvs_fit(weak_suff, est_resid="full", L=2, tol=1e-8)
weak_lbf <- max(f_weak$lbf)
# At coverage 0.999 the set of the weak signal needs an unlinked variant and fails purity.
stopifnot(weak_lbf > 0.5, !length(mvs_cs(f_weak, weak_suff$R, coverage=.999, min_abs_corr=.9)))
for (above in c(TRUE,FALSE)) {
    run("weak_pip",c("--susie-coverage","0.999","--susie-min-abs-corr","0.9",
                     "--mvsusie-pip-min-lbf",if (above) weak_lbf+.01 else weak_lbf-.01),
        legacy=FALSE,L=2L,pheno="weak")
    s_weak <- read_tab("weak_pip","signals"); v_weak <- read_tab("weak_pip","snp")
    keep_weak <- mvs_eligible(f_weak, weak_suff$R, if (above) weak_lbf+.01 else weak_lbf-.01, coverage=.999, min_abs_corr=.9)
    ref_weak <- mvs_snp(f_weak, weak_suff, keep_weak)
    stopifnot(all(s_weak$status!="reported"), identical(which(s_weak$in_pip==1), keep_weak),
              length(keep_weak) == if (above) 0L else 1L)
    near(v_weak$pip_any, ref_weak$pip_any, 1e-8)
    near(v_weak$pip_trait1, ref_weak$pip_trait1, 1e-8)
    near(v_weak$mean_beta_trait2, ref_weak$mean_beta[,2], 1e-8)
    near(v_weak$pip_any_all, f_weak$pip_any, 1e-8)
    stopifnot(sum(v_weak$pip_any_all) > .5, above == all(v_weak$pip_any==0))
}
# Fixed residual variances and correlation.
run("fixed_var",c("--mvsusie-residual-var","0.6,0.9","--mvsusie-residual-corr","0.25"),legacy=FALSE)
fixed_cov <- matrix(c(.6,.25*sqrt(.54),.25*sqrt(.54),.9),2)
f_fixed <- mvs_fit(suff, Sigma=fixed_cov, L=5, tol=1e-8)
check_mvs("fixed_var", f_fixed, snp_ref=mvs_snp(f_fixed, suff, mvs_eligible(f_fixed, suff$R, 2)))
stopifnot(all(read_tab("fixed_var","signals")$residual_mode=="fixed"))

# Second start (--mvsusie-start): slots from the credible sets of the two independent
# SuSiE fits, merged when they share a variant; the fit with the higher ELBO is kept.
# The reference start is rebuilt from the '.susie.cs' table (set members only), so
# the two warm fits agree at convergence, not sweep by sweep.
check_start <- function(prefix, suff, mode, traits=c("X","Y"), L=5, tol=1e-8, n_sets=NULL, ...) {
    sig <- read_tab(prefix,"signals")
    sets <- mvs_susie_sets(read_out(prefix,".susie.cs.tsv.gz"),sprintf("1:%d:A:C",suff$usable),traits,suff$trait_sd)
    stopifnot(sig$n_susie_cs_trait1[1]==sum(vapply(sets,function(z) z$trait==1,TRUE)),
              sig$n_susie_cs_trait2[1]==sum(vapply(sets,function(z) z$trait==2,TRUE)))
    if (!is.null(n_sets)) stopifnot(identical(as.integer(c(sig$n_susie_cs_trait1[1],sig$n_susie_cs_trait2[1])),as.integer(n_sets)))
    init <- mvs_susie_start(sets,nrow(suff$XtX),L)
    cold <- mvs_fit(suff,est_resid="full",L=L,tol=tol,...)
    warm <- mvs_fit(suff,est_resid="full",L=L,tol=tol,init=init,...)
    e <- c(tail(cold$elbo,1),tail(warm$elbo,1))
    use_warm <- mode=="susie" || (mode=="both" && e[2] > e[1]+tol)
    stopifnot(all(sig$start==if (use_warm) "susie" else "default"), all(sig$start_status=="ok"))
    if (mode=="both") near(c(sig$elbo_default_start[1],sig$elbo_diff_starts[1]),c(e[1],e[2]-e[1]),1e-5)
    else stopifnot(is.na(sig$elbo_default_start),is.na(sig$elbo_diff_starts))
    near(sig$elbo_susie_start[1],e[2],1e-5)
    f <- if (use_warm) warm else cold
    near(sig$elbo[1],tail(f$elbo,1),1e-5)
    ix <- which(sig$status!="inactive")
    stopifnot(length(ix)==sum(f$V>1e-9))
    near(sort(sig$prior_variance[ix]),sort(f$V[f$V>1e-9]),1e-5)
    near(read_tab(prefix,"snp")$pip_any_all,f$pip_any,1e-5)
    invisible(list(sig=sig,sets=sets,init=init))
}
run("start_both",c("--susie","--output-lbf"),legacy=FALSE,start="both")
# trait X: sets {1,2} and {7}; trait Y: {4} and the weak shared effect at {1,2}, if SuSiE finds it
st <- check_start("start_both", suff, "both")
stopifnot(length(st$init$B) == length(st$sets) - sum(vapply(st$sets,function(z) z$trait==2 && all(z$set %in% 1:2),TRUE)))
sb <- st$sig; lv <- which(sb$status!="inactive")
cat(sprintf("start_both: %d and %d SuSiE sets, %d start slots, ELBO difference %.3g, start %s\n",sb$n_susie_cs_trait1[1],
            sb$n_susie_cs_trait2[1],length(st$init$B),sb$elbo_diff_starts[1],sb$start[1]))
shared_row <- lv[sb$lead_variant[lv] %in% sprintf("1:%d:A:C",1:2)]
stopifnot(length(shared_row)==1, sb$susie_cs_trait1[shared_row]!=".", sb$susie_cs_disjoint[shared_row]==0,
          all(sb$susie_cs_trait1[lv]!="." | sb$susie_cs_trait2[lv]!="."))
run("start_susie","--susie",legacy=FALSE,start="susie")
check_start("start_susie", suff, "susie")
# Without --susie the SuSiE fits are still run for the start, and no SuSiE file is written.
run("start_nosusie","--output-lbf",legacy=FALSE,start="both")
stopifnot(!file.exists("start_nosusie.susie.cs.tsv.gz"), !file.exists("start_nosusie.susie.effects.tsv.gz"),
          !file.exists("start_nosusie.susie.lbf.tsv.gz"), grepl("no SuSiE file is written",log_of("start_nosusie")))
for (suffix in c("signals","snp","cs","lbf"))
    stopifnot(isTRUE(all.equal(read_tab("start_nosusie",suffix),read_tab("start_both",suffix),tolerance=1e-10)))
# A region without SuSiE credible sets, and a SuSiE start with more sets than --susie-L.
run("start_null",pheno="null",legacy=FALSE,start="both")
sn <- read_tab("start_null","signals")
stopifnot(all(sn$start=="default"), all(sn$start_status=="no_susie_cs"), all(is.na(sn$elbo_susie_start)),
          all(is.na(sn$elbo_diff_starts)), all(sn$n_susie_cs_trait1==0), all(sn$n_susie_cs_trait2==0),
          all(is.finite(sn$elbo_default_start)), nrow(read_tab("start_null","snp"))==p)
run("start_L1","--susie",legacy=FALSE,start="both",L=1L)
s1 <- read_tab("start_L1","signals")
stopifnot(nrow(s1)==1, s1$start_status=="ok", is.finite(s1$elbo_susie_start))

# --mvsusie-prior coloc: class weights p1 : p2 : p12, nine shared variance ratios.
run("coloc_prior",c("--mvsusie-prior","coloc"),legacy=FALSE)
cp <- read_tab("coloc_prior","prior")
total_p <- 1e-4+1e-4+5e-6
stopifnot(identical(cp$name,c("trait1_only","trait2_only",paste0("shared_ratio1e",-4:4))), all(cp$cov_12==0))
near(cp$weight,c(1e-4/total_p,1e-4/total_p,rep(5e-6/total_p/9,9)),1e-15)
near(cp$var_trait1,c(1,0,rep(1,5),10^-(1:4)),1e-18)
near(cp$var_trait2,c(0,1,10^-(4:1),rep(1,5)),1e-18)
coloc_patterns <- mvs_patterns(cp)
check_default("coloc_prior", suff, U=coloc_patterns$U, w=coloc_patterns$w, L=5, tol=1e-8)
cs0 <- read_tab("coloc_prior","signals")
stopifnot(check_patterns("coloc_prior") >= 2, check_patterns("base") >= 2, nrow(read_tab("coloc_prior","patterns"))==5*11)
# A pattern of weight 0 is not fitted: its rows have pattern_lbf NA and p_pattern 0,
# and the other rows equal those of the prior without it. The suffix option renames the file.
zero_w <- rbind(custom, data.frame(name="unused",weight=0,var_trait1=1,cov_12=.5,var_trait2=1))
tab(zero_w,"zero_w.tsv")
run("zero_w",c("--mvsusie-prior","zero_w.tsv","--mvsusie-residual-corr","-0.2","--mvsusie-patterns-suffix",".pat.tsv.gz"))
stopifnot(!file.exists("zero_w.mvsusie.patterns.tsv.gz"))
file.rename("zero_w.pat.tsv.gz","zero_w.mvsusie.patterns.tsv.gz")
stopifnot(check_patterns("zero_w") >= 2)
zp <- read_tab("zero_w","patterns"); cu <- read_tab("custom","patterns")
stopifnot(identical(zp[zp$pattern!="unused",],cu) || isTRUE(all.equal(zp[zp$pattern!="unused",],cu,check.attributes=FALSE,tolerance=0)))
stopifnot(identical(grep("^p_pattern\\.",names(cs0),value=TRUE),paste0("p_pattern.",cp$name)))
# The prior follows --coloc-p1/p2/p12, with or without --coloc, and round-trips as a file.
run("coloc_prior2",c("--mvsusie-prior","coloc","--coloc-p1","2e-4","--coloc-p2","5e-5","--coloc-p12","1e-4"),legacy=FALSE)
cp2 <- read_tab("coloc_prior2","prior")
near(cp2$weight,c(2e-4,5e-5,rep(1e-4/9,9))/3.5e-4,1e-15)
run("coloc_file",c("--mvsusie-prior","coloc_prior2.mvsusie.prior.tsv.gz"),legacy=FALSE)
near(read_tab("coloc_file","signals")$component_lbf,read_tab("coloc_prior2","signals")$component_lbf,1e-8)
run("canonical",c("--mvsusie-prior","canonical"))
stopifnot(isTRUE(all.equal(read_tab("canonical","signals"),s)), isTRUE(all.equal(read_tab("canonical","prior"),prior)))

# Option checks.
bad_options <- list(c("--mvsusie-residual","plugin"), c("--mvsusie-residual","estimate","--mvsusie-residual-corr","0.1"),
                    c("--mvsusie-residual","estimate","--mvsusie-residual-var","0.5,0.5"),
                    c("--mvsusie-residual","total","--mvsusie-residual-var","0.5,0.5"),
                    c("--mvsusie-residual-var","0.5"), c("--mvsusie-residual-var","0.5,1.5"),
                    c("--mvsusie-residual-var","0,0.5"), c("--mvsusie-residual-var","0.5,0.5x"),
                    c("--mvsusie-residual-var","0.5,0.5,0.5"), c("--mvsusie-residual-corr","0.1x"),
                    # an empty value (quoted for the shell) is a value, not an absent option
                    c("--mvsusie-residual-corr","''"), c("--mvsusie-prior","''"),
                    c("--mvsusie-pip-min-lbf","-1"), c("--mvsusie-pip-min-lbf","nan"), c("--mvsusie-start","warm"),
                    c("--mvsusie-prior","coloc","--coloc-p12","0"), c("--mvsusie-prior","coloc","--coloc-p1","0.7","--coloc-p2","0.4"))
for (extra in bad_options) {
    run("bad_option",extra,ok=FALSE,legacy=FALSE)
    stopifnot(grepl(paste0("--",sub("^--","",extra[1]),"|--coloc-p"),log_of("bad_option")),
              !file.exists("bad_option.mvsusie.signals.tsv.gz"))
}
# The reason for a fixed residual covariance is printed.
stopifnot(grepl("residual covariance fixed: --mvsusie-residual-var and --mvsusie-residual-corr given",log_of("fixed_var")),
          grepl("residual covariance: estimated each sweep",log_of("estimate")),
          grepl("credible set or component lbf >= 2",log_of("estimate")))
# mvSuSiE options without --mvsusie are ignored with a warning.
run_twotraits(exe,"no_mvsusie",c("--pgen","sim.bed","--psam","sim.psam","--pivar","idx.gz","--pheno","pheno","--cov","cov",
    "--region",paste0("1:1-",p),"--trait1","X","--trait2","Y","--mvsusie-residual","total","--mvsusie-pip-min-lbf","3",
    "--mvsusie-start","both"))
stopifnot(grepl("--mvsusie-residual, --mvsusie-pip-min-lbf, --mvsusie-start given without --mvsusie",log_of("no_mvsusie")),
          !file.exists("no_mvsusie.mvsusie.signals.tsv.gz"))

# Matrix-free path: p > n. Without X'X from another method the fit projects
# through X; with FMMR it reuses the shared X'X. Both must agree with the R reference.
local({
    set.seed(3003)
    n <- 300; p <- 400
    G <- sim_geno(n, p, ar=0.9)
    C <- rnorm(n)
    x <- .5*C + .45*drop(scale(G[,50])) + .3*drop(scale(G[,300])) + rnorm(n)
    y <- -.3*C + .4*drop(scale(G[,50])) + .35*drop(scale(G[,120])) + .4*rnorm(n)
    ids <- write_plink1(G, prefix="wide", pivar="wide_idx")
    tab(data.frame(FID=0,IID=ids,X=x,Y=y),"wide_pheno")
    tab(data.frame(FID=0,IID=ids,C=C),"wide_cov")
    args <- c("--pgen","wide.bed","--psam","wide.psam","--pivar","wide_idx.gz","--pheno","wide_pheno",
              "--cov","wide_cov","--region",paste0("1:1-",p),"--trait1","X","--trait2","Y",
              "--mvsusie","--susie-L",5,"--susie-tol","1e-8","--mvsusie-start","default")
    run_twotraits(exe,"wide",c(args,legacy_flags))
    run_twotraits(exe,"wide_gram",c(args,legacy_flags,"--fmmr","--fmmr-direction","forward"))
    dsg <- qr(cbind(1,C))
    wide_suff <- mvs_suff(qr.resid(dsg,G*1.0),qr.resid(dsg,cbind(x,y)))
    f <- mvs_fit(wide_suff, L=5, tol=1e-8)
    stopifnot(sum(f$V>1e-9) >= 2)
    check_mvs("wide", f)
    check_mvs("wide_gram", f)
    # The same two paths with the default settings (estimated residual covariance).
    run_twotraits(exe,"wide_est",args)
    run_twotraits(exe,"wide_est_gram",c(args,"--fmmr","--fmmr-direction","forward"))
    check_default("wide_est", wide_suff, L=5, tol=1e-8)
    check_default("wide_est_gram", wide_suff, L=5, tol=1e-8)
})

if (use_reference) {
    version <- need("mvsusieR")
    # Pin the published model on the qpgen side where later options change defaults
    # (run() already passes --mvsusie-residual total --mvsusie-pip-min-lbf 0 and
    # --mvsusie-start default).
    legacy <- character() # run() already passes --mvsusie-start default
    exact <- version==package_version("0.0.3.0518")
    if (!exact && version<package_version("0.3")) skip_test(sprintf("mvsusieR %s is neither 0.0.3.0518 nor >= 0.3",version))
    cat(sprintf("mvsusieR %s: %s comparison\n",version,if (exact) "exact" else "loose (credible sets and signal LBF)"))
    fit_ref <- function(prefix,rho) {
        patterns <- read_tab(prefix,"prior")
        active <- patterns$var_trait1>0 | patterns$var_trait2>0
        # The R constructor takes the null weight separately. Its null kernel
        # always occupies mixture slot 1, even when its prior weight is zero.
        slabs <- patterns[active,]
        us <- lapply(seq_len(nrow(slabs)),function(i)
            matrix(c(slabs$var_trait1[i],slabs$cov_12[i],slabs$cov_12[i],slabs$var_trait2[i]),2))
        prior <- mvsusieR::create_mixture_prior(
            mixture_prior=list(matrices=us,weights=slabs$weight),
            null_weight=sum(patterns$weight[!active]))
        common <- list(gr,Y,L=5,prior_variance=prior,residual_variance=matrix(c(1,rho,rho,1),2),
                       estimate_residual_variance=FALSE,estimate_prior_variance=TRUE,estimate_prior_method="EM")
        ref <- if (exact) do.call(mvsusieR::mvsusie,c(common,list(max_iter=1000,tol=1e-8,verbosity=0)))
               else do.call(mvsusieR::mvsusie,c(common,list(estimate_prior_mixture_weights=FALSE,
                                                            max_iter=1000,tol=1e-6,verbose=FALSE)))
        list(ref=ref,slabs=slabs)
    }
    # >= 0.3 keeps tiny signals that 0.0.3.0518 prunes and stops on another
    # objective: compare reported credible sets, paired in order, and their LBF.
    check_loose <- function(prefix,rho) {
        ref <- fit_ref(prefix,rho)$ref
        sig <- read_tab(prefix,"signals")
        members <- read_tab(prefix,"cs")
        ix_q <- which(sig$status=="reported")
        ix_r <- sort(as.integer(sub("^L","",names(ref$sets$cs))))
        stopifnot(length(ix_q)==length(ix_r))
        for (k in seq_along(ix_q)) {
            mine <- sort(as.integer(sub("^1:([0-9]+):.*","\\1",members$variant[members$signal_id==ix_q[k]])))
            stopifnot(identical(mine,sort(as.integer(ref$sets$cs[[paste0("L",ix_r[k])]]))))
            near(sig$component_lbf[ix_q[k]],unname(ref$lbf[ix_r[k]]),1.0)
        }
        cat(sprintf("%s: %d credible sets match, max signal LBF difference %.3g\n",prefix,length(ix_q),
                    if (length(ix_q)) max(abs(sig$component_lbf[ix_q]-ref$lbf[ix_r])) else 0))
    }
    check_ref <- function(prefix,rho) {
        r <- fit_ref(prefix,rho)
        ref <- r$ref; slabs <- r$slabs
        sig <- read_tab(prefix,"signals")
        snp <- read_tab(prefix,"snp")
        members <- read_tab(prefix,"cs")
        logbf <- read_tab(prefix,"lbf")
        # Pair signals in order: the k-th fitted R effect with the k-th active qpgen signal.
        ix_r <- which(ref$V>1e-9)
        ix_q <- which(sig$status!="inactive")
        stopifnot(length(ix_r)==length(ix_q), all(sig$prior_variance[-ix_q]<=1e-9))
        near(sig$prior_variance[ix_q],ref$V[ix_r],2e-6)
        near(unique(sig$elbo),tail(ref$elbo,1),2e-4)
        near(snp$mean_beta_trait1,ref$coef[-1,1]*trait_sd[1],2e-6)
        near(snp$mean_beta_trait2,ref$coef[-1,2]*trait_sd[2],2e-6)
        act <- rbind(c(FALSE,FALSE),as.matrix(slabs[,c("var_trait1","var_trait2")])>0)
        q1 <- q2 <- q_any <- matrix(0,nrow=length(ix_r),ncol=p)
        for (k in seq_along(ix_r)) {
            l <- ix_r[k]; lq <- ix_q[k]
            q <- ref$mixture_weights[l,,]*ref$alpha[l,]
            signal_prob <- colSums(q)
            near(sig$p_null[lq],signal_prob[1])
            near(unlist(sig[lq,paste0("p_pattern.",slabs$name)],use.names=FALSE),signal_prob[-1],1e-5)
            near(sig$component_lbf[lq],ref$lbf[l],5e-5)
            near(c(sig$lfsr_trait1[lq],sig$lfsr_trait2[lq]),ref$single_effect_lfsr[l,],2e-5)
            q1[k,] <- rowSums(q[,act[,1],drop=FALSE]); q2[k,] <- rowSums(q[,act[,2],drop=FALSE])
            q_any[k,] <- rowSums(q[,-1,drop=FALSE])
            # The joint weights determine the assignment BF up to its signal normalizer.
            j <- which(ref$alpha[l,]>1e-10)
            near(logbf[[paste0("lbf.L",lq)]][j],log(ref$alpha[l,j]*p)+ref$lbf[l],5e-5)
            rows <- members[members$signal_id==lq,]
            if (!nrow(rows)) next
            j <- match(rows$variant,snp$variant)
            near(rows$prob_given_active,q_any[k,j]/sum(q_any[k,]))
            for (t in 1:2) {
                # R's b1/b2 include the probability of the SNP and its active
                # classes. Convert to moments given an active SNP and to trait/ALT units.
                mu <- ref$b1[l,j,t]/q_any[k,j]
                mu2 <- ref$b2[l,j,t]/q_any[k,j]
                scale_factor <- trait_sd[t]/apply(gr[,j,drop=FALSE],2,sd)
                near(rows[[paste0("beta_trait",t)]],mu*scale_factor,2e-6)
                near(rows[[paste0("sd_trait",t)]],sqrt(pmax(0,mu2-mu^2))*scale_factor,2e-6)
            }
        }
        pip <- function(q) 1-apply(1-q,2,prod)
        near(snp$pip_any,pip(q_any))
        near(snp$pip_trait1,pip(q1))
        near(snp$pip_trait2,pip(q2))
        near(snp$pip_both_traits,pip(q1)+pip(q2)-pip(q_any))
        # Conditional lfsr as the package reports it; per-variant lfsr by the package's
        # rule over the fitted effects (ref$lfsr also counts the uniform alpha of the
        # pruned effects, which lowers every value by up to 1/p).
        fitted_lfsr <- sapply(1:2,function(t) pmax(1e-20,1-apply(
            (ref$alpha*(1-ref$conditional_lfsr[,,t]))[ix_r,,drop=FALSE],2,max)))
        near(c(snp$lfsr_trait1,snp$lfsr_trait2),c(fitted_lfsr),1e-6)
        stopifnot(all(ref$lfsr <= fitted_lfsr+1e-12), max(fitted_lfsr-ref$lfsr) <= 1/p)
        at <- cbind(ix_r[match(members$signal_id,ix_q)],match(members$variant,snp$variant))
        near(c(members$clfsr_trait1,members$clfsr_trait2),
             c(ref$conditional_lfsr[,,1][at],ref$conditional_lfsr[,,2][at]),1e-6)
        cat(sprintf("%s: %d active signals, %d R iterations, max trait 1 effect difference %.3g\n",
                    prefix,length(ix_r),ref$niter,max(abs(snp$mean_beta_trait1-ref$coef[-1,1]*trait_sd[1]))))
    }
    compare <- if (exact) check_ref else check_loose
    run("ref_base",c("--output-lbf",legacy))
    compare("ref_base",cor(Y)[1,2])
    # R's historical LBF conditions on activity if an explicit null is supplied.
    # Exercise exact agreement for the alternative non-null kernels here.
    candidate <- custom[-1,]
    candidate$weight <- candidate$weight/sum(candidate$weight)
    tab(candidate,"custom_slabs.tsv")
    run("custom_slabs",c("--mvsusie-prior","custom_slabs.tsv","--mvsusie-residual-corr","-0.2","--output-lbf",legacy))
    compare("custom_slabs",-.2)
    if (!exact) {
        # Estimated residual covariance against mvsusieR >= 0.3 (an independent
        # implementation): fitted variances within 0.01, the same credible sets.
        patterns <- read_tab("estimate","prior")
        us <- lapply(seq_len(nrow(patterns)),function(i)
            matrix(c(patterns$var_trait1[i],patterns$cov_12[i],patterns$cov_12[i],patterns$var_trait2[i]),2))
        ref <- mvsusieR::mvsusie(gr,Y,L=5,prior_variance=mvsusieR::create_mixture_prior(
                   mixture_prior=list(matrices=us,weights=patterns$weight),null_weight=0),
               residual_variance=cor(Y),estimate_residual_variance=TRUE,estimate_prior_variance=TRUE,
               estimate_prior_method="EM",estimate_prior_mixture_weights=FALSE,max_iter=300,tol=1e-6,verbose=FALSE)
        sig <- read_tab("estimate","signals"); members <- read_tab("estimate","cs")
        resid_ref <- if (is.null(ref$sigma2)) ref$residual_variance else ref$sigma2
        near(c(sig$residual_var_trait1[1],sig$residual_var_trait2[1]),unname(diag(resid_ref)),0.01)
        near(sig$residual_corr[1],cov2cor(resid_ref)[1,2],0.01)
        mine <- unname(lapply(split(as.integer(sub("^1:([0-9]+):.*","\\1",members$variant)),members$signal_id),sort))
        theirs <- unname(lapply(ref$sets$cs,function(z) sort(as.integer(z))))
        key <- function(sets) sort(vapply(sets,paste,"",collapse=","))
        stopifnot(identical(key(mine),key(theirs)))
        cat(sprintf("estimate: residual variances %.5f, %.5f (mvsusieR %.5f, %.5f), %d credible sets match\n",
                    sig$residual_var_trait1[1],sig$residual_var_trait2[1],resid_ref[1,1],resid_ref[2,2],length(mine)))
    }
}
cat("mvSuSiE checks passed\n")
