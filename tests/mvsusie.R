# Rscript --vanilla tests/mvsusie.R bin/qpgentools [--reference]
# --reference compares with mvsusieR: exactly with 0.0.3.0518 (published commit
# 9f28916), loosely with >= 0.3. QPGEN_TEST_RLIB selects the R library.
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

run <- function(prefix,extra=character(),pheno="pheno",trait1="X",trait2="Y",ok=TRUE,
                region=paste0("1:1-",p),L=5L)
    run_twotraits(exe,prefix,c("--pgen","sim.bed","--psam","sim.psam",
        "--pivar","idx.gz","--pheno",pheno,"--cov","cov","--region",region,
        "--trait1",trait1,"--trait2",trait2,"--mvsusie","--susie-L",L,
        "--susie-tol","1e-8",extra),ok=ok)
read_tab <- function(prefix,suffix) read_out(prefix,paste0(".mvsusie.",suffix,".tsv.gz"))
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
stopifnot(all(read_tab("null","signals")$status=="inactive"),nrow(read_tab("null","cs"))==0,
          all(read_tab("null","snp")$pip_any==0))
for (j in c(p+1L,100L)) {
    run("empty","--output-lbf",region=sprintf("1:%d-%d",j,j))
    stopifnot(all(vapply(c("signals","cs","snp","lbf"),
                        function(name)nrow(read_tab("empty",name))==0,logical(1))))
}

# Package-free R reference (tests/testlib/mvsusie_ref.R) for the fitted numbers.
check_mvs <- function(prefix, f, tol=1e-8) {
    sig <- read_tab(prefix,"signals")
    snp <- read_tab(prefix,"snp")
    ix <- which(sig$status!="inactive")
    stopifnot(sig$niter[1]==f$niter, sig$converged[1]==f$converged, length(ix)==sum(f$V>1e-9))
    near(sig$prior_variance,f$V,tol)
    near(sig$component_lbf[ix],f$lbf[ix],1e-6)
    near(sig$elbo[1],tail(f$elbo,1),1e-6)
    near(c(sig$lfsr_trait1[ix],sig$lfsr_trait2[ix]),c(f$lfsr[ix,]),tol)
    near(unlist(sig[ix,paste0("p_pattern.",colnames(f$pattern))]),c(f$pattern[ix,]),tol)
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
    num <- vapply(alone, is.numeric, logical(1))
    stopifnot(identical(alone[!num], joint[!num]), isTRUE(all.equal(alone[num], joint[num], tolerance=1e-8)))
}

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
              "--mvsusie","--susie-L",5,"--susie-tol","1e-8")
    run_twotraits(exe,"wide",args)
    run_twotraits(exe,"wide_gram",c(args,"--fmmr","--fmmr-direction","forward"))
    dsg <- qr(cbind(1,C))
    f <- mvs_fit(mvs_suff(qr.resid(dsg,G*1.0),qr.resid(dsg,cbind(x,y))), L=5, tol=1e-8)
    stopifnot(sum(f$V>1e-9) >= 2)
    check_mvs("wide", f)
    check_mvs("wide_gram", f)
})

if (use_reference) {
    version <- need("mvsusieR")
    # Pin the published model on the qpgen side where later options change defaults.
    legacy <- c(if (has_option(exe,"--mvsusie-residual")) c("--mvsusie-residual","total"),
                if (has_option(exe,"--mvsusie-start")) c("--mvsusie-start","default"),
                if (has_option(exe,"--mvsusie-pip-min-lbf")) c("--mvsusie-pip-min-lbf","0"))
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
}
cat("mvSuSiE checks passed\n")
