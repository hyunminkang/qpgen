# Rscript --vanilla tests/mvsusie.R bin/qpgentools [--reference]
# The optional oracle is mvsusieR 0.0.3.0518 (published commit 9f28916).
args <- commandArgs(TRUE)
exe <- normalizePath(args[1], mustWork = TRUE)
use_reference <- "--reference" %in% args
work <- tempfile("mvsusie-test-")
dir.create(work)
setwd(work)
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
tab <- function(data,path) write.table(data,path,quote=FALSE,sep="\t",row.names=FALSE)
phenos <- function(x,y,path) tab(data.frame(FID=0,IID=iid,X=x,Y=y),path)
phenos(x,y,"pheno")
tab(data.frame(FID=0,IID=iid,C=covar),"cov")
writeLines(c("#FID\tIID",paste(0,iid,sep="\t")),"sim.psam")
pack <- function(g) as.raw(drop(c(1,4,16,64) %*% matrix(c(3,2,0)[g+1],4)))
writeBin(c(as.raw(c(108,27,1)), as.raw(apply(cbind(G,0L),2,pack))),"sim.bed")
index <- seq_len(p+1L)
writeLines(c("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tINDEX",
             paste(1,index,paste0("v",index),"A","C",".","PASS",".",index,sep="\t")),"idx")
stopifnot(system2("bgzip",c("-c","idx"),stdout="idx.gz")==0,
          system2("tabix",c("-s",1,"-b",2,"-e",2,"idx.gz"))==0)

run <- function(prefix,extra=character(),pheno="pheno",trait1="X",trait2="Y",ok=TRUE,
                region=paste0("1:1-",p),L=5L) {
    log <- paste0(prefix,".log")
    s <- system2(exe,c("region-assoc-twotraits","--pgen","sim.bed","--psam","sim.psam",
        "--pivar","idx.gz","--pheno",pheno,"--cov","cov","--region",region,
        "--trait1",trait1,"--trait2",trait2,"--mvsusie","--susie-L",L,
        "--susie-tol","1e-8","--out",prefix,extra),stdout=log,stderr=log)
    if ((s==0) != ok) stop(paste(readLines(log),collapse="\n"))
}
read_tab <- function(prefix,suffix) {
    r <- read.delim(paste0(prefix,".mvsusie.",suffix,".tsv.gz"),check.names=FALSE)
    names(r)[1] <- sub("^#","",names(r)[1])
    r
}
near <- function(x,y,tol=1e-7) {
    stopifnot(length(x)==length(y), all(is.finite(x)), all(is.finite(y)))
    err <- max(abs(x-y))
    if(err>tol) stop(sprintf("%s vs %s: max abs diff %.10g > %.10g",
                             deparse(substitute(x)),deparse(substitute(y)),err,tol))
}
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

if (use_reference) {
    stopifnot(requireNamespace("mvsusieR", quietly=TRUE),
              packageVersion("mvsusieR")==package_version("0.0.3.0518"))
    check_ref <- function(prefix,rho) {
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
        ref <- mvsusieR::mvsusie(gr,Y,L=5,prior_variance=prior,residual_variance=matrix(c(1,rho,rho,1),2),
                 estimate_residual_variance=FALSE,estimate_prior_variance=TRUE,estimate_prior_method="EM",
                 max_iter=1000,tol=1e-8,verbosity=0)
        sig <- read_tab(prefix,"signals")
        snp <- read_tab(prefix,"snp")
        members <- read_tab(prefix,"cs")
        logbf <- read_tab(prefix,"lbf")
        ix <- which(ref$V>1e-9)
        stopifnot(identical(ix,which(sig$status!="inactive")))
        near(sig$prior_variance,ref$V,2e-6)
        near(unique(sig$elbo),tail(ref$elbo,1),2e-4)
        near(snp$mean_beta_trait1,ref$coef[-1,1]*trait_sd[1],2e-6)
        near(snp$mean_beta_trait2,ref$coef[-1,2]*trait_sd[2],2e-6)
        act <- rbind(c(FALSE,FALSE),as.matrix(slabs[,c("var_trait1","var_trait2")])>0)
        q1 <- q2 <- q_any <- matrix(0,nrow=length(ix),ncol=p)
        for (k in seq_along(ix)) {
            l <- ix[k]
            q <- ref$mixture_weights[l,,]*ref$alpha[l,]
            signal_prob <- colSums(q)
            near(sig$p_null[l],signal_prob[1])
            near(unlist(sig[l,paste0("p_pattern.",slabs$name)],use.names=FALSE),signal_prob[-1],1e-5)
            near(sig$component_lbf[l],ref$lbf[l],5e-5)
            near(c(sig$lfsr_trait1[l],sig$lfsr_trait2[l]),ref$single_effect_lfsr[l,],2e-5)
            q1[k,] <- rowSums(q[,act[,1],drop=FALSE]); q2[k,] <- rowSums(q[,act[,2],drop=FALSE])
            q_any[k,] <- rowSums(q[,-1,drop=FALSE])
            # The joint weights determine the assignment BF up to its signal normalizer.
            j <- which(ref$alpha[l,]>1e-10)
            near(logbf[[paste0("lbf.L",l)]][j],log(ref$alpha[l,j]*p)+ref$lbf[l],5e-5)
            rows <- members[members$signal_id==l,]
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
                    prefix,length(ix),ref$niter,max(abs(snp$mean_beta_trait1-ref$coef[-1,1]*trait_sd[1]))))
    }
    check_ref("base",cor(Y)[1,2])
    # R's historical LBF conditions on activity if an explicit null is supplied.
    # Exercise exact agreement for the alternative non-null kernels here.
    candidate <- custom[-1,]
    candidate$weight <- candidate$weight/sum(candidate$weight)
    tab(candidate,"custom_slabs.tsv")
    run("custom_slabs",c("--mvsusie-prior","custom_slabs.tsv","--mvsusie-residual-corr","-0.2","--output-lbf"))
    check_ref("custom_slabs",-.2)
}
cat("mvSuSiE checks passed\n")
