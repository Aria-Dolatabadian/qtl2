###############################################################################
# Every plot & analysis in the R/qtl2 user guide
#   https://kbroman.org/qtl2/assets/vignettes/user_guide.html
# -----------------------------------------------------------------------------
# PART A  iron F2 intercross  (uses your local ./iron folder)
# PART B  DOex Diversity Outbred  (auto-downloads a small example from GitHub)
# PART C  SNP association + gene tracks  (needs 2 SQLite DBs; see notes below)
#
# All figures -> ./qtl2_guide_results/plots/   tables -> ./qtl2_guide_results/tables/
# Run:  setwd("folder/containing/iron"); source("qtl2_all_guide_plots.R")
###############################################################################

library(qtl2)

## ---- Config -----------------------------------------------------------------
n_cores  <- 1          # >1 has no effect on Windows
run_perms <- TRUE      # permutation tests are the slow step
n_perm   <- 1000       # lower (e.g. 100) for a quick trial
set.seed(49237170)     # same seed as the guide

# Part C databases (download once; see PART C header for the figshare URLs)
cc_variants_db <- "~/Data/CCdb/cc_variants.sqlite"
mouse_genes_db <- "~/Data/CCdb/mouse_genes_mgi.sqlite"

out_dir <- "qtl2_guide_results"; pdir <- file.path(out_dir,"plots"); tdir <- file.path(out_dir,"tables")
for (d in c(out_dir,pdir,tdir)) dir.create(d, showWarnings=FALSE)
png2 <- function(f,w=1800,h=1000) png(file.path(pdir,f), width=w, height=h, res=200)

###############################################################################
# PART A — iron F2 intercross
###############################################################################

## --- read, genoprobs, kinship, covariates -----------------------------------
iron <- read_cross2("iron/iron.yaml")            # or "iron/iron.zip"
map  <- insert_pseudomarkers(iron$gmap, step=1)
pr   <- calc_genoprob(iron, map, error_prob=0.002, cores=n_cores)
apr  <- genoprob_to_alleleprob(pr, cores=n_cores)
kinship      <- calc_kinship(pr, cores=n_cores)
kinship_loco <- calc_kinship(pr, "loco", cores=n_cores)
Xcovar <- get_x_covar(iron)

## --- genome scan (Haley-Knott) ----------------------------------------------
out <- scan1(pr, iron$pheno, Xcovar=Xcovar, cores=n_cores)

# FIG: LOD curves, both phenotypes
png2("A01_scan_HK.png")
par(mar=c(5.1,4.1,1.1,1.1)); ymx <- maxlod(out)
plot(out, map, lodcolumn=1, col="slateblue", ylim=c(0, ymx*1.02))
plot(out, map, lodcolumn=2, col="violetred", add=TRUE)
legend("topleft", lwd=2, col=c("slateblue","violetred"), colnames(out), bg="gray90")
dev.off()

## --- finding LOD peaks & intervals (tables) ---------------------------------
sink(file.path(tdir,"peaks_and_intervals.txt"))
cat("find_peaks(threshold=4, drop=1.5):\n");              print(find_peaks(out, map, threshold=4, drop=1.5))
cat("\nfind_peaks(threshold=4, peakdrop=1.8, drop=1.5):\n");print(find_peaks(out, map, threshold=4, peakdrop=1.8, drop=1.5))
cat("\nbayes_int(lodcolumn=2, chr=9, prob=0.95):\n");      print(bayes_int(out, map, lodcolumn=2, chr=9, prob=0.95))
cat("\nlod_int(lodcolumn=1, chr=7, peakdrop=1.8, drop=1.5):\n"); print(lod_int(out, map, lodcolumn=1, chr=7, peakdrop=1.8, drop=1.5))
cat("\n...same, expand2markers=FALSE:\n");                 print(lod_int(out, map, lodcolumn=1, chr=7, peakdrop=1.8, drop=1.5, expand2markers=FALSE))
sink()

## --- genome scan with a linear mixed model ----------------------------------
out_pg      <- scan1(pr, iron$pheno, kinship,      Xcovar=Xcovar, cores=n_cores)
out_pg_loco <- scan1(pr, iron$pheno, kinship_loco, Xcovar=Xcovar, cores=n_cores)

# FIG: H-K vs LMM vs LOCO, one panel per phenotype
color <- c("slateblue","violetred","green3")
ymx <- max(maxlod(out), maxlod(out_pg), maxlod(out_pg_loco))
for (i in 1:2) {
  png2(sprintf("A02_HK_vs_LMM_%s.png", colnames(iron$pheno)[i]))
  par(mar=c(4.1,4.1,1.6,1.1))
  plot(out,         map, lodcolumn=i, col=color[1], main=colnames(iron$pheno)[i], ylim=c(0, ymx*1.02))
  plot(out_pg,      map, lodcolumn=i, col=color[2], add=TRUE)
  plot(out_pg_loco, map, lodcolumn=i, col=color[3], add=TRUE, lty=2)
  legend("topleft", lwd=2, col=color, c("H-K","LMM","LOCO"), bg="gray90", lty=c(1,1,2))
  dev.off()
}

## --- binary-trait scan ------------------------------------------------------
bin_pheno <- apply(iron$pheno, 2, function(a) as.numeric(a > median(a)))
rownames(bin_pheno) <- rownames(iron$pheno)
out_bin <- scan1(pr, bin_pheno, Xcovar=Xcovar, model="binary", cores=n_cores)

# FIG: binary-trait LOD curves
png2("A03_scan_binary.png")
par(mar=c(5.1,4.1,1.1,1.1)); ymx <- maxlod(out_bin)
plot(out_bin, map, lodcolumn=1, col="slateblue", ylim=c(0, ymx*1.02))
plot(out_bin, map, lodcolumn=2, col="violetred", add=TRUE)
legend("topleft", lwd=2, col=c("slateblue","violetred"), colnames(out_bin), bg="gray90")
dev.off()
capture.output(find_peaks(out_bin, map, threshold=3.5, drop=1.5),
               file=file.path(tdir,"peaks_binary.txt"))

## --- permutation thresholds -------------------------------------------------
if (run_perms) {
  set.seed(49237170)
  operm  <- scan1perm(pr, iron$pheno, Xcovar=Xcovar, n_perm=n_perm, cores=n_cores)
  operm2 <- scan1perm(pr, iron$pheno, Xcovar=Xcovar, n_perm=n_perm,
                      perm_Xsp=TRUE, chr_lengths=chr_lengths(map), cores=n_cores)
  operm3 <- scan1perm(pr, iron$pheno, kinship_loco, Xcovar=Xcovar, n_perm=n_perm,
                      perm_Xsp=TRUE, chr_lengths=chr_lengths(map), cores=n_cores)
  operm_bin <- scan1perm(pr, bin_pheno, Xcovar=Xcovar, model="binary",
                         n_perm=n_perm, perm_Xsp=TRUE, chr_lengths=chr_lengths(map), cores=n_cores)
  sink(file.path(tdir,"perm_thresholds.txt"))
  cat("H-K, combined:\n");        print(summary(operm, alpha=c(0.2,0.05)))
  cat("\nH-K, A/X separate:\n");  print(summary(operm2, alpha=c(0.2,0.05)))
  cat("\nLMM-LOCO, A/X:\n");      print(summary(operm3, alpha=c(0.2,0.05)))
  cat("\nBinary, A/X:\n");        print(summary(operm_bin, alpha=c(0.2,0.05)))
  sink()
}

## --- estimated QTL effects (chr 2, liver) -----------------------------------
col <- c("slateblue","violetred","green3")
rlabels <- function(obj, cols) { lc <- unclass(obj)[nrow(obj),cols]
  for(i in seq_along(lc)) axis(side=4, at=lc[i], names(lc)[i], tick=FALSE, col.axis=col[i]) }

c2eff <- scan1coef(pr[,"2"], iron$pheno[,"liver"])
png2("A04_effects_liver_chr2.png")
par(mar=c(4.1,4.1,1.1,2.6), las=1); plot(c2eff, map["2"], columns=1:3, col=col); rlabels(c2eff,1:3); dev.off()

c2effB <- scan1coef(pr[,"2"], iron$pheno[,"liver"],
                    contrasts=cbind(mu=c(1,1,1), a=c(-1,0,1), d=c(0,1,0)))
png2("A05_effects_liver_chr2_contrasts.png")
par(mar=c(4.1,4.1,1.1,2.6), las=1); plot(c2effB, map["2"], columns=2:3, col=col); rlabels(c2effB,2:3); dev.off()

c2eff_pg <- scan1coef(pr[,"2"], iron$pheno[,"liver"], kinship_loco[["2"]])
png2("A06_effects_liver_chr2_LMM.png")
par(mar=c(4.1,4.1,1.1,2.6), las=1); plot(c2eff_pg, map["2"], columns=1:3, col=col, ylab="Phenotype average"); rlabels(c2eff_pg,1:3); dev.off()

c2effB_pg <- scan1coef(pr[,"2"], iron$pheno[,"liver"], kinship_loco[["2"]],
                       contrasts=cbind(mu=c(1,1,1), a=c(-1,0,1), d=c(-0.5,1,-0.5)))
png2("A07_effects_liver_chr2_contrasts_LMM.png")
par(mar=c(4.1,4.1,1.1,2.6), las=1); plot(c2effB_pg, map["2"], columns=2:3, col=col); rlabels(c2effB_pg,2:3); dev.off()

# BLUP effects overlaid on standard effects
c2blup <- scan1blup(pr[,"2"], iron$pheno[,"liver"], kinship_loco[["2"]], cores=n_cores)
png2("A08_blup_vs_standard_chr2.png")
par(mar=c(4.1,4.1,1.1,2.6), las=1)
ylim <- range(c(c2blup[,1:3], c2eff[,1:3])) + c(-1,1)
plot(c2eff,  map["2"], columns=1:3, col=col, ylab="Phenotype average", ylim=ylim, xlab="Chr 2 position")
plot(c2blup, map["2"], columns=1:3, col=col, add=TRUE, lty=2); rlabels(c2eff,1:3); dev.off()

# binary-trait effects
c2eff_bin <- scan1coef(pr[,"2"], bin_pheno[,"liver"], model="binary")
png2("A09_effects_binary_chr2.png")
par(mar=c(4.1,4.1,1.1,2.6), las=1); plot(c2eff_bin, map["2"], columns=1:3, col=col); rlabels(c2eff_bin,1:3); dev.off()

## --- QTL effects at a fixed position (fit1 + CI plot) -----------------------
qtl_pr   <- pull_genoprobpos(pr, map, chr=2, pos=56.8)
out_fit1 <- fit1(qtl_pr, iron$pheno[,"liver"], se=TRUE)
png2("A10_effect_CI_chr2_fixedpos.png", w=1200, h=1000)
par(mar=c(4.1,4.1,1.1,1.1))
plot_ci(out_fit1$coef[1:3], out_fit1$SE[1:3], xlab="Genotype", ylab="QTL effects"); dev.off()

## --- raw phenotype vs genotype ----------------------------------------------
g <- maxmarg(pr, map, chr=2, pos=56.8, return_char=TRUE)
png2("A11_pxg_liver_chr2.png", w=1200, h=1000)
par(mar=c(4.1,4.1,0.6,0.6)); plot_pxg(g, iron$pheno[,"liver"], ylab="Liver phenotype"); dev.off()
png2("A12_pxg_liver_chr2_swapped.png", w=1200, h=1000)
par(mar=c(4.1,4.1,0.6,0.6)); plot_pxg(g, iron$pheno[,"liver"], SEmult=2, swap_axes=TRUE, xlab="Liver phenotype"); dev.off()

cat("PART A complete.\n")

###############################################################################
# PART B — DOex Diversity Outbred example (multiparent)
###############################################################################
DOex <- read_cross2("https://raw.githubusercontent.com/rqtl/qtl2data/main/DOex/DOex.zip")

pr_do  <- calc_genoprob(DOex, error_prob=0.002, cores=n_cores)   # founder genotypes
apr_do <- genoprob_to_alleleprob(pr_do, cores=n_cores)           # 8 founder alleles
k_do   <- calc_kinship(apr_do, "loco", cores=n_cores)
sex    <- setNames((DOex$covar$Sex == "male")*1, rownames(DOex$covar))

out_do <- scan1(apr_do, DOex$pheno, k_do, sex, cores=n_cores)

# FIG: DO genome scan
png2("B13_DOex_scan.png")
par(mar=c(4.1,4.1,0.6,0.6)); plot(out_do, DOex$gmap); dev.off()

# FIG: 8 founder-allele effects on chr 2
coef_c2 <- scan1coef(apr_do[,"2"], DOex$pheno, k_do[["2"]], sex)
png2("B14_DOex_founder_effects_chr2.png")
par(mar=c(4.1,4.1,0.6,0.6)); plot_coefCC(coef_c2, DOex$gmap["2"], bgcolor="gray95", legend="bottomleft"); dev.off()

# FIG: founder effects with LOD panel below
png2("B15_DOex_founder_effects_with_lod.png", h=1200)
par(mar=c(4.1,4.1,0.6,0.6)); plot_coefCC(coef_c2, DOex$gmap["2"], scan1_output=out_do, bgcolor="gray95", legend="bottomleft"); dev.off()

cat("PART B complete.\n")

###############################################################################
# PART C — SNP association + gene tracks  (requires SQLite databases)
# Download once (build GRCm38):
#   cc_variants.sqlite     https://ndownloader.figshare.com/files/18533342
#   mouse_genes_mgi.sqlite https://ndownloader.figshare.com/files/17609252
# then point cc_variants_db / mouse_genes_db (top of script) at them.
###############################################################################
if (file.exists(path.expand(cc_variants_db)) && file.exists(path.expand(mouse_genes_db))) {

  query_variants <- create_variant_query_func(path.expand(cc_variants_db))
  query_genes    <- create_gene_query_func(path.expand(mouse_genes_db))

  peak_Mbp <- max(out_do, DOex$pmap)$pos
  out_snps <- scan1snps(pr_do, DOex$pmap, DOex$pheno, k_do[["2"]], sex,
                        query_func=query_variants, chr=2,
                        start=peak_Mbp-1, end=peak_Mbp+1, keep_all_snps=TRUE)

  # FIG: SNP association
  png2("C16_DOex_snp_association.png")
  par(mar=c(4.1,4.1,0.6,0.6)); plot_snpasso(out_snps$lod, out_snps$snpinfo); dev.off()

  # FIG: SNP association with gene track
  genes <- query_genes(2, peak_Mbp-1, peak_Mbp+1)
  png2("C17_DOex_snp_association_genes.png")
  par(mar=c(4.1,4.1,0.6,0.6)); plot(out_snps$lod, out_snps$snpinfo, drop_hilit=1.5, genes=genes); dev.off()

  # FIG: + strain distribution pattern panel
  png2("C18_DOex_snp_association_genes_sdp.png", h=1300)
  par(mar=c(4.1,4.1,0.6,0.6)); plot(out_snps$lod, out_snps$snpinfo, drop_hilit=1.5, genes=genes, sdp_panel=TRUE); dev.off()

  # top SNPs table
  top <- top_snps(out_snps$lod, out_snps$snpinfo)
  capture.output(print(top[,c(1,8:15,20)], row.names=FALSE), file=file.path(tdir,"top_snps.txt"))

  # FIG: genome-wide SNP association (Manhattan)
  out_gwas <- scan1snps(pr_do, DOex$pmap, DOex$pheno, k_do, sex, query_func=query_variants, cores=n_cores)
  png2("C19_DOex_gwas.png")
  par(mar=c(4.1,4.1,0.6,0.6)); plot(out_gwas$lod, out_gwas$snpinfo, altcol="green4", gap=0); dev.off()

  cat("PART C complete.\n")
} else {
  cat("PART C skipped: SQLite variant/gene databases not found.\n",
      "  Download them (URLs in the PART C header) and set the paths at the top.\n", sep="")
}

capture.output(sessionInfo(), file=file.path(tdir,"sessionInfo.txt"))
cat("\nAll done. See ", pdir, " for figures and ", tdir, " for tables.\n", sep="")
