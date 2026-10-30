# Use qtl2pleio to test for pleiotropic QTLs

library(dplyr)
library(qtl2pleio)
library(qtl2)
library(broman)
library(cowplot)


# Convert input file formats since Rqtl and Rqtl2 need different ones
dat.si2 <- qtl2::convert2cross2(dat.si)
dat.tk2 <- qtl2::convert2cross2(dat.tk)

check_cross2(dat.si2)
check_cross2(dat.tk2)

# insert pseudomarkers
pseudomap.si <- insert_pseudomarkers(dat.si2, step = 0.1)
pseudomap.tk <- insert_pseudomarkers(dat.tk2, step = 0.1)


probs.si <- calc_genoprob(dat.si2, map=pseudomap.si)
probs.tk <- calc_genoprob(dat.tk2, map=pseudomap.tk)

pr.si <- genoprob_to_alleleprob(probs.si)
pr.tk <- genoprob_to_alleleprob(probs.tk)

# Calculate kinship matrix
kinship.loco.si <- calc_kinship(probs = pr.si, type = "loco")
kinship.loco.tk <- calc_kinship(probs = pr.tk, type = "loco")

kinship.si <- calc_kinship(probs = pr.si, type = "overall")
kinship.tk <- calc_kinship(probs = pr.tk, type = "overall")


# qtl2pleio vignette winsorizes log-transformed phenotypes to remove extreme values. I am not 
# going to do that. Stamen phenotypes are averages of multiple RIL flowers and 
# therefore could reflect very stamen lossy genotypes that I don't want to miss out on.

ph.si <- dat.si2$pheno[,c(2,4,6)] #%>% as_tibble()
rownames(ph.si) <- as.data.frame(dat.si2$pheno)$id
colnames(ph.si) <- c("short_stamen_number", "IT_meandaystoflr", "ril_ovule_num")

# univariate QTL scan for each phenotype
out.si <- scan1(genoprobs = pr.si, 
             pheno = ph.si, 
             kinship = kinship.loco.si, 
             reml = TRUE
)

# inspect scan1 plots

par(mfrow=c(3,1))
plot(out.si, map=pseudomap.si, lodcolumn="short_stamen_number")
plot(out.si, map=pseudomap.si, lodcolumn="ril_ovule_num")
plot(out.si, map=pseudomap.si, lodcolumn="IT_meandaystoflr")
dev.off()

# Find peaks for traits of interest
(peaks.si <- find_peaks(out.si, pseudomap.si, threshold = 5, peakdrop=3, drop=1.5) %>% 
    dplyr::arrange(chr, pos) %>%
    dplyr::select(- lodindex))
peaks5.si <- peaks.si %>%
  dplyr::filter(chr == 5, pos < 10)
pos_ss_si <- peaks5.si %>%
  dplyr::filter(lodcolumn == "mean_stamen_number") %>%
  dplyr::select(pos)
pos_ov_si <- peaks5.si %>%
  dplyr::filter(lodcolumn == "ril_ovule_num") %>%
  dplyr::select(pos)
pos_ft_si <- peaks5.si %>%
  dplyr::filter(lodcolumn == "IT_meandaystoflr") %>%
  dplyr::select(pos)

# investigate effects for chr5 region of interest
s1c_ss <- scan1coef(pr.si[ , 5], pheno = ph.si[,1], kinship = kinship.loco.si$`5`, 
          reml = TRUE)
s1c_ft <- scan1coef(pr.si[ , 5], pheno = ph.si[,2], kinship = kinship.loco.si$`5`, 
                    reml = TRUE)
s1c_ov <- scan1coef(pr.si[ , 5], pheno = ph.si[,3], kinship = kinship.loco.si$`5`, 
                    reml = TRUE)

# subset scan1 coefficients to region of interest
s1c_ss_roi <- s1c_ss[1:400,]
s1c_ft_roi <- s1c_ft[1:400,]
s1c_ov_roi <- s1c_ov[1:400,]

# plot QTL effects
plot_coefCC(x=s1c_ss_roi, columns = 1, scan1_output = out.si, map = pseudomap.si, main = "short stamen number")
plot_coefCC(x=s1c_ft_roi, columns = 2, scan1_output = out.si[,2,drop=FALSE], map = pseudomap.si, main = "flowering time")
plot_coefCC(x=s1c_ov_roi, columns = 3, scan1_output = out.si[,3,drop=FALSE], map = pseudomap.si, main = "ovule number")

# two dimensional scans
pvl_ss_ft <- scan_pvl(probs = pr.si$`5`, 
         pheno = ph.si[, c(1, 2)], 
         kinship = kinship.loco.si$`5`, 
         start_snp = 1, 
         n_snp = 400,
         cores=6)

pvl_ss_ov <- scan_pvl(probs = pr.si$`5`, 
                      pheno = ph.si[, c(1, 3)], 
                      kinship = kinship.loco.si$`5`, 
                      start_snp = 1, 
                      n_snp = 400,
                      cores=6)

pvl_ft_ov <- scan_pvl(probs = pr.si$`5`, 
                      pheno = ph.si[, c(2, 3)], 
                      kinship = kinship.loco.si$`5`, 
                      start_snp = 1, 
                      n_snp = 400,
                      cores=6)

save(pvl_ss_ft, file="./Data/pvl_ss_ft.Rdata")
save(pvl_ss_ov, file="./Data/pvl_ss_ov.Rdata")
save(pvl_ft_ov, file="./Data/pvl_ft_ov.Rdata")

(ss_ft_lrt <- calc_lrt_tib(pvl_ss_ft))
(ss_ov_lrt <- calc_lrt_tib(pvl_ss_ov))
(ft_ov_lrt <- calc_lrt_tib(pvl_ft_ov))


# create profile lod plot
#colnames(dat.si2$pheno)[c(1, 2)] <- c("Stamen number", "Flowering time")
markers <- as.data.frame(cbind(marker=names(pseudomap.si$`5`), marker_position=pseudomap.si$`5`)) %>%
  mutate(marker_position = as.numeric(marker_position))

pvl_ss_ft_df <- pvl_ss_ft %>% calc_profile_lods() %>% 
  merge(y=markers, by="marker")

pvl_ss_ov_df <- pvl_ss_ov %>% calc_profile_lods() %>% 
  merge(y=markers, by="marker")

pvl_ft_ov_df <- pvl_ft_ov %>% calc_profile_lods() %>% 
  merge(y=markers, by="marker")


# find marker where lod maximized if pleiotropic
ss_ft_pleio_index <- find_pleio_peak_tib(pvl_ss_ft, start_snp = 1)
ss_ov_pleio_index <- find_pleio_peak_tib(pvl_ss_ov, start_snp = 1)
ft_ov_pleio_index <- find_pleio_peak_tib(pvl_ft_ov, start_snp = 1)

# Bootstrapping is too computationally intensive, run on cluster
# Save R data files needed to do it: pr.si, kinship.loco.si[[5]]
save(ph.si, file="./Data/phenos_for_pleio_si.Rdata")
save(pr.si, file="./Data/allele_probs_for_pleio_si.Rdata")
save(kinship.loco.si, file="./Data/kinship_for_pleio_si.Rdata")

set.seed(2026-10-13) # set for reproducibility purposes.

# choosing start_snp and n_snp to cover the 1.5 lod intervals of the two traits in question
# and the index where pleiotropy likelihood maximized. Region of at least 50 SNPs (arbitrary), centered
# on that range
# cover intervals by including 6.68-10.05 cM, indices 72-111
b_out_ss_ft_1 <- boot_pvl(probs = pr.si[[5]],
                        pheno = lph.si[,1:2],
                        pleio_peak_index = ss_ft_pleio_index,
                        kinship = kinship.loco.si[[5]],
                        nboot = 500,
                        start_snp = 66,
                        n_snp = 50,
                        cores=7
                  )

b_out_ss_ft_2 <- boot_pvl(probs = pr.si[[5]],
                          pheno = lph.si[,1:2],
                          pleio_peak_index = ss_ft_pleio_index,
                          kinship = kinship.loco.si[[5]],
                          nboot = 500,
                          start_snp = 66,
                          n_snp = 50,
                          cores=7
)

b_out_ss_ft <- c(b_out_ss_ft_1, b_out_ss_ft_2)

save(b_out_ss_ft, file="~/Documents/GitHub/Stamen-loss-2025/Data/bootstrap_ss_ft.Rdata")

sum(b_out_ss_ft >= ss_ft_lrt) / length(b_out_ss_ft)
# 0 (P<0.001)

# cover intervals by including 0-11.972 cM, indices 1-134
b_out_ss_ov_1 <- boot_pvl(probs = pr.si[[5]],
                          pheno = lph.si[,1:3],
                          pleio_peak_index = ss_ov_pleio_index,
                          kinship = kinship.loco.si[[5]],
                          nboot = 500,
                          start_snp = 1,
                          n_snp = 134,
                          cores=7
)

b_out_ss_ov_2 <- boot_pvl(probs = pr.si[[5]],
                          pheno = lph.si[,1:3],
                          pleio_peak_index = ss_ov_pleio_index,
                          kinship = kinship.loco.si[[5]],
                          nboot = 500,
                          start_snp = 1,
                          n_snp = 134,
                          cores=7
)

b_out_ss_ov <- c(b_out_ss_ov_1, b_out_ss_ov_2)

save(b_out_ss_ov, file="~/Documents/GitHub/Stamen-loss-2025/Data/bootstrap_ss_ov.Rdata")
sum(b_out_ss_ov >= ss_ov_lrt) / length(b_out_ss_ov)
# 0.588

# cover intervals by including 0-11.972 cM, indices 1-134
b_out_ft_ov_1 <- boot_pvl(probs = pr.si[[5]],
                        pheno = lph.si[,c(2,3)],
                        pleio_peak_index = ft_ov_pleio_index,
                        kinship = kinship.loco.si[[5]],
                        nboot = 500,
                        start_snp = 1,
                        n_snp = 134,
                        cores=7
)

b_out_ft_ov_2 <- boot_pvl(probs = pr.si[[5]],
                          pheno = lph.si[,c(2,3)],
                          pleio_peak_index = ft_ov_pleio_index,
                          kinship = kinship.loco.si[[5]],
                          nboot = 500,
                          start_snp = 1,
                          n_snp = 134,
                          cores=7
)

b_out_ft_ov <- c(b_out_ft_ov_1, b_out_ft_ov_2)
save(b_out_ft_ov, file="~/Documents/GitHub/Stamen-loss-2025/Data/bootstrap_ft_ov.Rda")
sum(b_out_ft_ov >= ft_ov_lrt) / length(b_out_ft_ov)
# P=0.500

# we have n subjects and d phenotypes
# si: n=590, d=3  tk: n=341, d=3


# plot LOD traces for pleiotropy tests!

pleio_plot_ss_ft <- ggplot(pvl_ss_ft_df) + geom_line(aes(x = marker_position, y = profile_lod, colour = trait))+
  scale_color_manual(values=c("#D55E00", "#0072B2", "#009E73"), 
                     labels=c("pleiotropy", "stamen number", "flowering time")) +
  ylab("LOD")+xlab("Chromosome 5 position (cM)")+ theme_bw()+
        theme(legend.position = c(.3,.15), legend.title=element_blank(), legend.text = element_text(size=10)) + ylim(c(-30, 5))+
  annotate('text', label = "italic(P) < 0.001", x=25, y=3, size=6, parse=TRUE)


pleio_plot_ss_ov <- ggplot(pvl_ss_ov_df) + geom_line(aes(x = marker_position, y = profile_lod, colour = trait))+
  scale_color_manual(values=c("#D55E00", "#0072B2", "#490092"), 
                     labels=c("pleiotropy", "stamen number", "ovule number")) +
  ylab("LOD")+xlab("Chromosome 5 position (cM)")+theme_bw()+
  theme(legend.position = c(.3,.15), legend.title=element_blank(), legend.text = element_text(size=10)) + ylim(c(-30, 5))+
  annotate('text', label = "italic(P) == 0.588", x=25, y=3, size=6, parse=TRUE)


pleio_plot_ft_ov <- ggplot(pvl_ft_ov_df) + geom_line(aes(x = marker_position, y = profile_lod, colour = trait))+
  scale_color_manual(values=c("#D55E00", "#009E73", "#490092"), 
                     labels=c("pleiotropy", "flowering time", "ovule number")) +
  ylab("LOD")+xlab("Chromosome 5 position (cM)")+theme_bw()+
  theme(legend.position = c(.3,.15), legend.title=element_blank(), legend.text = element_text(size=10)) + ylim(c(-30, 5))+
  annotate('text', label = "italic(P) == 0.500", x=25, y=3, size=6, parse=TRUE)

pleio_fig <- plot_grid(pleio_plot_ss_ft, pleio_plot_ss_ov, pleio_plot_ft_ov, ncol = 3, labels = c("a", "b", "c"), label_size=18,align="h")

pleio_fig
save_plot("./Results/pleiotropy_lod_fig.pdf", plot=pleio_fig, base_width = 10, base_height = 6)
