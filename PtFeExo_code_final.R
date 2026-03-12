###Code for "Gilbert et al " Iron limitation alters diatom carbon flow through shifts in microbiome exometabolite consumption"
library(ggplot2)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(viridis)
library(vegan)
library(factoextra)
library(cowplot) 
library(ggpubr)

######Theme pub
theme_Publication <- function(base_size=14) {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size=base_size,)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.2), hjust = 0.5),
            text = element_text(),
            panel.background = element_blank(),
            plot.background = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(1)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(), 
            axis.line = element_line(colour="black"),
            axis.ticks = element_line(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            legend.direction = "horizontal",
            legend.key.size= unit(0.2, "cm"),
            legend.margin = unit(0, "cm"),
            legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.text = element_text(face="bold")
    ))
  
}

#Figure 1 - growth data and nanoSIMS Fe:C - this figure was made using GraphPad Prism


#Figure 2 - nanoSIP experiment
  ####Data: nanoSIMS incubation Cnet and Nnet values 
    xnet <- read.csv("nanoSIMS_13Cnet_15Nnet.csv")
    #Figure 2A and B were exported from L'image and annotated with Adobe Illustrator
    #Figure 2C - PtEn Cnet (final figure made and statistical analsysis done in GraphPad Prism)
    xnet %>%
      filter(Pt.or.bacteria == "Pt") %>%
      ggplot(aes(x = Iron, y = Cnet)) +
      geom_dotplot(aes(fill = Iron), binaxis = "y", stackdir = "center", dotsize = 0.5, pch = 16) +
      scale_fill_manual(values  = c("high" = "orange", "low" = "#1c75bc")) +
      theme_Publication()
    
    #Figure 2D 
    # Main plot
    pmain <- xnet %>%
      filter(!Pt.or.bacteria == "Pt") %>%
      filter(!Category == "Bacterial Controls - to plot") %>%
      ggplot(aes(x = Nnet, y = Cnet, shape = Iron, col = Iron)) +
      geom_point(stroke = 1, alpha = 0.75, size = 2)+
      scale_shape_manual(values = c("low" = 16, "high" = 1)) +
      scale_color_manual(values  = c("high" = "orange", "low" = "#1c75bc")) +
      geom_hline(yintercept = 0.118904245)+ #mean Cnet for killed and bacteria only control
      geom_vline(xintercept = 0.003648776) + #mean Nnet for killed bacteria control
      theme_Publication() +
      theme(legend.position = "bottom", legend.direction = "horizontal", panel.grid = element_blank())
    
    ##Subset bacterial rois for boxplots on the top and right 
    xnet_bacteria_ROIs <- xnet %>%
      filter(!Pt.or.bacteria == "Pt") %>%
      filter(!Category == "Bacterial Controls - to plot")
    
    # Marginal boxplot of x (top panel) and y (right panel)
    xplot <- ggboxplot(xnet_bacteria_ROIs, x = "Iron", y = "Nnet", 
                       fill = "Iron",
                       alpha = 0.5, ggtheme = theme_bw())+
      scale_fill_manual(values  = c("high" = "orange", "low" = "#1c75bc")) +
      rotate()
    
    yplot <- ggboxplot(xnet_bacteria_ROIs, x = "Iron", y = "Cnet",
                       fill = "Iron",
                       alpha = 0.5, ggtheme = theme_bw()) +
      scale_fill_manual(values  = c("high" = "orange", "low" = "#1c75bc")) 
    
    # Cleaning the plots
    yplot <- yplot + clean_theme() + rremove("legend")
    xplot <- xplot + clean_theme() + rremove("legend")
    
    # Arranging the plot using cowplot - Final Figure 
    
    plot_grid(xplot, NULL, pmain, yplot, ncol = 2, align = "hv", 
              rel_widths = c(3, 1), rel_heights = c(1, 3))
    
###Figures 3 & 4 - Exometabolomics
###Data - peak intensities, CoreMS/MSDial annotations, and sample metadata. Features have been filtered (blank flag <0.2) - 10,807 initial, 8948 final features
  #raw peak intensities  
    feature_int <- read.csv("FINAL_intensities.csv")
  
  #annotations
    feature_metadata <- read.csv("FINAL_annotations.csv")
    
  #metadata
    metadata <- read.csv("metadata.csv")
  
###Normalization
    #Normalize each value by the max feature value in each row
    feature_int_max <- feature_int
    rownames(feature_int_max ) <- feature_int_max$Feature.ID
    feature_int_max$Feature.ID <- NULL
    feature_int_max <- feature_int_max/do.call(pmax, feature_int_max)

####NMDS analysis###
    ###First, Include all timepoints (day5, day9), cultures (PT axenic, PT2763), and all [Fe] tested (0, 0.01, and 2 uM Fe-added) - Supplementary Figure X
    
    set.seed(19950109)
    bray_all <- vegdist(t(feature_int_max), method="bray")
    nmds_all <- metaMDS(bray_all) #Run 20 stress 0.075
    
    nmds__all_sample_scores <- scores(nmds_all) %>%
      as_tibble(rownames = "sample") %>%
      inner_join(metadata, by = "sample")
    
    nmds__all_sample_scores %>%
      ggplot(aes(x = NMDS1, y = NMDS2)) +
      geom_point(aes(col = iron, shape = timepoint, size = culture)) +
      scale_size_manual(values = c("PT2763" = 2, "PTAX" = 5)) +
      scale_color_manual(values = c("2Fe" = "#DE8A26", "0.01Fe" = "#6DCCDD", "0Fe" = "#3D58A7")) +
      theme_Publication() +
      theme(legend.position = "right", legend.direction = "vertical",  panel.border = element_rect(colour = "black")) 

    ####Looking at all the samples included, the low iron samples cluster away from the high iron the most at day 9.
    ###Additionally, 0 uM-added Fe and 0.01 uM Fe-added samples look virtually the same. 
    ###Will proceed with the 0.01 uM and the 2 uM Fe-added samples at day 9 for the remainder of the analysis.
    
 ###Figure 3A - Volcano plot. Base plot made in R, annotated in Adobe Illustrator. 
    
    ##Read in log2fc and pvalues from t-test (performed in mMtaboanalyst 6.0, see methods).
    #Metaboanalyst t-test: PTax T9 2uM and 0.01 uM Fe, normalize sum /log10
    
    volcano_ax_T9 <- read.csv("PTAX_T9_2_v_0.01_volcano_res.csv") #negative log2fc values = enriched in Fe deplete exudate
    

    #order by plot order column
    volcano_ax_T9 <- volcano_ax_T9 %>% arrange(desc(point_order_forplot))
    
    ##Volcano plot 
    volcano_ax_T9 %>%
      filter(!Stoichiometric.Classification == "not_detected") %>%
      #filter(point_size_forplot == 2) %>%
      ggplot(aes(y = -1*log2.FC., x = log10.raw.pval)) + #have Fe deplete enriched on top 
      geom_point(aes(col = Stoichiometric.Classification, alpha = alpha_value_forplot), size = 2) + #all points
      geom_text(aes(label = Metabolite_name_forplot),size = 2) +
      scale_color_manual(values = c('not_detected'=	'darkslategray', 'Peptide'=	'#fdbf6f', 'not_significant'	='cornsilk4','Organosulfur'=	'#f6999a', 'Unclassified'=	'#f1e479', 'Phytochemical'=	'#cab3d6', 'Lipid'=	'#b4d88b','Carbohydrate'=	'#a6cee2', 'A-Sugar'	='#1679b4')) +
      scale_alpha_manual(values = c("opaque" = 1, "not_opaque" = 0.3)) +
      geom_vline(xintercept = -log10(0.05)) +
      geom_hline(yintercept = 0) +
      theme_Publication() +
      theme(legend.position = "bottom", legend.direction = "horizontal", panel.grid = element_blank()) 

    ##Figure 3B - stacked barplot summarizing significantly different exometabolites in Fe-deplete v Fe-replete exuate
    
    #add a count column 
    volcano_ax_T9$count <- 1
    
      volcano_ax_T9_StoichSums <- volcano_ax_T9 %>%
      filter(raw.pval <=0.05 ) %>% #only significantly different ones
      filter(!Stoichiometric.Classification == "not_detected") %>%
      group_by(Stoichiometric.Classification,  DE_in_deplete_or_replete) %>%
      summarise_if(is.numeric, .funs = sum)

       volcano_ax_T9_StoichSums %>%
      ggplot(aes(x = count, y = DE_in_deplete_or_replete)) +
      geom_bar(stat = "identity", aes(fill = Stoichiometric.Classification), position = "fill") +
      scale_y_discrete(limits = c( "Fe_replete", "Fe_deplete")) +
     scale_fill_manual(values = c('not_detected'=	'darkslategray', 'Peptide'=	'#fdbf6f', 'not_significant'	='cornsilk4','Organosulfur'=	'#f6999a', 'Unclassified'=	'#f1e479', 'Phytochemical'=	'#cab3d6', 'Lipid'=	'#b4d88b','Carbohydrate'=	'#a6cee2', 'A-Sugar'	='#1679b4', "Peptide-S" = "#e16f26") ) +
      theme_Publication() 
    
###Figure 4 - Consumption/production patterns of the enrichment culture exometabolites 
  ##Examining all exometabolites and their production/consumption patterns using k-means clustering
    #Data: log2fc and pvalues from t-test (performed in metaboanalyst 6.0, see methods).
      #Metaboanalyst t-test compares PtEn (Pt-enrichment co culture) versus PtAx (Pt Axenic) at Day 9. Independently compared the 2uM PtEn/PtAx and 0.01 uM Fe PtEn/PtAx, normalized peak intensities by sum and log10 transformed 
    
    #T-Test results for 0.01Fe 
    PTEN_v_PTAX_T9_0.01Fe <- read.csv("PTEN_v_PTAX_T9_0.01_volcano_res.csv") #11 features filtered out due to constant values across the tested samples
    
    #T-test results for 2Fe
    PTEN_v_PTAX_T9_2Fe <- read.csv("PTEN_v_PTAX_T9_2_volcano_res.csv") #1 feature filtered out due to constant values across the tested samples
    
    #Prepare data for kmeans clustering on log2fc values in the 0.01Fe and 2 Fe comparisons
    
    kmeans_dat <- merge(PTEN_v_PTAX_T9_0.01Fe[c(1:5)], PTEN_v_PTAX_T9_2Fe[c(1:5)], by = "Feature.ID", all = T)
    rownames(kmeans_dat) <- kmeans_dat$Feature.ID
    
    #Replace all NA (meaning, it was retained in the analysis for only one condition due to constant values) with 0 (no change), for example Feature_10267 is present in the 2 uM Fe but not 0.01 uM Fe

    kmeans_dat[is.na(kmeans_dat)] <- 0
    
    
   ##Kmeans clustering - from R stats package (4.3.1)
    set.seed(01191995)
    #Kmeans clustering based on patterns between the Enrichment vs Axenic under 2Fe and 0.01 Fe conditions, The way I choose number of clusters is running it multiple times until the cluster patterns make sense
    
    kmeans_res <-  kmeans(kmeans_dat[c(3,7)], 12, iter.max = 20, nstart = 25)
    
    #Get cluster assignment for each Feature, and merge with feature metadata 
    kmeans_res_clusters <- as.data.frame(kmeans_res$cluster)
    
    kmeans_res_clusters$Feature.ID <- rownames(kmeans_res_clusters)
    
    kmeans_res_clusters <- kmeans_res_clusters %>% rename(kmeans_group = `kmeans_res$cluster`)
    
    #merge with Feature metadata and create heatmap dataframe with clusters as annotation
    feature_metadata <- merge(feature_metadata, kmeans_res_clusters, by = "Feature.ID")
    
    #merge kmeans dataset with feature metadata
    kmeans_dat <- merge(kmeans_dat, feature_metadata, by = "Feature.ID")
    
    #Before we make the heatmap, need to get mean log2fc for each cluster in the high Fe condition and then order the clusters by lowest to highest average log2fc in the high Fe condition
    Fe_replete_clusterave <- kmeans_dat[c(1, 7, 72)] %>% #select Fe replete log2fc col & kmeans group
      group_by(kmeans_group) %>%
      summarise_if(is.numeric, .funs = mean) %>%
      arrange(Fe_replete_log2.FC.)  %>% #arrange from most negative (consumed with microbiome present) to most postive (produced with microbiome present)
      rename(Fe_replete_log2FC_ave = Fe_replete_log2.FC.)
    
    #create column using rownames (which are now numbered by ave log2fc)
    
    Fe_replete_clusterave$kmeans_group_arranged <- rownames(Fe_replete_clusterave)
    
    #now merge the new assignments to the data - we will use this new group assignment to arrange the heatmap
    
    kmeans_dat <- merge(kmeans_dat, Fe_replete_clusterave, by = "kmeans_group") 
    
    ##Prepare data for heatmap - the heatmap will be two rows and columns annotated with kmeans cluster
    
    rownames(kmeans_dat) <- kmeans_dat$Feature.ID
    
    kmeans_dat$kmeans_group_arranged <- as.factor(kmeans_dat$kmeans_group_arranged)
    
    #arrange by new kmeans group 
    kmeans_dat <- kmeans_dat %>%
      arrange(as.numeric(as.character(kmeans_group_arranged))) #as charecter sets it from 1-10 (not 1, 10, 11, 12, 2, etc)
    
    #Supplementary Figure S4B - Plot was flipped and further annotated with exometabolite names in Adobe Illustrator 
    pheatmap( kmeans_dat[c(4,8)],
              cluster_rows = F,  
              cluster_cols = F,
              breaks = seq(-10,10, length.out=(28 + 1)), 
              color = colorRampPalette(c("navyblue", "white", "red"))(28),
              show_rownames = F,
              annotation_row = kmeans_dat[c(74)]) #the kmeans group assignment
    
  ##Figure 4A - DOC data was normalized in excel and statistically analyzed and plotted using GraphPad Prism 
  ###Figure 4B
    write.csv(kmeans_dat, "kmeans_dat_Jan272026.csv")
    
    ##Added a column to annotate metabolites from MSDIAL and CoreMS - manually 
    kmeans_dat_new <- read.csv("kmeans_dat_Jan272026.csv")
    
    #Lock in the order of points by size_for_annotations column
    kmeans_dat_new  <-  kmeans_dat_new%>% arrange(size_for_annotations)
    
    ##Make df of only PTAX T9 in the 0.01 uM condition (Fe deplete condition)
    ptax_T9_fedeplete_abundance <- feature_int_max[c(19,35,36)]
    
    #create a column showing average exometabolite abundance of the three reps
    
    ptax_T9_fedeplete_abundance <- ptax_T9_fedeplete_abundance %>%
      mutate(PTAX_T9_P01_average = ((ie_231206_ngptfe_PTAX_T0_P01_B_u_22 + ie_231206_ngptfe_PTAX_T9_P01_A_u_42 +ie_231206_ngptfe_PTAX_T9_P01_C_u_20)/3))
    
    #make feature id column
    ptax_T9_fedeplete_abundance$Feature.ID <- rownames(ptax_T9_fedeplete_abundance)
    
    
    #merge with kmeans dat new
    
    kmeans_dat_new_2 <- merge(kmeans_dat_new, ptax_T9_fedeplete_abundance, by = "Feature.ID", all.x = T)
    
    ##Also merge log2fc of PTAX Fedeplete/Fereplete
    ##BUT ONLY KEEP significantly different ones in the PTAX_T9 df but keep all of the kmeans ones
    volcano_ax_T9_significant <- volcano_ax_T9 %>%
      filter(raw.pval <= 0.05)
    
    kmeans_dat_new_2 <- merge(kmeans_dat_new_2,  volcano_ax_T9_significant[c(1:7)] , by = "Feature.ID", all.x = T)
    
    ##Manually add column to signify exometabolites to annotate on the plot
    write.csv(kmeans_dat_new_2, "kmeans_dat_02022026.csv")
    kmeans_dat_new_2 <- read.csv("kmeans_dat_02022026.csv")
  
  ####Figure 4B
    kmeans_dat_new_2 %>%
      filter(!Stoichiometric.Classification_withSPep == "Undetected") %>%
      filter(Fe_deplete_raw.pval <=0.05 ) %>% #Keep only sig dif in Fe deplete
      filter(Fe_deplete_log2.FC. < 0 ) %>% #Keep only CONSUMED (negative log2fc)
      ggplot(aes(y = Fe_deplete_log2.FC., x = PTAX_T9_P01_average)) +
      geom_point(aes(col= Stoichiometric.Classification, shape = consumed_produced_sig, alpha = consumed_produced_sig, size = as.factor(size_for_annotations))) +
      scale_color_manual(values = c('not_detected'=	'darkslategray', 'Peptide'=	'#fdbf6f', 'not_significant'	='cornsilk4','Organosulfur'=	 '#f6999a', 'Unclassified'=	'#f1e479', 'Phytochemical'=	'#cab3d6', 'Lipid'=	'#b4d88b','Carbohydrate'=	'#a6cee2', 'A-Sugar'	='#0096FF', "Peptide-S" = "#ee2825") ) +
      scale_alpha_manual(values = c("consumed_both"  = 0.7,   "consumed_FeReplete"  = 0.7,        
                                    "consumed_FeDeplete"    = 1,
                                    "no_sig_change"     = 0.7,              
                                    "produced_FeDeplete_consumed_FeReplete" = 0.7,
                                    "produced_FeDeplete"    = 0.7,              
                                    "produced_FeReplete"     = 0.7,
                                    "consumed_FeDeplete_produced_FeReplete" = 1,
                                    "produced_both" = 0.7))+
      scale_shape_manual(values = c("consumed_both"  = 16,   "consumed_FeReplete"  = 16,               
                                    "consumed_FeDeplete"    = 17,
                                    "no_sig_change"     = 16,              
                                    "produced_FeDeplete_consumed_FeReplete" = 16,
                                    "produced_FeDeplete"    = 16,              
                                    "produced_FeReplete"     = 16,
                                    "consumed_FeDeplete_produced_FeReplete" = 17,
                                    "produced_both" = 16))+
      scale_size_manual(values = c("3" = 3.5, "2" = 2.5)) +
      geom_text(aes(label = Metabolite.name...FOR.PLOT),vjust = -0.5, size = 3) +
      theme_Publication() +
      theme(legend.position = "right", legend.direction = "vertical") +
      geom_hline(yintercept = -2) 
    
    
    
   
#####Figure 5 - 16S data and MAG data
  #####16S rRNA analysis for Figure 5A 
    ###DADA2 processing of 16S rRNA from Laragen
    if (!require("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
    
    BiocManager::install("dada2")
    
    library(dada2); packageVersion("dada2")
    
    ##Raw 16S rRNA data: download using the following link https://zenodo.org/records/18944121
    # change this path variable to wherever the sequencing data are stored
   # path <- 'folder where raw 16S data was downloaded and unzipped'
    
    # get file names
    list.files(path)
    fnFs <- sort(list.files(path, pattern="_R1_001.fastq.gz", full.names = TRUE))
    fnRs <- sort(list.files(path, pattern="_R2_001.fastq.gz", full.names = TRUE))
    sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
    
    # assess quality profiles
    plotQualityProfile(fnFs[1:21])
    plotQualityProfile(fnRs[1:21])
    # both forward an revers reads look good so trim both to 140
    
    # filter based on quality and trim to 140 bases
    filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
    filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
    names(filtFs) <- sample.names
    names(filtRs) <- sample.names
    out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(140,140),
                         maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
                         compress=TRUE, multithread=FALSE)
    head(out)
    
    # learn error rates
    errF <- learnErrors(filtFs, multithread=FALSE)
    errR <- learnErrors(filtRs, multithread=FALSE)
    plotErrors(errF, nominalQ=TRUE)
    plotErrors(errR, nominalQ=TRUE)
    
    # The red line shows the error rates expected under the nominal definition of the Q-score. Here the estimated error rates (black line) are a good fit to the observed rates (points), and the error rates drop with increased quality as expected.
    #Looks fine
    
    # sample inference
    dadaFs <- dada(filtFs, err=errF, multithread=FALSE)
    dadaRs <- dada(filtRs, err=errR, multithread=FALSE)
    dadaFs[[1]] #58 sequence variants from 1895 input unique sequences 
    dadaRs[[1]] #53 sequence variants from 2558 unique sequences 
    
    # merge paired reads
    mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
    
    
    # construct sequence table
    seqtab <- makeSequenceTable(mergers)
    dim(seqtab) #There are 530 unique ASVs
    table(nchar(getSequences(seqtab)))
    
    
    # remove chimeras
    seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=FALSE, verbose=TRUE)
    dim(seqtab.nochim)
    sum(seqtab.nochim)/sum(seqtab) #chimeras only account for ~3% of the merged sequence reads
    
    # track reads through different steps
    getN <- function(x) sum(getUniques(x))
    track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
    colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
    rownames(track) <- sample.names
    head(track) #We kept the majority of our raw reads, and there is no over-large drop associated with any single step.
    
    # assign taxonomy
    ###Downloaded SILVA from https://zenodo.org/records/4587955 (v138)
    taxa <- assignTaxonomy(seqtab.nochim, file.path("12112023 - Naomi Gilbert/taxonomy_db/silva_nr99_v138.1_train_set.fa.gz"), multithread=FALSE)
    taxa.print <- taxa # Removing sequence rownames for display only
    rownames(taxa.print) <- NULL
    head(taxa.print)
    
    #downloaded RDP 18 from: https://zenodo.org/records/4310151
    taxa2 <- assignTaxonomy(seqtab.nochim, file.path("12112023 - Naomi Gilbert/taxonomy_db/rdp_train_set_18.fa.gz"), multithread=FALSE)
    taxa2.print <- taxa2 # Removing sequence rownames for display only
    rownames(taxa2.print) <- NULL
    head(taxa2.print)
    
    saveRDS(seqtab.nochim, file = "ASVtable.rds")
    saveRDS(taxa, file = "SILVAv138_taxtable.rds")
    saveRDS(taxa2, file = "RDPv18_taxtable.rds")
    
    #Get sequences
    seqs <- as.data.frame(getSequences(seqtab.nochim))
    
    ##Phyloseq analysis
    library(phyloseq)
    library(vegan)

    
    # change this path variable to wherever the ASV data are stored
    path <- 'ASV_table/'
    
    seqtab <- readRDS(file.path(path, 'ASVtable.rds'))    # sequence table from DADA2 analysis
    
    tax <- readRDS(file.path(path, 'SILVAv138_taxtable.rds'))       # taxonomy table from  DADA2 analysis -  Silva database
    
    tax2 <- readRDS(file.path(path, 'RDPv18_taxtable.rds')) # alternate taxonomy table from DADA2 analaysis -  RDP database
    
    tax3 <- cbind(tax, tax2[,"Genus"])
    colnames(tax3)[7] <- "RDPGenus"
    
    # metadata file - 16S amplicon
    metadata <- read.csv(file.path(path, 'metadata_16S.csv'), header=TRUE, row.names=1)
    
    
    # create phyloseq object from loaded data
    ps <- phyloseq(otu_table(seqtab, taxa_are_rows=FALSE), 
                   sample_data(metadata), 
                   tax_table(tax3))
    
    # add dna seqs to phyloseq object and rename ASVs
    dna <- Biostrings::DNAStringSet(taxa_names(ps))
    names(dna) <- taxa_names(ps)
    ps <- merge_phyloseq(ps, dna)
    taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
    tax4 <- cbind(tax_table(ps), taxa_names(ps))
    colnames(tax4)[8] <- "Species"
    tax_table(ps) <- tax_table(tax4)
    
    # filter to include only Bacterial and Acchaeal sequences and remove any 
    #  Chloroplast of Mitochondrial reads
    ps <- ps %>% 
      subset_taxa((Kingdom == "Bacteria" | Kingdom == "Archaea") &
                    (is.na(Order) |  Order != "Chloroplast" ) &
                    (is.na(Family) | Family != "Mitochondria"))
    
    total_reads = sample_sums(ps)
    hist(total_reads, breaks=100)
    
    
    taxa_are_rows(ps)
    rarecurve((otu_table(ps)),   # rarefaction curve
              step=50, cex=0.5)
    
    # keep taxa detected in at least 3 samples, this can be changed and was 
    # determined based on the experimental design and the data
    ps <- filter_taxa(ps, function(x) sum(x >= 5) >= 3, TRUE) 
    #remove blank
    ps_noblank <- ps %>% 
      subset_samples(!time == "blank")
    
    
    #######Ordination - check to see how samples separate based on condition
    # Transform data to proportions as appropriate for Bray-Curtis distances
    ps.prop <- transform_sample_counts(ps_noblank, function(otu) otu/sum(otu))
    ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
    p2 <-  plot_ordination(ps.prop, ord.nmds.bray, color="iron_uM", shape = "time", title="BrayCurtis NMDS, stress=0.027")
    p2 + geom_point(size = 5)
    
    
  ######Create a Table where samples = columns and rows = ASVs
    ASV_table <- as.data.frame(t(seqtab))
    rownames(ASV_table) <- rownames(tax4)
    ASV_table$ASV <- rownames(ASV_table)
    
    ASV_table_long <- ASV_table %>%
      pivot_longer(cols = c('NG-FeExp4-1',	'NG-FeExp4-2',	'NG-FeExp4-3',	'NG-FeExp4-4',	'NG-FeExp4-5',	'NG-FeExp4-6',	'NG-FeExp4-7',	'NG-FeExp4-8',	'NG-FeExp4-9',	'NG-FeExp4-10',	'NG-FeExp4-11',	'NG-FeExp4-12',	'NG-FeExp4-13',	'NG-FeExp4-14',	'NG-FeExp4-15',	'NG-FeExp4-16',	'NG-FeExp4-17',	'NG-FeExp4-18',	'NG-FeExp4-19',	'NG-FeExp4-20',	'NG-FeExp4-21'), names_to = "sample_name",
                   values_to = "ASV_count")
    #merge with metadata
    metadata$sample_name <- rownames(metadata)
    
    ASV_table_long <- merge(ASV_table_long, metadata, by = "sample_name")
    
    #convert taxonomy to dataframe
    tax4_df <- as.data.frame(tax4)
    tax4_df$ASV <- tax4_df$Species
    
    ###Calculate relative abundance of each ASV within sample, add column
    ASV_table_long <- merge(ASV_table_long , tax4_df, by = "ASV")
    ASV_table_long_relabun <- ASV_table_long %>% 
      filter(!Order == "Chloroplast") %>%
      group_by(sample_name) %>% mutate(relative_abundance = ASV_count / sum(ASV_count))
    
    ASV_table_long_relabun$relative_abundance_perc <-  (ASV_table_long_relabun$relative_abundance)*100
    
    #checking that each sample adds up to one
    ASV_table_long_relabun %>%
      ggplot(aes(x= relative_abundance, y = sample_name)) +
      geom_bar(stat = "identity")
    
    
    #Get mean and sd of each ASV rel abundance across iron_uM*time 
    ##Get Mean and SD of relative abundnace of each family within each timepoint
    data_summary <- function(data, varname, groupnames){
      require(plyr)
      summary_func <- function(x, col){
        c(mean = mean(x[[col]], na.rm=TRUE),
          sd = sd(x[[col]], na.rm=TRUE))
      }
      data_sum<-ddply(data, groupnames, .fun=summary_func,
                      varname)
      data_sum <- rename(data_sum, c("mean" = varname))
      return(data_sum)
    }
    
    #Get stats on mean and standard deviation
    ASV_table_long_relabun_DA_ASVs_stats <- data_summary(ASV_table_long_relabun_DA_ASVs, varname="relative_abundance_perc", groupnames=c("iron_uM" , "ASV_genus", "time")) 
    
    #####Figure 5A
      #Break up figure to group top ASVs with relative abundance >10%
    ASV_table_long_relabun_DA_ASVs_stats %>%
      filter(ASV_genus =='ASV2 - NA - NA'|
               ASV_genus=='ASV3 - Algoriphagus - Algoriphagus'|
               ASV_genus=='ASV5 - Labrenzia - Roseibium'|
               ASV_genus=='ASV4 - Oceanicaulis - Oceanicaulis') %>% #Taxa that have Rel Abun > 10%
      filter(!time == "blank") %>%
      filter(!time == "prepool") %>%
      ggplot(aes(x=relative_abundance_perc, y=reorder(ASV_genus, relative_abundance_perc))) + 
      geom_bar(aes(fill = iron_uM), stat = "identity", position=position_dodge(.9) ) +
      geom_errorbar(aes(group = iron_uM, xmin=relative_abundance_perc-sd, xmax=relative_abundance_perc+sd), position=position_dodge(.9), width = 0.4) +
      scale_fill_manual(values = c("2" = "#DE8A26", "0.01" = "#6DCCDD", "0" = "#3D58A7")) +
      # geom_text(aes(label = round(relative_abundance_perc,2)), size=3, hjust = -0.9) +
      facet_wrap(~time) +
      theme_bw() +
      theme(axis.text = element_text(size = 12))
    
    #ASVs with relative abundace <10%
    ASV_table_long_relabun_DA_ASVs_stats %>%
      filter(ASV_genus=='ASV8 - Roseitalea - NA'|
               ASV_genus=='ASV6 - Phaeodactylibacter - Phaeodactylibacter'|
               ASV_genus=='ASV7 - NA - Amylibacter'|
               ASV_genus=='ASV10 - Cohaesibacter - NA'|
               ASV_genus=='ASV12 - Seohaeicola - NA'|
               ASV_genus=='ASV11 - Marivita - Marivita'|
               ASV_genus=='ASV14 - Roseovarius - Roseovarius'|
               ASV_genus=='ASV13 - Marinobacter - Marinobacter'|
               ASV_genus=='ASV15 - Marinobacter - Marinobacter'|
               ASV_genus=='ASV16 - Balneola - Balneola'|
               ASV_genus=='ASV18 - NA - NA'|
               ASV_genus=='ASV17 - Oceanicaulis - Oceanicaulis'|
               ASV_genus=='ASV19 - Rhodobaculum - NA'|
               ASV_genus=='ASV21 - Thalassobaculum - Thalassobaculum'|
               ASV_genus=='ASV55 - Alcanivorax - Alcanivorax') %>% #Top most abundant taxa
      # filter(iron_uM == "2") %>%
      # filter(time == "T5") %>%
      # filter(relative_abundance_perc >=0.1) %>%
      filter(!time == "blank") %>%
      filter(!time == "prepool") %>%
      ggplot(aes(x=relative_abundance_perc, y=reorder(ASV_genus, relative_abundance_perc))) + 
      geom_bar(aes(fill = iron_uM), stat = "identity", position=position_dodge(.9) ) +
      geom_errorbar(aes(group = iron_uM, xmin=relative_abundance_perc-sd, xmax=relative_abundance_perc+sd), position=position_dodge(.9), width = 0.4) +
      scale_fill_manual(values = c("2" = "#DE8A26", "0.01" = "#6DCCDD", "0" = "#3D58A7")) +
      # geom_text(aes(label = round(relative_abundance_perc,2)), size=3, hjust = -0.9) +
      facet_wrap(~time) +
      theme_bw() +
      theme(axis.text = element_text(size = 12))
      
      
    ###ANCOMBC Analysis for TilePlot accompanying the relative abundance plot 
    library(ANCOMBC)
    ###0Fe/2Fe
    ancombDA_T9_0_v_2 <- suppressWarnings(ancombc(phyloseq = ps %>%
                                                    subset_samples(time == "T9") %>%
                                                    subset_samples(iron_uM == "2_Fe" |  iron_uM == "0_Fe"),
                                                  tax_level = 'Species',
                                                  formula = "iron_uM", 
                                                  p_adj_method = "fdr", alpha = 0.05,
                                                  prv_cut = 0.10, lib_cut = 1000, 
                                                  group = 'iron_uM', struc_zero = TRUE))
    
    
    # put the reults together for output
    ancombDA_T9_0_v_2_res <- ancombDA_T9_0_v_2$res
    #lfsc
    ancombDA_T9_0_v_2_lfc = ancombDA_T9_0_v_2_res$lfc
    ancombDA_T9_0_v_2_lfc$lfc_2Fe_v_0Fe <-  ancombDA_T9_0_v_2_lfc$iron_uM2_Fe
    
    #adjusted pval
    ancombDA_T9_0_v_2_qval = ancombDA_T9_0_v_2_res$q
    ancombDA_T9_0_v_2_qval$qval_2Fe_v_0Fe <-   ancombDA_T9_0_v_2_qval$iron_uM2_Fe
    
    #diffabundanttaxa
    ancombDA_T9_0_v_2_res_diff = ancombDA_T9_0_v_2_res$diff_abn
    ancombDA_T9_0_v_2_res_diff$diff_2Fe_v_0Fe <- ancombDA_T9_0_v_2_res_diff$iron_uM2_Fe
    
    #merge
    ancombDA_T9_0_v_2_res_merged <- ancombDA_T9_0_v_2_lfc %>%
      left_join(ancombDA_T9_0_v_2_qval, by = "taxon") %>%
      left_join(ancombDA_T9_0_v_2_res_diff, by = "taxon")
    
    ancombDA_T9_0_v_2_res_merged$ancombc_test <- "T9_2_v_0"
    
    #####0.01Fe/2Fe
    ancombDA_T9_0.01_v_2 <- suppressWarnings(ancombc(phyloseq = ps %>%
                                                       subset_samples(time == "T9") %>%
                                                       subset_samples(iron_uM == "2_Fe" |  iron_uM == "0.01_Fe"),
                                                     tax_level = 'Species',
                                                     formula = "iron_uM", 
                                                     p_adj_method = "fdr", alpha = 0.05,
                                                     prv_cut = 0.10, lib_cut = 1000, 
                                                     group = 'iron_uM', struc_zero = TRUE))
    
    
    # put the reults together for output
    ancombDA_T9_0.01_v_2_res <- ancombDA_T9_0.01_v_2$res
    
    #lfsc
    ancombDA_T9_0.01_v_2_lfc = ancombDA_T9_0.01_v_2_res$lfc
    ancombDA_T9_0.01_v_2_lfc$lfc_2Fe_v_0.01Fe <-  ancombDA_T9_0.01_v_2_lfc$iron_uM2_Fe
    
    #adjusted pval
    ancombDA_T9_0.01_v_2_qval = ancombDA_T9_0.01_v_2_res$q
    ancombDA_T9_0.01_v_2_qval$qval_2Fe_v_0.01Fe <- ancombDA_T9_0.01_v_2_qval$iron_uM2_Fe
    
    #diffabundanttaxa
    ancombDA_T9_0.01_v_2_res_diff = ancombDA_T9_0.01_v_2_res$diff_abn
    ancombDA_T9_0.01_v_2_res_diff$diff_2Fe_v_0.01Fe <- ancombDA_T9_0.01_v_2_res_diff$iron_uM2_Fe
    
    #merge
    ancombDA_T9_0.01_v_2_res_merged <- ancombDA_T9_0.01_v_2_lfc %>%
      left_join(ancombDA_T9_0.01_v_2_qval, by = "taxon") %>%
      left_join(ancombDA_T9_0.01_v_2_res_diff, by = "taxon")
    
    ancombDA_T9_0.01_v_2_res_merged$ancombc_test <- "T9_2_v_0.01"
    
    #Combine the results, just lfc and diff abun result
    ##rbind for tidy format
    ancombDA_T9_all <- rbind(ancombDA_T9_0.01_v_2_res_merged[c(1,3,6, 9,11)], ancombDA_T9_0_v_2_res_merged[c(1,3,6,9,11)])
    ancombDA_T9_all$ASV <-  ancombDA_T9_all$taxon
    
    ancombDA_T9_all <- merge( ancombDA_T9_all, tax4_df, by = "ASV")
    
    #Main figure plot order
    ancombDA_T9_all <- merge(ancombDA_T9_all, ASV_order_for_DA_plot, by = "Species")
    
    ####Just those in the final plot
    ancombDA_T9_all %>%
      filter(ancombc_test == "T9_2_v_0.01") %>%
      filter(Order_for_DA_plot <= 19) %>%
      ggplot(aes(x=ancombc_test, y = reorder(ASV_genus, -Order_for_DA_plot))) +
      geom_tile(aes(fill = iron_uM2_Fe.x)) +
      geom_text(aes(label = iron_uM2_Fe.y)) +
      scale_fill_gradient2(low = "#36528E", mid = "white", high = "#BA5127", midpoint = 0) +
      theme(axis.text.x = element_text(angle = 90))
        
  
  ##Figure 5B - MAG pathways of interest
    final_master_annotations <- read.csv(" final_master_annotations.csv")
    
    ###x-axis sums
    final_master_annotations_Sums <-  final_master_annotations %>%
      group_by(bin_classification, Major.category, Sub.category, x.axis, ancombc_order) %>%
      summarise_if(is.numeric, .funs = sum)
    
    #####MAG stats and matching to 16S rRNA amplicon data
    
    genomeInfo <- read.csv("MAG_to_16S_and_tree.csv")
    
    final_master_annotations_Sums <- merge(final_master_annotations_Sums[c(1:7)], genomeInfo, by = "bin_classification")
    
    ##Import color key for aromatics, sulfur and lipid catabolism
    aromatic_S_lipid_key <- read.csv("Key_for_sulfur_aromatics_lipids_nucleotide.csv")
    
    final_master_annotations_Sums <- merge(final_master_annotations_Sums, aromatic_S_lipid_key, by.x = "x.axis", all.x = T)
    
    ###Figure 5B - base plot here, further cleaned up and annotated in Adobe Illustrator
    final_master_annotations_Sums %>%
      filter(Major.category == "Lipid catabolism" | Major.category == "Nucleotide/nucleoside catabolism" | Major.category == "Alternative C Usage (Alkanes/Aromatics/VOCs, CO/CO2)") %>%
      #  filter(Major.category == "Nucleotide/nucleoside catabolism") %>%
      filter(!x.axis == "Carbon monoxide oxidation (pathway)") %>%
      filter(ancombc_res == "lowFe" | ancombc_res == "no change/notsig") %>%
      filter(count > 0) %>%
      ggplot(aes(y=x.axis, x = bin_classification)) +
      geom_tile(aes(fill = Color_cat), col = "black") +
      scale_fill_manual(values = c('Full pathway'='#f6eff7',
                                   'Dehydrogenase'='#d0d1e6',
                                   'Dioxygenase'='#a6bddb',
                                   'Hydroxylase'='#67a9cf',
                                   'Monooxygenase'='#3690c0',
                                   'Transcriptional Regulator'='#02818a',
                                   'Transport'='#0074D9',
                                   'Lipase'='#8c510a',
                                   'Lipase/esterase'='#d8b365',
                                   'Phospholipase'='#f6e8c3',
                                   'Phospholipase/esterase'='#f1a340',
                                   'Purine'='#B10DC9',
                                   'Purine/Pyrimidine'='#85144b',
                                   'Pyrimidine'='#FF851B')) +
      theme_bw() + 
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
      scale_x_discrete(limits = c('CONCOCT_MAGS_bin.053 - g__SHAN690',
                                  'MetaBAT_MAGs_bin.049 - s__Roseovarius sp024742835',
                                  'CONCOCT_MAGS_bin.033 - g__Roseovarius',
                                  'CONCOCT_MAGS_bin.045 - g__Thalassobaculum',
                                  'CONCOCT_MAGS_bin.027 - s__Alcanivorax xenomutans',
                                  'MetaBAT_MAGs_bin.030 - s__Roseibium aggregatum_A',
                                  'CONCOCT_MAGS_bin.030 - s__Roseibium sp001890945',
                                  'MaxBin_MAGs_Bin.004 - s__Roseitalea stylonematis',
                                  'CONCOCT_MAGS_bin.014 - s__EhC02 sp024304985',
                                  'CONCOCT_MAGS_bin.057 - s__HXMU1420-13 sp017640605',
                                  'CONCOCT_MAGS_bin.024 - g__DT-110',
                                  'CONCOCT_MAGS_bin.021 - g__Rhodobaculum'))  +
      scale_y_discrete(limits = c('Phenylacetate degradation (pathway)',	'Ethylbenzene dehydrogenase (ebdA)',	'2-halobenzoate 1,2-dioxygenase (cbdA)',	'4-amino-3-hydroxybenzoate 2,3-dioxygenase (ahdA)',	'Aniline dioxygenase (atdA)',	'Benzoate 1,2-dioxygenase',		'Ortho-halobenzoate 1,2-dioxygenase (ohbB)',	'Phenylpropionate dioxygenase',	'Phthalate dioxygenase',	'Pyrene dioxygenase (pydA)',	'P-hydroxybenzoate hydroxylase (pobA)',	'Acetone monooxygenase (acmA)',	'Alkane 1-monooxygenase (alkB)',	'Flavin binding monooxygenases (almA)',	'zTransport_benzoate',	'GDSL-like Lipase/Acylhydrolase',	'Lipase family lipA',	'Lipase family lipB',	'Lipase family lipP',	'Lipase family member N lipN',	'Triacylglycerol lipase (EC 3.1.1.3)',	'Esterase/lipase estA',	'Lysophospholipase',	'Patatin-like phospholipase',	'Phospholipase/carboxylesterase',	'Phospholipase/carboxylesterase estB',	'zTransport_lipase',	"deoD - 5'-methylthioadenosine phosphorylase",	"deoB - 	phosphopentomutase", 'deoD/punA - Purine-nucleoside phosphorylase',	'yifH - purine-nucleoside',	'Adenine deaminase',	'Adenosine deaminase',	'xdhD - Hypoxanthine oxidase',	'Xanthine dehydrogenase',	'Pyrimidine-nucleoside phosphorylase (pdp)',	'Uridine phosphorylase (udp)',	'deoA - Thymidine phosphorylase',	'Cytidine deaminase',	"5'-nucleotidase (K01081)",	'deoC - deoxyribose-phosphate aldolase',	"surE - 5'/3'-nucleotidase",	'ppnP - purine/pyrimidine-nucleoside phosphorylase',	"ushA - 5'-nucleotidase",	"zTransport_deoxyribonucleoside",	'zTransport_nucleoside',	"zTransport_adenosine, guanosine, 2'-deoxyguanosine,inosine,xanthosine",	'zTransport_Xanthine uracil ',	'zTransport_cytosine',	'zTransport_cytosine/purines, uracil, thiamine, allantoin',	'zTransport_adenine',	'zTransport_cytidine,adenosine,thymidine,inosine,xanthosine',	'zTransport_cytidine,adenosine,guanosine,thymidine,inosine','zTransport_guanosine,hypoxanthine'))
    
######Supplementary Figures###
    
  ###Supplementary Figure S2: Supplemental nanoSIP plots
    #Supp Figure S2A-C, E-G were made and statistically evaluated in GraphPad Prism 
    ##Supp Figure S2D
    xnet %>%
      filter(!Pt.or.bacteria == "Pt") %>%
      filter(!Category == "Bacterial Controls - to plot") %>%
      ggplot(aes(x = Nnet, y = Cnet, shape = Pt.or.bacteria, col = Iron)) +
      geom_point(aes(shape = shape), stroke = 1.5, alpha = 0.75, size = 3)+
      scale_shape_manual(values = c("low_bacteria_attached" = 17, "low_bacteria_freeliving" = 16, "high_bacteria_attached" = 2, "high_bacteria_freeliving" = 1)) +
      scale_color_manual(values  = c("high" = "orange", "low" = "#1c75bc")) +
      geom_hline(yintercept = 0.118904245)+ #mean Cnet for killed and bacteria only control
      theme_Publication() +
      theme(legend.position = "right", legend.direction = "vertical")
    
    
  ###Supplementary Figure S3: Chemical charectersics of Pt exudate versus exometabolites consumed under Fe replete/deplete
    ##Data: Feature information for exometabolites significantly enriched in Fe replete vs deplete P.tricornutum exudate (axenic), and exometabolites significantly consumed only uder Fe-replete or deplete
    
    exudate_v_consumed <- read.csv("Exudate_vs_consumed_exometabolites_significant_for_chemical_comparisons.csv")
    
    #Plot - Ave mz
    p_mz <- exudate_v_consumed %>%
      ggplot(aes(x = exudate_or_consumed, y = Average.Mz)) +
      geom_violin(aes(fill = exudate_or_consumed), trim = F) +
      stat_summary(fun.y=mean, geom="crossbar", width = 0.5) +
      scale_fill_manual(values = c("Fe_replete_exudate" = "#ac5526","consumed_FeReplete" = "#ea9c83", "Fe_deplete_exudate" = "#7cd3f7", "consumed_FeDeplete" = '#b8e3ec')) +
      scale_x_discrete(limits = c( "Fe_replete_exudate", "consumed_FeReplete", "Fe_deplete_exudate", "consumed_FeDeplete")) +
      theme_Publication() +
      theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank())
      
    #Plot - AveRT
    p_rt <-exudate_v_consumed %>%
      ggplot(aes(x = exudate_or_consumed, y = Average.Rt.min.)) +
      geom_violin(aes(fill = exudate_or_consumed), trim = F) +
      stat_summary(fun.y=mean, geom="crossbar", width = 0.3) +
      scale_fill_manual(values = c("Fe_replete_exudate" = "#ac5526","consumed_FeReplete" = "#ea9c83", "Fe_deplete_exudate" = "#7cd3f7", "consumed_FeDeplete" = '#b8e3ec')) +
      scale_x_discrete(limits = c( "Fe_replete_exudate", "consumed_FeReplete", "Fe_deplete_exudate", "consumed_FeDeplete")) +
      theme_Publication() +
      theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank())
    
    #Plot - NOSC
    p_nosc <- exudate_v_consumed %>%
      ggplot(aes(x = exudate_or_consumed, y = NOSC)) +
      geom_violin(aes(fill = exudate_or_consumed), trim = F) +
      stat_summary(fun.y=mean, geom="crossbar", width = 0.4) +
      scale_fill_manual(values = c("Fe_replete_exudate" = "#ac5526","consumed_FeReplete" = "#ea9c83", "Fe_deplete_exudate" = "#7cd3f7", "consumed_FeDeplete" = '#b8e3ec')) +
      scale_x_discrete(limits = c( "Fe_replete_exudate", "consumed_FeReplete", "Fe_deplete_exudate", "consumed_FeDeplete")) +
      theme_Publication() +
      theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank())
    
    #Plot - DBE
    p_dbe <- exudate_v_consumed %>%
      ggplot(aes(x = exudate_or_consumed, y = DBE)) +
      geom_violin(aes(fill = exudate_or_consumed), trim = F) +
      stat_summary(fun.y=mean, geom="crossbar", width = 0.4) +
      scale_fill_manual(values = c("Fe_replete_exudate" = "#ac5526","consumed_FeReplete" = "#ea9c83", "Fe_deplete_exudate" = "#7cd3f7", "consumed_FeDeplete" = '#b8e3ec')) +
      scale_x_discrete(limits = c( "Fe_replete_exudate", "consumed_FeReplete", "Fe_deplete_exudate", "consumed_FeDeplete")) +
      theme_Publication() +
      theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank())
    
    #Plot - O:C
    p_oc <- exudate_v_consumed %>%
      ggplot(aes(x = exudate_or_consumed, y = O.C)) +
      geom_violin(aes(fill = exudate_or_consumed), trim = F) +
      stat_summary(fun.y=mean, geom="crossbar", width = 0.4) +
      scale_fill_manual(values = c("Fe_replete_exudate" = "#ac5526","consumed_FeReplete" = "#ea9c83", "Fe_deplete_exudate" = "#7cd3f7", "consumed_FeDeplete" = '#b8e3ec')) +
      scale_x_discrete(limits = c( "Fe_replete_exudate", "consumed_FeReplete", "Fe_deplete_exudate", "consumed_FeDeplete")) +
      theme_Publication() +
      theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank())
    

    #Plot - N:C
   p_nc <- exudate_v_consumed %>%
      filter(N >0) %>%
      ggplot(aes(x = exudate_or_consumed, y = N.C)) +
      geom_violin(aes(fill = exudate_or_consumed), trim = F) +
      stat_summary(fun.y=mean, geom="crossbar", width = 0.3) +
      scale_fill_manual(values = c("Fe_replete_exudate" = "#ac5526","consumed_FeReplete" = "#ea9c83", "Fe_deplete_exudate" = "#7cd3f7", "consumed_FeDeplete" = '#b8e3ec')) +
      scale_x_discrete(limits = c( "Fe_replete_exudate", "consumed_FeReplete", "Fe_deplete_exudate", "consumed_FeDeplete")) +
      theme_Publication() +
      theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank())

  ###plot all together
   plot_grid(p_mz, p_rt, p_nosc, p_dbe, p_oc, p_nc,align = "hv")
   
       
  ###Supplementary Figure S4: K-means patterns across all exometabolites 
       #Supp Figure S4A
       set.seed(19950109)
       bray_ax <- vegdist(t(feature_int_max[c(19, 22:27, 32:36)]), method="bray") #select columns
       nmds_ax <- metaMDS(bray_ax) #Run 20 stress 0.023
       
       nmds_ax_sample_scores <- scores(nmds_ax) %>%
         as_tibble(rownames = "sample") %>%
         inner_join(metadata, by = "sample")
       
       nmds_ax_sample_scores %>%
         ggplot(aes(x = NMDS1, y = NMDS2)) +
         geom_point(aes(col = iron, shape = timepoint), size = 5) +
         scale_color_manual(values = c("2Fe" = "#DE8A26", "0.01Fe" = "#6DCCDD")) +
         theme_Publication() +
         theme(legend.position = "right", legend.direction = "vertical",  panel.border = element_rect(colour = "black")) 
       
       #Supp Figure S4B (made above under Figure 4 code)
       
       #Supp Figure SC stacked barplot of stiochiometric composition by kmeans group
       kmeans_dat$count <- 1 #add count column for each feature
       
       kmeans_dat %>%
         filter(!Stoichiometric.Classification == "Undetected") %>%
         ggplot(aes( x= reorder(kmeans_group_arranged, as.numeric(as.character(kmeans_group_arranged))), y = count)) +
         geom_bar(aes(fill = Stoichiometric.Classification_withSPep), stat = "identity", position = "fill") +
         scale_fill_manual(values = c('Undetected'=	'darkslategray', 'Peptide'=	'#fdbf6f', 'not_significant'	='cornsilk4','Organosulfur'=	'#f6999a', 'Unclassified'=	'#f1e479', 'Phytochemical'=	'#cab3d6', 'Lipid'=	'#b4d88b','Carbohydrate'=	'#a6cee2', 'A-Sugar'	='#1679b4')
         ) +
         theme_Publication()
       
       
       #Supp Figure S4D
       
       kmeans_dat_new %>%
         filter(consumed_produced_sig == "consumed_both" | consumed_produced_sig == "consumed_FeDeplete" |consumed_produced_sig == "consumed_FeReplete" | consumed_produced_sig == "produced_both" |   consumed_produced_sig == "produced_FeDeplete" |  consumed_produced_sig == "produced_FeReplete" ) %>%
         filter(!Stoichiometric.Classification == "Undetected") %>%
         ggplot(aes(y=count, x = consumed_produced_sig)) +
         geom_bar(aes(fill = Stoichiometric.Classification_withSPep), stat = "identity", position = "fill")  +
         scale_fill_manual(values = c('Undetected'=	'darkslategray', 'Peptide'=	'#fdbf6f', 'not_significant'	='cornsilk4','Organosulfur'=	'#f6999a', 'Unclassified'=	'#f1e479', 'Phytochemical'=	'#cab3d6', 'Lipid'=	'#b4d88b','Carbohydrate'=	'#a6cee2', 'A-Sugar'	='#1679b4')
         ) +
         xlim(values = c("consumed_both", "consumed_FeReplete", "consumed_FeDeplete", "produced_both", "produced_FeReplete", "produced_FeDeplete")) +
         theme_Publication() +
         theme(legend.position = "right", legend.direction = "vertical", axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
       
  ##Supplementary Figure S5: Day 5 DOC data and Ctotal were plotted and statistically evaluated using GraphPad Prism 
       
  ###Supplementary Figure S6 - NMDS
       #######Create NMDS######
       library(vegan)
       ###transpose original matrix where samples are rows, ASV are columns
       ASV_table_t <- t(ASV_table[c(1:13,15:21)]) #omit blank
       
       set.seed(19950109)
       braycurtis_distances_rare <- avgdist(ASV_table_t, dmethod = "bray", sample = 1000) #avgdist rareifies
       
       nmds <- metaMDS(braycurtis_distances_rare) #Run 20 stress 0.003477923 
       
       nmds_sample_scores <- scores(nmds) %>%
         as_tibble(rownames = "sample_name")
       nmds_sample_scores <- merge(nmds_sample_scores, metadata, by = "sample_name")
       
       ####NMDS Plot with Metadata## - Supplementary FIgure 
       stressplot(nmds)
       
       nmds_sample_scores  %>%
         filter(!iron_uM == "0_acclimated") %>%
         filter(!iron_uM == "0_Fe") %>%
         ggplot(aes(x = NMDS1, y = NMDS2)) +
         geom_point(aes(col = iron_uM, shape = time), size = 5, alpha = 0.8) +
         scale_color_manual(values = c("0.01_Fe" = "#144B85", "0_Fe" = "#08243D", "2_Fe" = "#E08A00" )) +
         ggtitle("NMDS of microbiome beta-diversity") +
         # theme_Publication() +
         theme(legend.position = "right", legend.direction = "vertical",  panel.border = element_rect(colour = "black"))
   
  ##Supplementary Figure S7 - Orthogroup phylogeny of MAGs - Tree made and annotated using iTOL         
  ##Supplementary Figure S8 - Other genes of interest in Low Fe MAGS
       final_master_annotations_Sums %>%
         filter(Major.category == "Complex C-usage (CAZy)" | Major.category == "Fe Cycling (FeGenie)" |Major.category == "Secondary metabolite biosynthesis (antiSMASH)" | Major.category == "Sulfur metabolism" ) %>%
         filter(ancombc_res == "lowFe" | ancombc_res == "no change/notsig") %>%
         filter(!x.axis == "Starch") %>%
         filter(count > 0) %>%
         ggplot(aes(x=x.axis, y = bin_classification.x)) +
         geom_tile(aes(fill = log(count,10)), col = "black") +
         facet_grid(cols=vars(Sub.category),  scales = "free", space = "free") +
         theme_bw() + 
         theme(axis.text.y = element_text(size = 5), axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 6)) +
         #scale_fill_gradient(low = "#bfd3e6", high = "#810f7c") +
         scale_y_discrete(limits = c('CONCOCT_MAGS_bin.057 - s__HXMU1420-13 sp017640605',
                                     'CONCOCT_MAGS_bin.024 - g__DT-110',
                                     'CONCOCT_MAGS_bin.014 - s__EhC02 sp024304985',
                                     'CONCOCT_MAGS_bin.021 - g__Rhodobaculum',
                                     'MaxBin_MAGs_Bin.004 - s__Roseitalea stylonematis',
                                     'CONCOCT_MAGS_bin.030 - s__Roseibium sp001890945',
                                     'MetaBAT_MAGs_bin.030 - s__Roseibium aggregatum_A',
                                     'CONCOCT_MAGS_bin.033 - g__Roseovarius',
                                     'MetaBAT_MAGs_bin.049 - s__Roseovarius sp024742835',
                                     'CONCOCT_MAGS_bin.027 - s__Alcanivorax xenomutans',
                                     'CONCOCT_MAGS_bin.045 - g__Thalassobaculum',
                                     'CONCOCT_MAGS_bin.053 - g__SHAN690')) 
       
 ##Supplementary Figure S9: Roseibium C24 experiment
  #Supp Figure S9 A and B were made and statistically evaluated using GraphPad Prism
  
  #Sup Figure S9C and D: Fe cycling genes in Roseibium C24
      C24_fe <- read.csv("24C_Fecycling_genes.csv") 
       
      C24_fe %>%
        ggplot(aes(x=count, y = reorder(category, count))) +
        geom_bar(stat = "identity") +
        facet_wrap(~tool, scales = "free")

   