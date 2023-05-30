# DAESC: Tutorial of Analysis Pipeline

DAESC is an R package for differential allele-specific expression (ASE) analysis using multiple single-cell RNA-seq samples. It can perform differential ASE analysis with respect to any conditions represented by the design matrix, regardless of whether the comparison is between cell-types within an individual or across individuals, and regardless of whether the condition of interest is continuous or discrete.

We provide a step-by-step tutorial from raw data to statistical analysis using DAESC. This tutorial is for allele-specific expression counts at the SNP level. For the analysis of gene-level ASE, refer to the Methods section of the preprint.

### Step 0. Bioinformatics pipeline

For the bioinformatics pipeline for read alignment, variant calling, ASEReadCounter, etc, see the [scripts](https://github.com/gqi/DAESC/tree/main/bioinformatics_pipeline) for analysis of the type 2 diabetes dataset.

### Step 1. Extract basic information

The data can be downloaded from [Zenodo](https://zenodo.org/record/3625024#.YnJ-ivPMKi4). Each file of the original data includes single-cell ASE counts from one individual. For cross-subject analyses, we need to combine data across individuals. The goal is to generate two matrices (number of SNPs * number of cells) for alternative allele count and total allele-specific read count, respectively.

The first step is to extract basic information, including:

* List of SNPs for ASE counts across all subjects （`names(depth.all)`)
* Read depth of each SNP (`depth.all`)
* List of cells across all subjects (`cellinfo`)

```{r, eval=FALSE}
library(dplyr)
library(rtracklayer)
filevec <- list.files("../ase_aggregated_by_donor_open_access_lines/", pattern="ase.lowthresh.totalcount.tsv")
# List of all donors
donorvec <- gsub(".ase.lowthresh.totalcount.tsv","",filevec) 

depth.all <- vector(length=0)
cellinfo <- data.frame()
for (donor in donorvec){
    print(donor)
    # Total allele-specific read count
    ttl <- data.table::fread(paste0("../ase_aggregated_by_donor_open_access_lines/",donor,".ase.lowthresh.totalcount.tsv")) %>% as.matrix(rownames=1)
    # Alternative allele read count
    alt <- data.table::fread(paste0("../ase_aggregated_by_donor_open_access_lines/",donor,".ase.lowthresh.altcount.tsv")) %>% as.matrix(rownames=1)
    
    depth <- ttlsum.pb <- rowSums(ttl, na.rm=TRUE)
    altsum.pb <- rowSums(alt, na.rm=TRUE)
    
    commonsnps <- intersect(names(depth.all),names(depth))
    depth.all[commonsnps] <- depth.all[commonsnps] + depth[commonsnps]
    depth.all <- c(depth.all, depth[!(names(depth)%in%commonsnps)])
    
    cellinfo <- rbind(cellinfo, data.frame(cell=colnames(ttl), donor_id=donor, stringsAsFactors = FALSE))
    rm(ttl,alt); gc()
}
save(depth.all, donorvec, cellinfo, file="depth_cellinfo.rda")
```

### Step 2. Data filtering and aggregation

We map the exonic SNPs to their corresponding genes using GENCODE annotations for GRCh37 (https://www.gencodegenes.org/human/release_43lift37.html, basic gene annotation). 

First define the mapping function `var2gene`.

```{r, eval=FALSE}
var2gene <- function(vars, varinfo=NULL, sep="-", exon){
    
    exon <- exon %>% filter(feature=="exon")
    
    if (is.null(varinfo) & !is.null(vars)){
        if (sum(grepl(sep,vars))==0) stop("Separating character does not match the variant names.")
        
        temp <- strsplit(vars, split=sep)
        varinfo <- data.frame(chr=as.integer(sapply(temp, function(x) x[1])),
                              bp=as.integer(sapply(temp, function(x) x[2])),
                              ref=sapply(temp, function(x) x[3]),
                              alt=sapply(temp, function(x) x[4]), 
                              stringsAsFactors = FALSE) %>%
            mutate(snp=paste(chr,bp,ref,alt,sep="_"))
    }
    
    gr <- makeGRangesFromDataFrame(varinfo, ignore.strand = TRUE, 
                                   seqnames.field="chr", 
                                   start.field="bp", end.field="bp")

    # Split with gene_id. One gene_name can correspond to multiple gene_id's. 
    gr.exon <- makeGRangesListFromDataFrame(exon %>% filter(feature=="exon"),
                                            split.field="gene_id", ignore.strand = TRUE, 
                                            seqnames.field="seqname", 
                                            start.field="start", end.field="end")
    ov <- findOverlaps(gr, gr.exon, select="first")
    
    varinfo$gene_id <- names(gr.exon)[ov]
    varinfo$gene_name <- exon$gene_name[match(varinfo$gene_id,exon$gene_id)]
    
    return(varinfo)
}
```

Map exonic SNPs to genes.

```{r, eval=FALSE}
# Gene annotation
load("../exon_annotation_gencode_v19.rda")
varinfo <- var2gene(vars=names(depth.all), varinfo=NULL, sep="_", exon=exon)
varinfo <- varinfo %>% filter(!is.na(gene_id))  
```


We filter out the SNPs located in regions with 75-mer mappability <1. These SNPs are cross-mappable with other regions and could lead to false positives in ASE detection. The mappability file `wgEncodeCrgMapabilityAlign75mer.bigWig` was downloaded from https://genome.ucsc.edu/cgi-bin/hgFileUi?db=hg19&g=wgEncodeMapability.

```{r, eval=FALSE}
# Mappability
mappabl <- import("../../annotations/wgEncodeCrgMapabilityAlign75mer.bigWig")
mappabl <- mappabl[mappabl$score==1,]

# Then find top SNP for each gene


gr <- makeGRangesFromDataFrame(varinfo%>%mutate(chr=paste0("chr",chr)), ignore.strand = TRUE, 
                               seqnames.field="chr", 
                               start.field="bp", end.field="bp")

# Only keep SNPs whose mappability is 1
varinfo$region_map1 <- findOverlaps(gr, mappabl, select="first")
varinfo <- varinfo %>% filter(!is.na(region_map1)) %>%
    mutate(depth=depth.all[snp]) %>%
    arrange(chr,bp)
```

For each gene, use the SNP with the highest read depth to repsent the ASE of the gene.

```{r, eval=FALSE}
topvar <- varinfo %>% group_by(gene_id,gene_name) %>%
    summarize(topsnp=snp[which.max(depth)], .groups="drop") %>%
    inner_join(varinfo%>%select(chr,bp,ref,alt,depth,snp), by=c("topsnp"="snp"))

save(topvar, file="topvar.rda")
rm(exon,mappabl); gc()
```

Remove SNPs with extreme monoallelic expression (alt/total<0.02 or >0.98) - these SNPs have potential genotyping error. Aggregate allele-specific read counts across individuals into a single matrix.

```{r, eval=FALSE}
# Read and fill ASE data
altsnp <- ttlsnp <- matrix(NA, nrow=nrow(topvar), ncol=nrow(cellinfo),
                 dimnames=list(topvar$topsnp,cellinfo$cell))

for (i in 1:length(donorvec)){
    print(i)
    donor <- donorvec[i]
    
    ttl <- data.table::fread(paste0("../ase_aggregated_by_donor_open_access_lines/",
                        donor, ".ase.lowthresh.totalcount.tsv")) %>%
        filter(V1%in%topvar$topsnp) %>% as.matrix(rownames=1)
    alt <- data.table::fread(paste0("../ase_aggregated_by_donor_open_access_lines/",
                        donor, ".ase.lowthresh.altcount.tsv")) %>%
        filter(V1%in%topvar$topsnp) %>% as.matrix(rownames=1)
    
    ttlsum.pb <- rowSums(ttl,na.rm=T) 
    ttl <- ttl[ttlsum.pb>0,]
    alt <- alt[ttlsum.pb>0,]
    
    # Remove SNPs with potential extreme monoallelic expression (alt/ttl<0.02 or >0.98) - potential genotyping error
    allelefrac.pb <- rowSums(alt,na.rm=T)/rowSums(ttl,na.rm=T)
    ttl <- ttl[allelefrac.pb>0.02 & allelefrac.pb<0.98,]
    alt <- alt[allelefrac.pb>0.02 & allelefrac.pb<0.98,]
    
    # Add to the aggregated count matrix
    common.snps <- intersect(rownames(ttlsnp),intersect(rownames(alt),rownames(ttl)))
    altsnp[common.snps,colnames(alt)] <- alt[common.snps,]
    ttlsnp[common.snps,colnames(alt)] <- ttl[common.snps,]

    rm(ttl,alt,common.snps,donor)
}
```

Retain only SNPs with non-zero total count in >20% cells.

```{r, eval=FALSE}
# AS counts need to be present in >20% cells
ind <- rowSums(ttlsnp>0,na.rm=T)/ncol(ttlsnp)>0.2
altsnp <- altsnp[ind,]
ttlsnp <- ttlsnp[ind,]
topvar <- topvar[ind,]
```

Load cell covariates and save processed data to `snpAE.rda`

```{r, eval=FALSE}
covar <- data.table::fread("../cell_covariates.txt")
cellinfo$x <- covar$pseudo[match(cellinfo$cell,covar$cell_name)]
cellinfo <- cellinfo %>% filter(!is.na(x))
altsnp <- altsnp[,cellinfo$cell]
ttlsnp <- ttlsnp[,cellinfo$cell]

library(Matrix)
altsnp[is.na(altsnp)] <- 0
ttlsnp[is.na(ttlsnp)] <- 0
altsnp <- Matrix(altsnp, sparse=TRUE)
ttlsnp <- Matrix(ttlsnp, sparse=TRUE)

save(altsnp, ttlsnp, topvar, cellinfo, file="snpAE.rda")
```

### Step 3. Differential ASE analysis using DAESC

We run the first 10 SNPs as an example. Differential ASE effect size (`beta`) and p-values are saved in `res`.

```{r, eval=FALSE}
library(DAESC)
nsnps <- 10
res <- matrix(NA, nrow=nsnps, ncol=4, dimnames=list(rownames(ttlsnp)[1:nsnps],c("beta_bb","pval_bb","beta_mix","pval_mix")))
system.time({
for (i in 1:nsnps){
    df <- data.frame(y=altsnp[i,], n=ttlsnp[i,], subj=cellinfo$donor, x=cellinfo$x) %>% filter(n>0) 
    
     # DAESC-BB analysis
    res.bb <- daesc_bb(y=df$y, n=df$n, subj=df$subj, x=cbind(1,df$x), 
                       xnull=matrix(1,nrow=nrow(df),ncol=1), niter=200, 
                       niter_laplace=2, num.nodes=3, optim.method="BFGS", converge_tol=1e-8)
    res[i,"beta_bb"] <- res.bb$b[2]
    res[i,"pval_bb"] <- res.bb$p.value

    # DAESC-Mix analysis
    res.mix <- daesc_mix(y=df$y, n=df$n, subj=df$subj, x=cbind(1,df$x), 
                         xnull=matrix(1,nrow=nrow(df),ncol=1), niter=200, 
                         niter_laplace=2, num.nodes=3, optim.method="BFGS", converge_tol=1e-8)
    res[i,"beta_mix"] <- res.mix$b[2]
    res[i,"pval_mix"] <- res.mix$p.value
}
})
```

The running time is around 15min on MacBook Air with Apple M2 Chip. Here we show the pre-saved results.

```{r}
load("../data/Cuomo_ASE/DAESC_tutorial/res.rda")
round(res, 4)
```

<img width="462" alt="Screen Shot 2023-05-29 at 9 28 38 PM" src="https://github.com/gqi/DAESC/assets/15619991/9126be1e-759c-4469-aae8-f9f43ea61031">

Volcano plot

```{r}
library(ggplot2)
ggplot(data.frame(res), aes(x=beta_mix, y=-log10(pval_mix))) +
    geom_point() +
    geom_vline(xintercept=0, color="red", linetype="dotted") +
    labs(x="beta", y="-log10(P)") +
    theme_classic()
```

<img width="701" alt="Screen Shot 2023-05-29 at 9 32 31 PM" src="https://github.com/gqi/DAESC/assets/15619991/21e4d024-c8ed-41b2-b532-f7271635dcf9">

