# S3
## S3.1

```shell
#workplace:/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/chr_enrichment/

cp "/home/xxzhang/Resource/Reference/Genome/homo_sapiens/T2T/hs1.genome" ./
awk 'BEGIN{OFS="\t"}{print $1,0,$2}' hs1.genome > hs1.genome.bed
bedtools intersect -a hs1.genome.bed -b "/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/clade_family_bp/non-Primates_L1.bed" -c > chr_counts_non-Primates.bed
bedtools intersect -a hs1.genome.bed -b "/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/clade_family_bp/Primates_L1.bed" -c > chr_counts_Primates.bed
bedtools intersect -a hs1.genome.bed -b "/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/clade_family_bp/Catarrhini_L1.bed" -c > chr_counts_Catarrhini.bed
bedtools intersect -a hs1.genome.bed -b "/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/clade_family_bp/Simiiformes_L1.bed" -c >chr_counts_Simiiformes.bed
bedtools intersect -a hs1.genome.bed -b "/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/clade_family_bp/Hominoidea_L1.bed" -c >chr_counts_Hominoidea.bed
```


## S3.2

```r
#file:http://localhost:8888/notebooks/chr_enrichment_hs1.ipynb

library(dplyr)
# 设置目录
base_dir <- "/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/chr_enrichment/"

# 获取所有以 chr_count 开头的文件
files <- list.files(
  path = base_dir,
  pattern = "^chr_count",
  full.names = TRUE
)

# 批量处理
lapply(files, function(file) {

  # 读取数据
  chr_data <- read.table(
    file,
    header = FALSE,
    sep = "\t",
    col.names = c("chr", "start", "end", "observed")
  )

  # 计算染色体富集
  chr_result <- chr_data %>%
    mutate(
      observed = as.numeric(observed),
      start = as.numeric(start),
      end = as.numeric(end),
      chr_length = end - start
    ) %>%
    mutate(
      genome_fraction = chr_length / sum(chr_length, na.rm = TRUE),
      expected = sum(observed, na.rm = TRUE) * genome_fraction,
      density_per_Mb = observed / chr_length * 1e6,
      enrichment = observed / expected
    )

  # 生成输出文件名
  output_file <- file.path(
    base_dir,
    sub("^chr_count", "chr_enrich", basename(file))
  )

  # 输出结果
  write.table(
    chr_result,
    output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("Finished:", basename(file), "\n")
})

cat("All files processed!\n")

```

## S3.3

```r
setwd("/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/chr_enrichment/")

dat1<-read.table("chr_enrichs_non-Primates_L1.tsv",header=T)[,c(1,9)]
dat2<-read.table("chr_enrichs_Primates_L1.tsv",header=T)[,c(1,9)]
dat3<-read.table("chr_enrichs_Simiiformes_L1.tsv",header=T)[,c(1,9)]
dat4<-read.table("chr_enrichs_Catarrhini_L1.tsv",header=T)[,c(1,9)]
dat5<-read.table("chr_enrichs_Hominoidea_L1.tsv",header=T)[,c(1,9)]

dat12<-merge(dat1,dat2,by="chr")
dat123<-merge(dat12,dat3,by="chr")
dat1234<-merge(dat123,dat4,by="chr")
dat12345<-merge(dat1234,dat5,by="chr")

colnames(dat12345)<-c("chr","non-Primates","Primates","Simiiformes","Catarrhini","Hominoidea")
head(dat12345)

library(tidyr)
dat_long <- gather(dat12345, key = "stage", value = "observed_expected",
                    -`chr`)

dat_long$chr<-factor(dat_long$chr,levels=c("chr1","chr2","chr3","chr4","chr5","chr6","chr7",
                                           "chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15",
                                           "chr16","chr17","chr18","chr19","chr20","chr21","chr22","chrX","chrY","chrM"))

dat_long$stage<-factor(dat_long$stage,levels=c("non-Primates",
    "Primates",
    "Simiiformes",
    "Catarrhini",
    "Hominoidea"))

options(repr.plot.width =12 , repr.plot.height = 4)
library(ggplot2)
p1<-ggplot(dat_long, aes(x = chr, y = observed_expected, fill = stage)) +
  geom_col(position = "dodge") +
scale_fill_manual(values = c(
    "non-Primates" = "#812e29",
    "Primates" = "#549357",
    "Simiiformes" = "#e7d968",
    "Catarrhini" = "#8b6a93",
    "Hominoidea" = "#92cbe1"
)) +
 geom_hline(aes(yintercept=1),, colour="#990000", linetype="dashed")+
  #scale_fill_viridis_d() +
  theme_bw(base_size = 14) +
  labs(x = "Chromosome", y = "Observed/expected") #+
  #theme_classic()

pdf("hs1_L1.chr.enrich.pdf",width =15 ,height =4 )
p1
dev.off()

```

## S3.4,11-29修改放主图
```r
library(ggplot2)
library(dplyr)

setwd("/home/xxzhang/Resource/Reference/GTF/TE_gtf/T2T/chr_enrichment/")

# 1. Define orders

age_levels <- c(
  "non-Primates",
  "Primates",
  "Simiiformes",
  "Catarrhini",
  "Hominoidea"
)

family_order <- c("L1",  "ERV1","Alu", "ERVK", "SVA")

chr_levels <- c(
  paste0("chr", 1:22),
  "chrX", "chrY"
)

# 2. Read all files

files <- list.files(
  pattern = "^chr_enrichs_.*\\.bed$",
  full.names = TRUE
)

read_one <- function(f) {

  stem <- sub("\\.bed$", "", basename(f))
  stem <- sub("^chr_enrichs_", "", stem)

  age_match <- age_levels[
    vapply(age_levels, function(a) {
      startsWith(stem, paste0(a, "_"))
    }, logical(1))
  ]

  if (length(age_match) != 1) {
    stop(paste("Cannot identify age:", f))
  }

  age <- age_match[1]

  family <- sub(
    paste0("^", age, "_"),
    "",
    stem
  )

  dat <- read.delim(f, header = TRUE, check.names = FALSE)

  data.frame(
    chr = as.character(dat[[1]]),
    OE = as.numeric(dat[[9]]),
    age = age,
    family = family
  )
}

dat_all <- bind_rows(lapply(files, read_one))

# 3. Filter chromosomes and calculate log2(O/E)

dat_all <- dat_all %>%
  filter(chr %in% chr_levels)

if (any(dat_all$OE <= 0, na.rm = TRUE)) {
  stop("OE contains zero or negative values; handle these before log2 transformation.")
}

dat_all$log2_OE <- log2(dat_all$OE)

# 4. Define row order: Family first, then evolutionary age

families <- c(
  intersect(family_order, unique(dat_all$family)),
  setdiff(unique(dat_all$family), family_order)
)

row_order <- unlist(lapply(families, function(fam) {

  ages <- age_levels[
    age_levels %in% unique(dat_all$age[dat_all$family == fam])
  ]

  paste(fam, ages, sep = " | ")
}))

dat_all$row_id <- paste(
  dat_all$family,
  dat_all$age,
  sep = " | "
)

# Reverse levels so the first family appears at the top
dat_all$row_id <- factor(
  dat_all$row_id,
  levels = rev(row_order)
)

dat_all$chr <- factor(
  dat_all$chr,
  levels = chr_levels
)

# 5. Calculate boundaries between families

row_meta <- dat_all %>%
  distinct(family, age)

n_per_family <- vapply(
  families,
  function(fam) sum(row_meta$family == fam),
  integer(1)
)

sep_y <- if (length(n_per_family) > 1) {
  length(row_order) -
    cumsum(n_per_family)[-length(n_per_family)] + 0.5
} else {
  numeric(0)
}

# 6. Heatmap

lim <- max(abs(dat_all$log2_OE), na.rm = TRUE)

if (!is.finite(lim) || lim == 0) lim <- 1

p <- ggplot(
  dat_all,
  aes(x = chr, y = row_id, fill = log2_OE)
) +

  geom_tile(
    color = "white",
    linewidth = 0.25
  ) +

scale_fill_gradient2(
  low = "#542788",     # 深紫色
  mid = "white",     # 暖米白
  high = "#B35806",    # 深橙色
  midpoint = 0,
  limits = c(-2, 2),
  oob = scales::squish,
  name = expression(log[2](O/E))
) +

  scale_y_discrete(
    labels = function(x) gsub(" \\| ", "  ·  ", x)
  ) +

  labs(
    x = "Chromosome",
    y = NULL
  ) +

  theme_bw(base_size = 12) +

  theme(
    panel.grid = element_blank(),

    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      color = "black"
    ),

    axis.text.y = element_text(
      color = "black",
      size = 9
    ),

    axis.title.x = element_text(face = "bold"),

    legend.title = element_text(face = "bold"),

    panel.border = element_rect(
      color = "grey70",
      linewidth = 0.4
    )
  )

# Add separators between families

if (length(sep_y) > 0) {
  p <- p + geom_hline(
    yintercept = sep_y,
    color = "grey35",
    linewidth = 0.5
  )
}

p

ggsave(
  "All_TE_chr_enrichment_heatmap_2.pdf",
  p,
  width = 6,
  height = max(5, 0.28 * length(row_order) + 1),
  limitsize = FALSE
)

```


