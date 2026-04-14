# 加载dada2包
library(dada2)

# 返回测序文件完整文件名（匹配所有.fastq.gz文件）
fnFs <- sort(list.files(pattern=".fastq.gz", full.names = TRUE))

# 查看序列质量
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
plotQualityProfile(fnFs[1:4])

# 过滤文件输出路径
filtFs <- file.path("filtered", paste0(sample.names, ".fastq.gz"))

# 过滤和修剪
out <- filterAndTrim(fnFs, filtFs, truncLen=250, maxN=0, maxEE=2, truncQ=3, rm.phix=TRUE, compress=TRUE, multithread=TRUE)
head(out)
class(out)
dim(out)
plotQualityProfile(filtFs[1:4])

# 错误率学习
errF <- learnErrors(filtFs, multithread=TRUE)
plotErrors(errF, nominalQ=TRUE)

# 去除重复序列
derepFs <- derepFastq(filtFs, verbose=TRUE)

# 去噪
dadaFs <- dada(derepFs, err=errF, multithread=TRUE, pool='pseudo')
dadaFs[[1]]

# 生成ASV表
seqtab <- makeSequenceTable(dadaFs)
dim(seqtab)

# 查看序列长度分布
table(nchar(getSequences(seqtab)))

# 去除嵌合体
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)

### 统计分析步骤
# 求和函数
getN <- function(x) sum(getUniques(x))

# 合并样本数据量
track <- cbind(out, sapply(dadaFs, getN), rowSums(seqtab.nochim))

# 修改列名
colnames(track) <- c("input", "filtered", "denoised", "nonchim")

# 行名修改为样本名
rownames(track) <- sample.names

# 统计结果预览
head(track)

### 序列物种注释
taxa <- assignTaxonomy(seqtab.nochim, paste0("/Volumes/My Passport for Mac/16s数据库/silva_nr99_v138.1_train_set.fa.gz"), multithread=TRUE,tryRC=TRUE)
taxa <- addSpecies(taxa, paste0("/Volumes/My Passport for Mac/16s数据库/silva_species_assignment_v138.1.fa.gz"))
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)

### 相关文件保存
seqtable.taxa.plus <- cbind('#seq'=rownames(taxa), t(seqtab.nochim), taxa)

# ASV表格导出
write.table(seqtab.nochim, "dada2_counts.txt", sep="\t", quote=F, row.names = T)

# 带注释文件的ASV表格导出
write.table(seqtable.taxa.plus, "dada2_counts.taxon.species.txt", sep="\t", quote=F, row.names = F)

# track文件保存
write.table(track, "dada2_track.txt", sep="\t", quote=F, row.names = F)
