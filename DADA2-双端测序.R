# 需要显示版本信息
library(dada2) 

# 返回测序正向文件完整文件名
fnFs <- sort(list.files(pattern="_R1.fastq.gz", full.names = TRUE))
# 返回测序反向文件完整文件名
fnRs <- sort(list.files(pattern="_R2.fastq.gz", full.names = TRUE))

# 查看序列质量
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
plotQualityProfile(fnFs[1:4])
plotQualityProfile(fnRs[1:4])
filtFs <- file.path("filtered", paste0(sample.names, "_R1.fastq.gz"))
filtRs <- file.path("filtered", paste0(sample.names, "_R2.fastq.gz"))
# 过滤文件输出，输出和参数，统计结果保存于Out
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(290,200),
                     maxN=0, maxEE=c(2,2), truncQ=3, rm.phix=TRUE,
                     compress=TRUE, multithread=T)
head(out)
class(out)
dim(out)
plotQualityProfile(filtFs[1:4])
plotQualityProfile(filtRs[1:4])

#错误率
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)
#去除重复序列
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
dadaFs <- dada(derepFs, err=errF, multithread=TRUE, pool='pseudo')
dadaRs <- dada(derepRs, err=errR, multithread=TRUE, pool='pseudo')
dadaFs[[1]]
#序列拼接
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])

##生成ASV表
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
# 查看序列长度分布
# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))

#去除嵌合体
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)

###统计上述分析步骤
# 求和函数
getN <- function(x) sum(getUniques(x))
# 合并各样本分步数据量
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
# 修改列名
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
# 行名修改为样本名
rownames(track) <- sample.names
# 统计结果预览
head(track)

###序列物种注释
taxa <- assignTaxonomy(seqtab.nochim, paste0("/Volumes/My Passport for Mac/16s数据库/silva_nr99_v138.1_train_set.fa.gz"), multithread=TRUE,tryRC=TRUE)
taxa <- addSpecies(taxa, paste0("/Volumes/My Passport for Mac/16s数据库/silva_species_assignment_v138.1.fa.gz"))
# 另存物种注释变量，去除序列名，只显示物种信息
# Removing sequence rownames for display only
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)

###相关文件保存
seqtable.taxa.plus <- cbind('#seq'=rownames(taxa), t(seqtab.nochim), taxa)
# ASV表格导出
write.table(seqtab.nochim,"dada2_counts.txt", sep="\t", quote=F, row.names = T)
# 带注释文件的ASV表格导出
write.table(seqtable.taxa.plus,"dada2_counts.taxon.species.txt", sep="\t", quote=F, row.names = F)
# track文件保存
write.table(track,"dada2_track.txt", sep="\t", quote=F, row.names = F)

