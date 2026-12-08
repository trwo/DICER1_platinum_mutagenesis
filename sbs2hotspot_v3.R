#sbs2hotspot_v3.R

library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicRanges)
#library(ensembldb)
library(GenomeInfoDb)
library(httr)
library(biomaRt)
library(ggplot2)
library(ggpubr)
library(optparse)
library(curl)

option_list = list(
  make_option(c("-g", "--gene"), type="character", default=NULL, help="Name of gene you are interested in studying", metavar="character"),
  make_option(c("-s", "--signature"), type="character", default=NULL, help="Signature you are interested in studying", metavar="character"),
  make_option(c("-f", "--signature_file"), type="character", default=NULL, help="Tab delimited text file containing the signature you want to study (format: first column labelled 'Type', containing the standard 96 trinucleotide contexts, e.g. A[C>A]A; the remaining columns comprise a per signature breakdown of each signature, as per the column header'", metavar="character"),
  make_option(c("-c", "--genome_context"), type="character", default=NULL, help="Total count of each trinucleotide context across the hg38 reference genome", metavar="character"),
  make_option(c("-m", "--cosmic_mutations"), type="character", default=NULL, help="Tab delimited text file of the COSMIC Mutant Census", metavar="character")
)

opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)

gene = opt$gene
sig = opt$signature
sig_file = opt$signature_file
genome_context = opt$genome_context
cosmic_mut_file = opt$cosmic_mutations

genome = BSgenome.Hsapiens.UCSC.hg38

#gene = "DICER1"
#sig = "SBS31"
#sig_file = "/lustre/scratch125/cellgen/behjati/to3/sig_gene_hotspot/COSMIC_v3.5_SBS_GRCh38.txt"
#genome_context = "/lustre/scratch125/cellgen/behjati/to3/sig_gene_hotspot/hg38_trinuc_contexts.txt"
#cosmic_mut_file = "/lustre/scratch125/cellgen/behjati/to3/sig_gene_hotspot/Cosmic_MutantCensus_v103_GRCh38.tsv"

#library(SigsPack)
#genome_contexts <- get_context_freq(BSgenome.Hsapiens.UCSC.hg38)
#genome_contexts = data.frame(genome_contexts)
#genome_contexts[,2] = row.names(genome_contexts)
#genome_contexts = genome_contexts[, c(2,1)]
#colnames(genome_contexts) = c("trinuc", "hg38_count")
#write.table(genome_contexts, "/lustre/scratch125/cellgen/behjati/to3/sig_gene_hotspot/hg38_trinuc_contexts.txt", sep = "\t", row.names = F, col.names = T, quote = F)

#read in COSMIC sigs
cosmic_sbs_sigs = read.table(sig_file, header = T, sep = "\t", stringsAsFactors = F)
cosmic_sbs_sigs$trinuc_context = paste0(substr(cosmic_sbs_sigs$Type, 1, 1), substr(cosmic_sbs_sigs$Type, 3, 3), substr(cosmic_sbs_sigs$Type, 7, 7))

#read in hg38 genome contexts
genome_contexts = read.table(genome_context, sep = '\t', header = T, stringsAsFactors = F)

#read in COSMIC mutations
cosmic_muts = read.table(cosmic_mut_file, header = T, sep = "\t", stringsAsFactors = F, fill = T)

#transcript to get exon coordinates from
cosmic_transcript = unique(sapply(strsplit(cosmic_muts[cosmic_muts$GENE_SYMBOL == gene,]$TRANSCRIPT_ACCESSION, "\\."), '[[', 1))

if(length(cosmic_transcript) != 1) stop("Multiple transcripts have been used to annotate mutations in this gene in COSMIC Mutation Census. Please provide a version of the file with a single transcript for the gene(s) of interest.")

#load biomaRt
ensembl = useMart("ensembl")
ensembl = useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl")
getAtt <- c('chromosome_name', 'start_position', 'end_position',
            'strand','exon_chrom_start','exon_chrom_end', 'rank', 'ensembl_transcript_id', 'ensembl_transcript_id_version')

#find exon coordinates
elocs <- getBM(attributes=c(getAtt),filters=c("hgnc_symbol","with_ccds"), value=list(gene,TRUE),mart=ensembl)

elocs_cosmic_transcript = elocs[elocs$ensembl_transcript_id == cosmic_transcript,]
elocs_cosmic_transcript_ordered = elocs_cosmic_transcript[order(elocs_cosmic_transcript$rank),]

#to cover essential splice sites and their trinuc context
elocs_cosmic_transcript_ordered$exon_chrom_start_minus_3bp = elocs_cosmic_transcript_ordered$exon_chrom_start - 3
elocs_cosmic_transcript_ordered$exon_chrom_end_plus_3bp = elocs_cosmic_transcript_ordered$exon_chrom_end + 3
elocs_cosmic_transcript_ordered$chromosome_name = paste0('chr', elocs_cosmic_transcript_ordered$chromosome_name)

grange_input = elocs_cosmic_transcript_ordered[, c(1, 10, 11)]

exons_ext = makeGRangesFromDataFrame(grange_input,
                                     keep.extra.columns=FALSE,
                                     ignore.strand=T,
                                     seqinfo=BSgenome.Hsapiens.UCSC.hg38@seqinfo,
                                     seqnames.field=c("chromosome_name"),
                                     start.field="exon_chrom_start_minus_3bp",
                                     end.field=c("exon_chrom_end_plus_3bp"),
                                     starts.in.df.are.0based=FALSE)

seqs <- getSeq(genome, exons_ext)

#get trinucleotide context for every base in the coding regions of the gene
trinuc_contexts = c()
#i = 1
for(i in seq_along(seqs)){
  
  s <- seqs[[i]]
  
  starts <- seq(2, length(s) - 1)
  
  bases = unlist(lapply(starts, function(x){as.character(subseq(s, start = x, width = 1))}))
  trinucs <- unlist(lapply(starts, function(x){as.character(subseq(s, start = x-1, end = x+1))}))
  
  df = data.frame(
    chr = as.vector(seqnames(exons_ext[i])),
    genomic_coordinate = start(exons_ext[i]) + starts - 1,
    base = bases,
    trinucleotide_context = trinucs,
    #genomic_start = start(exons_ext[i]) + starts - 1,
    #genomic_end   = start(exons_ext[i]) + starts + 1 - 1,
    stringsAsFactors = FALSE
  )
  
  # Combine all exons
  trinuc_contexts <- rbind(trinuc_contexts, df)
  
}

#sanity check - looks good
#set.seed(42)
#trinuc_contexts[sample(nrow(trinuc_contexts), 10),]

#Annotating from the pyrimidine base 
ntcomp = c(T = 'A', G = 'C', C = 'G', A = 'T')
trinuc_contexts$base_py = trinuc_contexts$base
trinuc_contexts$trinucleotide_context_py = trinuc_contexts$trinucleotide_context

for(j in 1:nrow(trinuc_contexts)){
  
  if(trinuc_contexts$base_py[j] %in% c('A', 'G')){
    trinuc_contexts$base_py[j] = paste0(ntcomp[trinuc_contexts$base_py[j]])
    trinuc_contexts$trinucleotide_context_py[j] = paste(ntcomp[rev(strsplit(trinuc_contexts$trinucleotide_context[j],split="")[[1]])],collapse="")
  }
  
}

#consider each possible sub for each base pair 
trinuc_contexts$alt = NA
trinuc_contexts$alt_py = NA
trinuc_contexts1 = trinuc_contexts
trinuc_contexts2 = trinuc_contexts
trinuc_contexts3 = trinuc_contexts

trinuc_contexts1[trinuc_contexts1$base == "A",]$alt = "T"
trinuc_contexts1[trinuc_contexts1$base == "T",]$alt = "A"
trinuc_contexts1[trinuc_contexts1$base == "C",]$alt = "A"
trinuc_contexts1[trinuc_contexts1$base == "G",]$alt = "T"
trinuc_contexts2[trinuc_contexts2$base == "A",]$alt = "G"
trinuc_contexts2[trinuc_contexts2$base == "T",]$alt = "C"
trinuc_contexts2[trinuc_contexts2$base == "C",]$alt = "G"
trinuc_contexts2[trinuc_contexts2$base == "G",]$alt = "C"
trinuc_contexts3[trinuc_contexts3$base == "A",]$alt = "C"
trinuc_contexts3[trinuc_contexts3$base == "T",]$alt = "G"
trinuc_contexts3[trinuc_contexts3$base == "C",]$alt = "T"
trinuc_contexts3[trinuc_contexts3$base == "G",]$alt = "A"

trinuc_contexts1$alt_py = ifelse(trinuc_contexts1$base_py == "C", "A", "A")
trinuc_contexts2$alt_py = ifelse(trinuc_contexts2$base_py == "C", "G", "C")
trinuc_contexts3$alt_py = ifelse(trinuc_contexts3$base_py == "C", "T", "G")

trinuc_contexts_all = rbind(trinuc_contexts1, trinuc_contexts2, trinuc_contexts3)
trinuc_contexts_all = trinuc_contexts_all[order(trinuc_contexts_all$genomic_coordinate, trinuc_contexts_all$base_py, trinuc_contexts_all$alt_py),]
row.names(trinuc_contexts_all) = 1:nrow(trinuc_contexts_all)
trinuc_contexts_all$sbs_type = paste0(substr(trinuc_contexts_all$trinucleotide_context_py, 1, 1), "[", trinuc_contexts_all$base_py, ">", trinuc_contexts_all$alt_py, "]", substr(trinuc_contexts_all$trinucleotide_context_py, 3, 3))

#proportion of sbs signature which account for that specific sub in that context
trinuc_contexts_all$sbs_prop = NA
for(i in 1:nrow(trinuc_contexts_all)){
  
  trinuc_contexts_all$sbs_prop[i] = cosmic_sbs_sigs[cosmic_sbs_sigs$Type == trinuc_contexts_all$sbs_type[i], sig]
  
}

#probability that a mutation affecting that trinucleotide context affects any particular matching site
trinuc_contexts_all$genome_trinuc_context_prop = NA
for(i in 1:nrow(trinuc_contexts_all)){
  
  trinuc_contexts_all$genome_trinuc_context_prop[i] = 1 / genome_contexts[genome_contexts$trinuc == trinuc_contexts_all$trinucleotide_context_py[i], "hg38_count"]
  
}

#probability exact locus mutated when one sub induced by mutational process
trinuc_contexts_all$prob_sig_mut = trinuc_contexts_all$sbs_prop * trinuc_contexts_all$genome_trinuc_context_prop

cosmic_gene_muts = cosmic_muts[cosmic_muts$GENE_SYMBOL == gene & !is.na(cosmic_muts$GENE_SYMBOL),]

#cosmic_gene_muts[cosmic_gene_muts$GENOME_START == 95091305, ]
trinuc_contexts_all$cosmic_count = 0
trinuc_contexts_all$cosmic_cds = NA
trinuc_contexts_all$cosmic_aa = NA

#i = 13827
for(i in 1:nrow(trinuc_contexts_all)){
  
  trinuc_contexts_all$cosmic_count[i] = nrow(cosmic_gene_muts[!is.na(cosmic_gene_muts$GENOME_START) & cosmic_gene_muts$GENOME_START == trinuc_contexts_all$genomic_coordinate[i] & cosmic_gene_muts$GENOMIC_WT_ALLELE == trinuc_contexts_all$base[i] & cosmic_gene_muts$GENOMIC_MUT_ALLELE == trinuc_contexts_all$alt[i],])
  trinuc_contexts_all$cosmic_cds[i] = paste(unique(cosmic_gene_muts[!is.na(cosmic_gene_muts$GENOME_START) & cosmic_gene_muts$GENOME_START == trinuc_contexts_all$genomic_coordinate[i] & cosmic_gene_muts$GENOMIC_WT_ALLELE == trinuc_contexts_all$base[i] & cosmic_gene_muts$GENOMIC_MUT_ALLELE == trinuc_contexts_all$alt[i],]$MUTATION_CDS), collapse = ", ")
  trinuc_contexts_all$cosmic_aa[i] = paste(unique(cosmic_gene_muts[!is.na(cosmic_gene_muts$GENOME_START) & cosmic_gene_muts$GENOME_START == trinuc_contexts_all$genomic_coordinate[i] & cosmic_gene_muts$GENOMIC_WT_ALLELE == trinuc_contexts_all$base[i] & cosmic_gene_muts$GENOMIC_MUT_ALLELE == trinuc_contexts_all$alt[i],]$MUTATION_AA), collapse = ", ")
  
}

trinuc_contexts_all$gene = gene
trinuc_contexts_all$sub = substr(trinuc_contexts_all$sbs_type, 3, 5)
trinuc_contexts_all$sub = factor(trinuc_contexts_all$sub, levels = unique(trinuc_contexts_all$sub))

write.table(trinuc_contexts_all, paste0(gene, "_exon_sbs_rate_", sig, ".txt"), sep = "\t", row.names = F, col.names = T, quote = F)

png(paste0(gene, "_exon_sbs_rate_", sig, ".png"))
ggplot(trinuc_contexts_all) + 
  geom_point(mapping = aes(x = cosmic_count, prob_sig_mut, col = sub), size = 3) + 
  theme_pubr() +
  scale_color_manual(values = c("dodgerblue","black","red","grey70","olivedrab3","plum2")) +
  labs(y = paste0('Probability of SBS at locus per ', sig, "-induced mutation"), x = paste0('Number of matching substitutions in COSMIC database'), title = paste0(gene)) +
  theme(plot.title = element_text(face = 'italic', hjust = 0.5))
dev.off()