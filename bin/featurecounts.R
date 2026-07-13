# This script aims produce gene expression tables from bam files
# As input the script also needs the gtf files of the gene annotation of each species

# Load packages
pacman::p_load(Rsubread, rtracklayer, dplyr)
# import gtf to extract gene coordinates
args = commandArgs(trailingOnly = T)
gtfFile = args[1] # gtf input file
threads = args[2]
strand_mode = args[3]
bam_files = args[4:length(args)]
species = sub("\\..*", "", basename(gtfFile))
outfile1 = paste0(species, ".mRNA.FC.RDS")
outfile2 = paste0(species, ".counts_mRNA.txt")

# read the annotation file
genome =  import(gtfFile)
genome = genome[genome$type == "gene",]

# Create a df for fc
df = data.frame("GeneID"= genome$gene_id,
                "Chr"=seqnames(genome),
                "Start"=start(genome),
                "End"=end(genome),
                "Strand"=strand(genome))

# define input bamfiles
bam_list = bam_files
# The rest of datasets are unstranded
str = strand_mode %>% as.numeric()
thr = threads %>% as.numeric()
tb = featureCounts(files = bam_list,
                   annot.ext = df, # annotation
                   allowMultiOverlap= TRUE, 
                   strandSpecific = str,
                   isPairedEnd = F, 
                   requireBothEndsMapped = FALSE,  
                   countChimericFragments = FALSE,
                   nthreads = thr,
                   useMetaFeatures=TRUE,
                   countMultiMappingReads = TRUE,
                   fraction = TRUE) # distribute mm reads in fractions

# export fc object
saveRDS(tb, outfile1)
# and the fc table
write.table(tb$counts, outfile2,
            quote = F, sep = "\t", 
            col.names = T, row.names = T)
