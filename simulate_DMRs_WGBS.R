library(argparse)
library(plyr)

parser <- ArgumentParser(
    description = "Simulate differentially methylated regions"
)

# Input and output directories
parser$add_argument("-i", "--input",
                    type = "character",
                    required = TRUE)

parser$add_argument("-o", "--output",
                    type = "character",
                    required = TRUE)

# Beta distribution parameters
parser$add_argument("-a", "--beta-shape1",
                    type = "double",
                    required = TRUE)

parser$add_argument("-b", "--beta-shape2",
                    type = "double",
                    required = TRUE)

parser$add_argument("-c", "--shape-ratio",
                    type = "double",
                    default = 1)

# Number of simulated DMRs
parser$add_argument("--d-bg",
                    type = "integer",
                    default = 500)

parser$add_argument("--d-fg",
                    type = "integer",
                    default = 500)

# DMR lengths (number of CpGs)
parser$add_argument("--min-length",
                    type = "integer",
                    default = 15)

parser$add_argument("--max-length",
                    type = "integer",
                    default = 50)

# Region parameters
parser$add_argument("--region-min-length",
                    type = "integer",
                    default = 70)

parser$add_argument("--min-boundary",
                    type = "integer",
                    default = 5)

parser$add_argument("--max-boundary",
                    type = "integer",
                    default = 10)

parser$add_argument("--max-gap",
                    type = "integer",
                    default = 300)

# Reproducibility
parser$add_argument("--seed",
                    type = "integer",
                    default = 1337)

# Parse arguments
args <- parser$parse_args()

# Assign variables
shape.1 <- args$beta_shape1
shape.2 <- args$beta_shape2
shape.ratio <- args$shape_ratio

d.bg <- args$d_bg
d.fg <- args$d_fg

min.length <- args$min_length
max.length <- args$max_length
region.min.length <- args$region_min_length

min.boundary <- args$min_boundary
max.boundary <- args$max_boundary
max.gap <- args$max_gap

input.path <- args$input
output.path <- args$output

set.seed(args$seed)

# Validate parameters
stopifnot(
    shape.1 > 0,
    shape.2 > 0,
    shape.ratio >= 0,
    shape.ratio <= 1,
    d.bg > 0,
    d.fg > 0,
    min.length >= 1,
    max.length >= min.length,
    min.boundary >= 0,
    max.boundary >= min.boundary,
    region.min.length >= 1,
    max.gap > 0
)

# Check input directory
if (!dir.exists(input.path)) {
    stop("Input directory does not exist: ", input.path)
}

# Create output directory
if (!dir.exists(output.path)) {
    dir.create(output.path, recursive = TRUE)
}

if (!dir.exists(output.path)) {
    stop("Could not create output directory: ", output.path)
}

message("Loading background samples...")

files <- list.files(path = input.path, pattern = "^sample_[0-9]+\\.txt$", full.names = TRUE)

# Sort files numerically
sample.ids <- as.integer(sub("^sample_([0-9]+)\\.txt$", "\\1", basename(files)))
files <- files[order(sample.ids)]

# Determine the number of samples
n.samples <- length(files)

stopifnot(n.samples >= 2, n.samples %% 2 == 0)

n.replicates <- n.samples / 2

message("Number of background samples: ", n.samples)
message("Replicates per condition: ", n.replicates)




sample.names <- c(sprintf("BL%02d", seq_len(n.replicates)), sprintf("FL%02d", seq_len(n.replicates)))


samples <- lapply(seq_along(files), function(i) {
	read.table(files[i], col.names = c("chr","pos","strand","context", paste0(sample.names[i], "_m"), paste0(sample.names[i], "_c"), "promoter"))
	})


#We check the genomic info was indeed the same for all: 
#stopifnot(  all(vapply(samples, function(x) {identical(x$chr, samples[[1]]$chr) && identical(x$pos, samples[[1]]$pos)}, logical(1) ))  )


# Keep genomic information from the first sample
metadata <- samples[[1]][, c(1:4, 7)]

# Extract methylated counts and coverage from every sample
counts <- lapply(samples, function(x) {
    x[, c(5, 6)]
})

# Combine everything
data <- do.call(cbind, c(list(metadata), counts))



## additional data
data$idx <- 1:nrow(data)
data$dist <- c(0,diff(data$pos))
data$breaks <- cumsum(c(0,abs(diff(data$promoter))))
data$group <- cumsum(as.integer(data$dist>=max.gap))+1
data$region <- data$breaks + data$group
region.bg <- ddply(data, .(region), summarise, st=min(idx), end=max(idx), len=length(pos), promoter=0)
region.bg <- subset(region.bg, promoter==0)
region.fg <- ddply(data, .(group), function(i){
  breaks <- which(diff(i$promoter) != 0)
  if (length(breaks) == 0){
    NULL
  }
  else {
    pos <- unique(sort(unlist(lapply(breaks, function(j){max(1,j-max.length):min(nrow(i),j+max.length)}))))
    pos.breaks <- which(diff(c(-1,pos)) > 1)
    ival.st <- pos[pos.breaks]
    ival.end <- c(pos[pos.breaks[-1]-1],pos[length(pos)])
    data.frame(st=i$idx[ival.st], end=i$idx[ival.end], len=ival.end-ival.st, promoter=1)
  }
})


#Identify methylation columns directly from their names instead of position in the list 
data.methyl.BL <- grep("^BL[0-9]+_m$", colnames(data))
data.methyl.FL <- grep("^FL[0-9]+_m$", colnames(data))

## DMR background data simulation
## (i.e., in non-promotor regions)
sample.bg.len <- sample(min.length:max.length, d.bg, replace=TRUE)
	
j <- 1
DMR.bg <- do.call(rbind.fill, lapply(seq_len(d.bg), function(i){
  ## init data line
  entry <- data.frame(chr=0, st=0, end=0, diff=0, st.idx=0, end.idx=0)  
  
  ## sample start and calculate end
  len <- sample.bg.len[i]
  idx <- sample(1:nrow(region.bg), size=1, prob=pmax.int(0, region.bg$len-len))
  st <- sample(region.bg$st[idx]:(region.bg$end[idx]-len+1), size=1)
  end <- st+len-1
	
  ## store DMR boundaries
  entry$chr <- data$chr[st]
  entry$st <- data$pos[st]-1
  entry$end <- data$pos[end]
  entry$st.idx <- st
  entry$end.idx <- end

  ## alternating variable for
  ## direction of change
  j <<- j+1
  
  ## use simulated coverages
  cov.BL <- as.vector(t(as.matrix(data[st:end, data.methyl.BL + 1, drop = FALSE])))
  cov.FL <- as.vector(t(as.matrix(data[st:end, data.methyl.FL + 1, drop = FALSE])))
  
  ## down-regulation
  if (j%%2 == 1){
    mean.BL <- c(rbeta(length(data.methyl.BL), shape.1, shape.2)*shape.ratio+rbeta(length(data.methyl.BL), shape.2, shape.1)*(1-shape.ratio))
    mean.FL <- c(rbeta(length(data.methyl.FL), shape.2, shape.1)*shape.ratio+rbeta(length(data.methyl.FL), shape.1, shape.2)*(1-shape.ratio))
  }
  ## up-regulation
  else {
    mean.BL <- c(rbeta(length(data.methyl.BL), shape.2, shape.1)*shape.ratio+rbeta(length(data.methyl.BL), shape.1, shape.2)*(1-shape.ratio))
    mean.FL <- c(rbeta(length(data.methyl.FL), shape.1, shape.2)*shape.ratio+rbeta(length(data.methyl.FL), shape.2, shape.1)*(1-shape.ratio))    
  }

  ## draw methylated read counts
  data[st:end, data.methyl.BL] <<- matrix(rbinom(length(cov.BL), cov.BL, mean.BL), nrow=len, byrow=T)
  data[st:end, data.methyl.FL] <<- matrix(rbinom(length(cov.FL), cov.FL, mean.FL), nrow=len, byrow=T)

  ## store true methylation difference
  entry$diff <- mean(mean.BL)-mean(mean.FL)

  ## remove current region
  ## and add remainder to
  ## the end of region.bg
  region.bg$len[idx] <<- 0
  region.bg <<- rbind(region.bg, data.frame(region=region.bg$region[idx], st=region.bg$st[idx], end=st-1, len=st-region.bg$st[idx], promoter=region.bg$promoter[idx]))
  region.bg <<- rbind(region.bg, data.frame(region=region.bg$region[idx], st=end+1, end=region.bg$end[idx], len=region.bg$end[idx]-end, promoter=region.bg$promoter[idx]))

  ## return
  entry
}))

## DMR foreground data simulation
## (i.e., in promotor regions)
sample.fg.len <- sample(min.length:max.length, d.fg, replace=TRUE)
	
j <- 1
DMR.fg <- do.call(rbind.fill, lapply(seq_len(d.fg), function(i){
  ## init data line
  entry <- data.frame(chr=0, st=0, end=0, diff=0, st.idx=0, end.idx=0)  
  
  ## sample start and calculate end
  len <- sample.fg.len[i]
  idx <- sample(1:nrow(region.fg), size=1, prob=pmax.int(0, region.fg$len-len))
  st <- sample(region.fg$st[idx]:(region.fg$end[idx]-len+1), size=1)
  end <- st+len-1
	
  ## store DMR boundaries
  entry$chr <- data$chr[st]
  entry$st <- data$pos[st]-1
  entry$end <- data$pos[end]
  entry$st.idx <- st
  entry$end.idx <- end

  ## alternating variable for
  ## direction of change
  j <<- j+1
  
  ## use simulated coverages
  cov.BL <- as.vector(apply(data[st:end,c(data.methyl.BL)+1], 1, unlist))
  cov.FL <- as.vector(apply(data[st:end,c(data.methyl.FL)+1], 1, unlist))

  ## down-regulation
  if (j%%2 == 1){
    mean.BL <- c(rbeta(length(data.methyl.BL), shape.1, shape.2)*shape.ratio+rbeta(length(data.methyl.BL), shape.2, shape.1)*(1-shape.ratio))
    mean.FL <- c(rbeta(length(data.methyl.FL), shape.2, shape.1)*shape.ratio+rbeta(length(data.methyl.FL), shape.1, shape.2)*(1-shape.ratio))
  }
  ## up-regulation
  else {
    mean.BL <- c(rbeta(length(data.methyl.BL), shape.2, shape.1)*shape.ratio+rbeta(length(data.methyl.BL), shape.1, shape.2)*(1-shape.ratio))
    mean.FL <- c(rbeta(length(data.methyl.FL), shape.1, shape.2)*shape.ratio+rbeta(length(data.methyl.FL), shape.2, shape.1)*(1-shape.ratio))    
  }

  ## draw methylated read counts
  data[st:end, data.methyl.BL] <<- matrix(rbinom(length(cov.BL), cov.BL, mean.BL), nrow=len, byrow=T)
  data[st:end, data.methyl.FL] <<- matrix(rbinom(length(cov.FL), cov.FL, mean.FL), nrow=len, byrow=T)

  ## store true methylation difference
  entry$diff <- mean(mean.BL)-mean(mean.FL)

  ## remove current region
  ## and add remainder to
  ## the end of region.fg
  region.fg$len[idx] <<- 0
  region.fg <<- rbind(region.fg, data.frame(group=region.fg$group[idx], st=region.fg$st[idx], end=st-1, len=st-region.fg$st[idx], promoter=region.fg$promoter[idx]))
  region.fg <<- rbind(region.fg, data.frame(group=region.fg$group[idx], st=end+1, end=region.fg$end[idx], len=region.fg$end[idx]-end, promoter=region.fg$promoter[idx]))
  
  ## return
  entry
}))

message("Exporting BSmooth files...")

# BSmooth
j <- 1
for (i in c(data.methyl.BL, data.methyl.FL)){
	sample <- data[,c(1:4,i,(i+1))]
	sample <- na.omit(sample)
	write.table(file= paste0(as.character(output.path), sample.names[j], "_beta.", shape.1, ".", shape.2, "_ratio.", shape.ratio, ".bsmooth"), 
		format(sample, scientific=F, trim=T), col.names=F, row.names=F, sep="\t", quote=F)
	j <- j+1
}

# metilene
j <- (ncol(data) + 1)
k <- (ncol(data) + 1)
for (i in c(data.methyl.BL, data.methyl.FL)){
	data[,j] <- data[,i]/data[,(i+1)]
	j <- j+1
}
data <- data[,c(1,2,k:(j-1))]
colnames(data)[3:ncol(data)] <- sample.names
data$chr <- paste("chr", data$chr, sep="")
write.table(file=paste0(as.character(output.path), "beta.", shape.1, ".", shape.2, "_ratio.", shape.ratio, ".metilene"), format(data, scientific=F, trim=T), col.names=T, row.names=F, sep="\t", quote=F)

# annotation DMRs
DMR.bg$promoter <- 0
DMR.fg$promoter <- 1
DMR.bg$chr <- paste("chr", DMR.bg$chr, sep="")
DMR.fg$chr <- paste("chr", DMR.fg$chr, sep="")
write.table(file=paste0(as.character(output.path), "DMR_annotation_beta.", shape.1, ".", shape.2, "_ratio.", shape.ratio, ".bed"), format(DMR.bg, scientific=F, trim=T), col.names=F, row.names=F, sep="\t", quote=F)
write.table(file=paste0(as.character(output.path), "DMR_annotation_beta.", shape.1, ".", shape.2, "_ratio.", shape.ratio, ".bed"), format(DMR.fg, scientific=F, trim=T), col.names=F, row.names=F, sep="\t", quote=F, append=T)







