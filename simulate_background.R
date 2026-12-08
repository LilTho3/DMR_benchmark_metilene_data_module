library(argparse)

parser <- ArgumentParser(
  description = "Simulate background WGBS methylation data"
)

# Required arguments
parser$add_argument("--beta-shape1",
                    type = "double",
                    required = TRUE)

parser$add_argument("--beta-shape2",
                    type = "double",
                    required = TRUE)

parser$add_argument("--input",
                    type = "character",
                    required = TRUE)

# Coverage parameters
parser$add_argument("--coverage-mean",
                    type = "double",
                    default = 30)

parser$add_argument("--coverage-sd",
                    type = "double",
                    default = 5)

parser$add_argument("--coverage-min",
                    type = "integer",
                    default = 15)

# Smoothing parameters
parser$add_argument("--no-smoothing",
                    action = "store_true",
                    default = FALSE)

parser$add_argument("--smoothing-span",
                    type = "double",
                    default = 0.2)

parser$add_argument("--smoothing-range-min",
                    type = "double",
                    default = 25)

parser$add_argument("--smoothing-range-max",
                    type = "double",
                    default = 50)

parser$add_argument("--smoothing-weight",
                    type = "double",
                    default = 0.5)

# Reproducibility
parser$add_argument("--seed",
                    type = "integer",
                    default = NULL)

# Parse arguments
args <- parser$parse_args()

coverage.mean <- args$coverage_mean
coverage.sd <- args$coverage_sd
coverage.min <- args$coverage_min

beta.shape1 <- args$beta_shape1
beta.shape2 <- args$beta_shape2

smoothing <- !args$no_smoothing
smoothing.span <- args$smoothing_span
smoothing.range.min <- args$smoothing_range_min
smoothing.range.max <- args$smoothing_range_max
smoothing.weight <- args$smoothing_weight

if (!is.null(args$seed)) {set.seed(args$seed)}



## read data
message("Reading input data...")
data <- read.table(args$input, stringsAsFactors = FALSE, 
		col.names = c("chr", "pos", "strand", "dinucleotide", "chromatin.state"))
message("Number of CpGs: ", nrow(data))

## init columns
data$meth <- 0
data$cov <- 0
data$meth.rates <- -1
data$smooth <- -1

## simulate coverages
data$cov <- round(rnorm(nrow(data), coverage.mean, coverage.sd))
data$cov[data$cov < coverage.min] <- coverage.min

## categorize into unmethylated and methylated positions
## depending on the chromatin state (promotor or not)
data$promoter <- as.integer(grepl("Promoter", data$chromatin.state))

## simulate rates at methylated positions (non-promoter)
idx <- which(data$promoter == 0)
data$meth.rates[idx] <- rbeta(length(idx), beta.shape1, beta.shape2)
rm(idx)

## simulate rates at unmethylated positions (promoter)
idx <- which(data$promoter == 1)
data$meth.rates[idx] <- rbeta(length(idx), beta.shape2, beta.shape1)
rm(idx)

## optional: smoothing
if (smoothing){
  ## calculate loess smoothing
  message("Starting LOESS smoothing...")
  t0 <- Sys.time()
  data$smooth <- loess(data$meth.rates ~ data$pos, span=smoothing.span)$fitted

  message("LOESS completed in: ", Sys.time() - t0)

  ## get boundaries between promoter/non-promoter
  ## and identify CpGs in range of a sampled
  ## smoothing range between min and max for
  ## smoothing by the weighted mean between
  ## raw and fitted methylation rate
  ##
  ## identify CpG position before change
  breaks.idx <- which(diff(data$promoter) != 0)
  #breaks.margin <- 50
  breaks.margin <- runif(length(breaks.idx), smoothing.range.min, smoothing.range.max)
  
  range <- breaks.idx
  ## search for CpG positions after change within margin
  i <- 1  
  breaks.tmp <- abs(diff(data$pos, lag=i))[breaks.idx]
  while(any(breaks.tmp <= breaks.margin)){    
    range <- c(range, breaks.idx[breaks.tmp <= breaks.margin] + i)
    i <- i + 1
    breaks.tmp <- abs(diff(data$pos, lag=i))[breaks.idx]
    stopifnot(i <= 1000)
  }
  ## search for CpG positions before change within margin
  i <- 1
  breaks.tmp <- abs(diff(rev(data$pos), lag=i))[nrow(data)-breaks.idx+1]
  while(any(breaks.tmp <= breaks.margin)){    
    range <- c(range, breaks.idx[breaks.tmp <= breaks.margin] - i)
    i <- i + 1
    breaks.tmp <- abs(diff(rev(data$pos), lag=i))[nrow(data)-breaks.idx+1]
    stopifnot(i <= 1000)
  }
  ## calculate weighted mean of raw and smoothing value
  data$meth.rates[range] <- data$meth.rates[range] * (1 - smoothing.weight) + data$smooth[range] * smoothing.weight
  ##### CHECK IS STILL A PROBABILITY 
  data$meth.rates <- pmin(1, pmax(0, data$meth.rates))
}

## simulate number of methylated reads
data$meth <- rbinom(nrow(data), data$cov, data$meth.rates)

## remove not required columns
data$meth.rates <- NULL
data$chromatin.state <- NULL
data$smooth <- NULL

## pretty formatting
data$pos <- format(data$pos, scientific=F, trim=T)
data$meth <- format(data$meth, scientific=F, trim=T)
data$cov <- format(data$cov, scientific=F, trim=T)

## output file
write.table(file=stdout(), data, quote=F, sep="\t", row.names=F, col.names=F)

## cleanup
rm(data)
