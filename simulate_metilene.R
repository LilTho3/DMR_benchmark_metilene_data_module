library(argparse)
library(data.table)
parser <- ArgumentParser(description = "Benchmarking entrypoint")

parser$add_argument(
  "--output_dir", "-o",
  dest = "output_dir", type = "character",
  help = "output directory where files will be saved",
  default = getwd(), required = TRUE
)
parser$add_argument(
  "--name", "-n",
  dest = "name", type = "character",
  help = "name of the module",
  required = TRUE
)
parser$add_argument(
    "--output", 
    action = "append", 
    default = character(0),
    help = "key=path, repeatable (e.g. data.neurons=/path/file)"
)

# get arguments
args <- parser$parse_args()
input_dir <- args$input_dir
name <- args$name

# "Output in format: data=/home/benr/msc_cbb/sta/project/DMR_benchmark/out/datasets.neurons.62dea7dd/neurons"
# Turn c("data=/c/d") into a named vector
kv <- strsplit(unlist(args$output), "=", fixed = TRUE)
outputs <- setNames(
  vapply(kv, function(x) paste(x[-1], collapse = "="), character(1)),  # keeps any "=" in the path
  vapply(kv, `[`, character(1), 1)
)

metilene_path <- normalizePath(outputs[["data"]], mustWork = FALSE)
output_dir <- sub("\\.tar\\.gz$", "", metilene_path)  # remove .tar.gz

# simulate background data
dir.create("./bg")
for (i in 1:6) {
    if (file.exists(file.path('./bg', paste0("sample_", i, ".txt")))) {
        print(paste("Sample", i, "already exists. Skipping simulation."))
        next
    }

    print(paste("Simulating sample", i))
    system(paste(
    "Rscript simulate_background.R",
    "--beta-shape1 40",
    "--beta-shape2 3",
    "--input chromatin_annotation_chr10.txt",
#    "--no-smoothing",
    ">", file.path('./bg', paste0("sample_", i, ".txt"))
    ))
}

# simulate DMRs
simulated_dmrs_dir <- file.path(output_dir, "simulatedDMRS/")
dir.create(simulated_dmrs_dir, recursive = TRUE)
print(simulated_dmrs_dir)
system(paste(
  "Rscript simulate_DMRs_WGBS.R",
  "-i bg/",
  "-o", simulated_dmrs_dir,
  "-a 15",
  "-b 5",
  "-c 0.87"
))


format_home <- function(raw_data, conditions, output_file) {
    print("Formatting raw data for HOME...")

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]
        # select needed columns in order
        df <- df[, .(chr, pos, strand, type, mc_count, total)]
        fwrite(df, paste0(output_file, "/", conditions[i], i, ".tsv"), sep = "\t", col.names = FALSE)
    }
    print("HOME formatting complete.\n")
}

format_methylasso <- function(raw_data, conditions, output_file) {
    print("Formatting raw data for MethyLasso...")

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]

        # add columns needed for methylasso
        df[, m_percentage := m_proportion*100]
        df[, not_mc_count := total - mc_count]
        df[, cpg_end := pos + 1]
        df[, chr := paste0("chr", chr)] # add "chr" prefix to chromosome column

        # select needed columns in order
        df <- df[, .(chr, pos, cpg_end, m_percentage, mc_count, not_mc_count)]

        # save file (no header)
        fwrite(df, paste0(output_file, "/", conditions[i], i, ".tsv"), sep = "\t", col.names = FALSE)
    }
    print("MethyLasso formatting complete.\n")
}

format_cyberdmr <- function(raw_data, conditions, output_file) {
    print("Formatting raw data for CyberDMR...")

    for (i in seq_along(raw_data)){
        df <- raw_data[[i]]
        # select needed columns in order
        df <- df[, .(chr, pos, m_proportion, total)]

        # save file (no header)
        fwrite(df, paste0(output_file, "/", conditions[i], i, ".tsv"), sep = "\t", col.names = FALSE)
    }
    print("CyberDMR formatting complete.\n")
}

format_all <- function(data_paths, conditions, output_dir) {
    print("Formatting raw data for all tools...")
    # load all files into one vector
    raw_data <- lapply(data_paths, fread)

    # name cols, compute m_proportion for each sample (mc_count / total)
    for (i in seq_along(raw_data)) {
        colnames(raw_data[[i]]) <- c("chr", "pos", "strand", "type", "mc_count", "total")
        raw_data[[i]][, m_proportion := mc_count / total]
    }
    
    # make file paths:
    metilene_path <- file.path(output_dir, "metilene")
    home_path <- file.path(output_dir, "home")
    methylasso_path <- file.path(output_dir, "methylasso")
    cyberdmr_path <- file.path(output_dir, "cyberdmr")
    # create dir for every tools data input
    for (path in c(metilene_path, home_path, methylasso_path, cyberdmr_path)) {
        dir.create(path, recursive = TRUE, showWarnings = TRUE)
    }

    # save metilene input file with different name
    metilene_file <- list.files(file.path(simulated_dmrs_dir), pattern = "\\.metilene$", full.names = TRUE)
    # copy metilene file to metilene_path
    file.copy(metilene_file, file.path(metilene_path, "metilene.tsv")) 

    # apply formatting functions for each tool
    format_home(raw_data, conditions, home_path)
    format_methylasso(raw_data, conditions, methylasso_path)
    format_cyberdmr(raw_data, conditions, cyberdmr_path)

    # zip output_dir with tar.gz
    old <- setwd(dirname(output_dir))
    print(getwd())
    tarfile <- paste0(output_dir, ".tar.gz")
    tar(tarfile, files = basename(output_dir), compression = "gzip", tar = "internal")
}

# save ground truth file
ground_truth_file <- list.files(file.path(output_dir, "simulatedDMRS"), pattern = "\\.bed$", full.names = TRUE)
file.copy(ground_truth_file, file.path(output_dir, "ground_truth.txt"))

# parse header of .metilene file to get conditions (tsv header: i.e. chr	pos	BL01	BL02	FL01	FL02)
metilene_file <- list.files(file.path(simulated_dmrs_dir), pattern = "\\.metilene$", full.names = TRUE)
header <- readLines(metilene_file, n = 1)
conditions <- unlist(strsplit(header, "\t"))[-c(1,2)]  # remove chr and pos columns

# get files with ending .bsmooth
bsmooth_files <- list.files(file.path(simulated_dmrs_dir), pattern = "\\.bsmooth$", full.names = TRUE)
format_all(bsmooth_files, conditions, output_dir)
