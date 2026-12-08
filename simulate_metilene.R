library(argparse)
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

# "Output in format: data.neurons=/home/benr/msc_cbb/sta/project/DMR_benchmark/out/datasets.neurons.62dea7dd/neurons"
# Turn c("data.neurons=/a/b", "data.metilene=/c/d") into a named vector
kv <- strsplit(unlist(args$output), "=", fixed = TRUE)
outputs <- setNames(
  vapply(kv, function(x) paste(x[-1], collapse = "="), character(1)),  # keeps any "=" in the path
  vapply(kv, `[`, character(1), 1)
)

metilene_path  <- outputs[["data.metilene"]]
output_dir <- sub(".tar.gz$", "", metilene_path)  # remove .tar.gz

# simulate background data
dir.create("./bg")
for (i in 1:4) {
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
    "--no-smoothing",
    ">", file.path('./bg', paste0("sample_", i, ".txt"))
    ))
}

# simulate DMRs
simulated_dmrs_dir <- file.path(output_dir, "simulatedDMRS")
dir.create(simulated_dmrs_dir, recursive = TRUE)
print(simulated_dmrs_dir)
system(paste(
  "Rscript simulate_DMRs_WGBS.R",
  "-i bg/",
  "-o", simulated_dmrs_dir,
  "-a 40",
  "-b 3",
  "-c 1"
))

# zip the output directory
tar(tarfile = metilene_path, files = output_dir, compression = "gzip")