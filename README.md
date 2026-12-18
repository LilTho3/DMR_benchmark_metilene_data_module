# Metilene data simulation

Environment needs bedtools and argparse!

Simulation requires running the background simulation first, then simulating DMRs on top of that. The individual components can be run as follows:

1. Background simualtion:
```bash
for i in {1..(REPLACE BY EVEN NB OF SAMPLES YOU WANT) }; do
	echo "Simulating sample $i"
	Rscript simulate_background.R --beta-shape1 40 --beta-shape2 3 --input chromatin_annotation_chr10.txt > bg/sample_$i.txt || break
done
```
2.  DMR simulation 

```
Rscript simulate_DMRs_WGBS.R -i bg/ -o simulatedDMRS/ -a 40 -b 3 -c 1
``` 

## Omnibenchmark:
The omnibenchmark entrypoint runs both scripts, then formats the data for every tool we want to test and saves the output in the following directory structure:

```out/module.metilene/
├── metilene/
│   ├── ground_truth.txt
│   ├── simulatedDMRS/
│   │   ├── BL01_beta.40.3_ratio.1.bsmooth
│   │   ├── BL02_beta.40.3_ratio.1.bsmooth
│   │   ├── FL01_beta.40.3_ratio.1.bsmooth
│   │   ├── FL02_beta.40.3_ratio.1.bsmooth
│   │   ├── beta.40.3_ratio.1.metilene
│   │   └── DMR_annotation_beta.40.3_ratio.1.bed
│   ├── metilene/
│   │   └── metilene.tsv
│   ├── home/
│   │   ├── BL011.tsv
│   │   ├── BL022.tsv
│   │   ├── FL013.tsv
│   │   └── FL024.tsv
│   ├── methylasso/
│   │   ├── BL011.tsv
│   │   ├── BL022.tsv
│   │   ├── FL013.tsv
│   │   └── FL024.tsv
│   └── cyberdmr/
│       ├── BL011.tsv
│       ├── BL022.tsv
│       ├── FL013.tsv
│       └── FL024.tsv
```

Afterwards, the `metilene` directory is compressed into `metilene.tar.gz`.

### Parameter values:
In the background simulation we use the parameters: 
```
beta-shape1 = 40
beta-shape2 = 3
```

For the DMR simulation we use the parameters:
```
alpha = 15
beta = 5
c = 0.87
```

## Debugging script:
```
Rscript ./simulate_metilene.R --output_dir ./ --name metilene --output data=./out/module.metilene/metilene.tar.gz
```