# Metilene data simulation

Environment needs bedtools and argparse!

Full simulation requires first the background, then the DMRs.

## Background simulation : 
```bash
for i in {1..(REPLACE BY EVEN NB OF SAMPLES YOU WANT) }; do
	echo "Simulating sample $i"
	Rscript simulate_background.R --beta-shape1 40 --beta-shape2 3 --input chromatin_annotation_chr10.txt > bg/sample_$i.txt || break
done
```
## DMR simulation 
`Rscript simulate_DMRs_WGBS.R -i bg/ -o simulatedDMRS/ -a 40 -b 3 -c 1`

## Debugging script:
```
Rscript ./simulate_metilene.R --output_dir ./ --name metilene --output data=./out/module.metilene/metilene.tar.gz
```