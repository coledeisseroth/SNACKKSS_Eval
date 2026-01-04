touch raw_orthologs.txt
for gene in $(cat ../entrez/human_aliases_tall_clean.txt | cut -f1 | sort -u | comm -23 - <(cat raw_orthologs.txt | cut -f1 | sort -u)); do curl https://www.flyrnai.org/tools/diopt/web/diopt_api/v9/get_orthologs_from_entrez/9606/$gene/all/none | awk '{print "'$gene'\t" $0}'; sleep 1; done > raw_orthologs_new.txt
cat raw_orthologs_new.txt raw_orthologs.txt | sort -u > tmp; mv tmp raw_orthologs.txt
(echo $'#Human_gene_entrez\tdiopt_score\tmax_diopt_score\tortholog_entrez\tspecies_id'; cat raw_orthologs.txt | awk 'BEGIN {FS = "\t"} {gsub("{\"methods\":", "\n" $1 "\t", $2); print}' | sed 's/\t.*"score":/\t/g' | sed 's/,.*"max_score":/\t/g' | sed 's/,.*"geneid":/\t/g' | sed 's/,.*"species_id":/\t/g' | cut -d, -f1 | grep -v '{') > diopt_orthologs.txt

cat diopt_orthologs.txt | awk '$5 == 10090 && $2 / $3 > 0.5' | sort -k2,2gr -k4,4 | sort -k1,1 -u | sort -k2,2gr -k4,4 | sort -k4,4 -u | cut -f1,4 | sort -u > human_mouse_1to1.txt

