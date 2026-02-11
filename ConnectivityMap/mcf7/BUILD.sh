#MCF7: Only use samples from the most abundant cell line, MCF7
#Get the consensus signatures for each perturbagen
mkdir compound_average_z compound_nested_z
for gene in $(ls ../compound_sample_zscores | cut -d. -f1 | sort -u | comm -12 - <(cat ../landmark_genes.txt | sort -u)); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 30 ]; do jobs; sleep 1; done
(
zcat ../compound_sample_zscores/$gene.txt | awk 'BEGIN {FS = "_"} $2 == "MCF7"' | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" t / n; t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" t/n}' > compound_average_z/$gene.txt
zcat ../compound_sample_zscores/$gene.txt | awk 'BEGIN {FS = "_"} $2 == "MCF7"' | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat compound_average_z/$gene.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3) ^ 2}' | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" sqrt(t / n); t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" sqrt(t/n)}' | join -t$'\t' - <(cat compound_average_z/$gene.txt | sort -k1,1) | awk 'BEGIN {FS = "\t"} $2 != 0 {print $1 "\t" ($3 / $2)}' > compound_nested_z/$gene.txt
rm compound_average_z/$gene.txt) &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r compound_average_z
mkdir compound_nested_z_bytarget
for target in $(cat ../sample_compound.txt | cut -f2 | sort -u | sed 's/ /#/g' | sort -u | join -t$'\t' - <(cat ../id_mapping/compound_pcid_1to1.txt | sort -k1,1) | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat ../../corpora/dgidb/mod_to_entrez.txt | cut -f1 | sort -u) | cut -f2 | sort -u); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 30 ]; do jobs; sleep 1; done
for gene in $(ls compound_nested_z | cut -d. -f1); do cat compound_nested_z/$gene.txt | awk 'BEGIN {FS = "\t"} {x = "'$target'"; gsub("#", " ", x)} $1 == x {print "'$gene'\t" $2}'; done > compound_nested_z_bytarget/$target.txt &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r compound_nested_z
rm $(wc -l compound_nested_z_bytarget/* | awk '$1 == 0 {print $2}')

mkdir kokd_average_z kokd_nested_z
for gene in $(ls ../shrna_sample_zscores ../xpr_sample_zscores | cut -d. -f1 | sort -u | comm -12 - <(cat ../landmark_genes.txt | sort -u)); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 30 ]; do jobs; sleep 1; done
(
(zcat ../shrna_sample_zscores/$gene.txt.gz; zcat ../xpr_sample_zscores/$gene.txt.gz) | awk 'BEGIN {FS = "_"} $2 == "MCF7"' | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" t / n; t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" t/n}' > kokd_average_z/$gene.txt
(zcat ../shrna_sample_zscores/$gene.txt.gz; zcat ../xpr_sample_zscores/$gene.txt.gz) | awk 'BEGIN {FS = "_"} $2 == "MCF7"' | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat kokd_average_z/$gene.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3) ^ 2}' | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" sqrt(t / n); t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" sqrt(t/n)}' | join -t$'\t' - <(cat kokd_average_z/$gene.txt | sort -k1,1) | awk 'BEGIN {FS = "\t"} $2 != 0 {print $1 "\t" ($3 / $2)}' > kokd_nested_z/$gene.txt
rm kokd_average_z/$gene.txt
) &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r kokd_average_z
mkdir kokd_nested_z_bytarget
for target in $(cat ../sample_xpr.txt ../sample_shrna.txt | cut -f2 | sort -u | sed 's/ /#/g' | sort -u | comm -23 - <(ls kokd_nested_z_bytarget | rev | cut -d. -f2- | rev | sort -u)); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 30 ]; do jobs; sleep 1; done
for gene in $(ls kokd_nested_z | cut -d. -f1); do cat kokd_nested_z/$gene.txt | awk 'BEGIN {FS = "\t"} {x = "'$target'"; gsub("#", " ", x)} $1 == x {print "'$gene'\t" $2}'; done > kokd_nested_z_bytarget/$target.txt &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r kokd_nested_z
rm $(wc -l kokd_nested_z_bytarget/* | awk '$1 == 0 {print $2}')

#For testing purposes, we only look for modifier genes if there are ground-truth relations involving them
mkdir modkokd_nested_z_bytarget
for gene in $(cat ../id_mapping/shrna_entrez_1to1.txt ../id_mapping/xpr_entrez_1to1.txt | sort -u | sort -k1,1 | join -t$'\t' - <(cat ../../corpora/reactome/reactome_entrez.txt | cut -f1 | sort -u) | cut -f2 | sort -u); do
cp kokd_nested_z_bytarget/$gene.txt modkokd_nested_z_bytarget/
done

#Match signatures
mkdir f1_matches
mkdir f1_matches/drug
bash ../../src/match_signatures.sh compound_nested_z_bytarget kokd_nested_z_bytarget f1_matches/drug
mkdir f1_matches/gene
bash ../../src/match_signatures.sh modkokd_nested_z_bytarget kokd_nested_z_bytarget f1_matches/gene

#Predict indirect relations
mkdir predictions
mkdir predictions/drug
bash ../../src/indirect_predictions.sh f1_matches/drug ../id_mapping/dgidb_names.txt ../../corpora/archs4/human_correlation_table.txt predictions/drug
mkdir predictions/gene
bash ../../src/indirect_predictions.sh f1_matches/gene ../id_mapping/reactome_names.txt ../../corpora/archs4/human_correlation_table.txt predictions/gene

#Map the gene/drug names to IDs
for stage in f1_matches predictions; do
mkdir -p id_$stage
mkdir -p id_$stage/drug
for thresh in $(ls $stage/drug); do
cat $stage/drug/$thresh | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../id_mapping/shrna_entrez_1to1.txt ../id_mapping/xpr_entrez_1to1.txt | sort -u | sort -k2,2) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat ../id_mapping/compound_pcid_1to1.txt | sort -k1,1) - | cut -f2-4 | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat ../../corpora/dgidb/mod_to_entrez.txt | cut -f-2 | sed 's/\t/_/g' | sort -u) | sed 's/_/\t/g' | sort -u > id_$stage/drug/$thresh
done
mkdir -p id_$stage/gene
for thresh in $(ls $stage/gene); do
cat $stage/gene/$thresh | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../id_mapping/shrna_entrez_1to1.txt ../id_mapping/xpr_entrez_1to1.txt | sort -u | sort -k2,2) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../id_mapping/shrna_entrez_1to1.txt ../id_mapping/xpr_entrez_1to1.txt | sort -u | sort -k2,2) - | cut -f2- | awk '$3 != 0 {print $0 "\t" $3 / sqrt($3^2)}' | sort -t$'\t' -k4,4gr | sort -k1,1 -k2,2 -u | cut -f-3 | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat ../../corpora/reactome/reactome_entrez.txt | cut -f-2 | sed 's/\t/_/g' | sort -u) | sed 's/_/\t/g' | sort -u > id_$stage/gene/$thresh
done
done

#LOO cross-validation
for stage in f1_matches predictions; do
mkdir -p loo_$stage
mkdir -p loo_$stage/drug
bash ../../src/loo.sh id_$stage/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_$stage/drug/pos.txt &
bash ../../src/loo.sh id_$stage/drug ../../corpora/dgidb/mod_to_entrez.txt '>' '-' > loo_$stage/drug/neg.txt &
mkdir -p loo_$stage/gene
bash ../../src/loo.sh id_$stage/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_$stage/gene/pos.txt &
bash ../../src/loo.sh id_$stage/gene ../../corpora/reactome/reactome_entrez.txt '<' '+' > loo_$stage/gene/neg.txt &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

#Accuracy estimation for overshadowing tests
mkdir -p loo_prediction_accuracy_estimates
bash ../../src/loo_accuracy_estimates.sh loo_predictions/drug/pos.txt loo_predictions/drug/neg.txt id_predictions/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_prediction_accuracy_estimates/drug.txt
bash ../../src/loo_accuracy_estimates.sh loo_predictions/gene/pos.txt loo_predictions/gene/neg.txt id_predictions/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_prediction_accuracy_estimates/gene.txt


