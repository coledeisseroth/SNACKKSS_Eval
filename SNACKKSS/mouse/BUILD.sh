#Mouse data need a a specialized symbol map for deciding indirect predictions
cat ../../corpora/reactome/reactome_entrez.txt | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k1,1) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k1,1) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../../corpora/archs4/mouse_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k2,2) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $4 "\t" $3}' | sort -u > reactome_targnames.txt
cat ../../corpora/dgidb/mod_to_entrez.txt | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k1,1) - | cut -f2- | sort -k1,1 | join -t$'\t' -1 1 -2 2 - <(cat ../../corpora/archs4/mouse_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k2,2) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $4 "\t" $3}' | sort -u > dgidb_targnames.txt

#Aggregate all of the samples with the same gene perturbed and calculate overall signatures
for pert in gene drug; do
mkdir -p $pert
mkdir -p $pert/average_z $pert/stdev_z $pert/nested_z
speciesid=10090
mkdir $pert/average_z/ $pert/stdev_z/ $pert/nested_z/
for targ in $(ls ../../corpora/SNACKKSS/$pert/mouse/*/ | cut -d. -f1 | cut -d_ -f2 | sort -u); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 10 ]; do jobs; sleep 0.1; done
(
(
for sample in $(ls ../../corpora/SNACKKSS/$pert/mouse/archs4 | cut -d. -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/mouse/archs4/${sample}_${targ}.txt; done;
for sample in $(ls ../../corpora/SNACKKSS/$pert/mouse/recount3 | cut -d. -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/mouse/recount3/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}'; done
for sample in $(ls ../../corpora/SNACKKSS/$pert/mouse/dee2 | cut -d. -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/mouse/dee2/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}' | sort -k1,1 | join -t$'\t' -1 2 -2 1 <(zcat ../../corpora/entrez/gene2ensembl.gz | awk '$1 == '$speciesid | cut -f3,5 | awk 'BEGIN {FS = "\t"} $2 != "-" {gsub("\\..*", "", $2); print $1 "\t" $2}' | sort -k2,2) - | cut -f2-; done
) | sort -k1,1 | awk 'BEGIN {FS = "\t"; gene=""; t = 0; n = 0} {if(gene != $1 && gene != ""){print gene "\t" t / n; t = 0; n = 0} gene = $1; t += $2; n += 1} END {if(gene != ""){print gene "\t" t / n}}' > $pert/average_z/$targ.txt
(
for sample in $(ls ../../corpora/SNACKKSS/$pert/mouse/archs4 | cut -d. -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/mouse/archs4/${sample}_${targ}.txt | sort -k1,1 | join -t$'\t' - <(cat $pert/average_z/$targ.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3)^2}'; done;
for sample in $(ls ../../corpora/SNACKKSS/$pert/mouse/recount3 | cut -d. -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/mouse/recount3/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}' | sort -k1,1 | join -t$'\t' - <(cat $pert/average_z/$targ.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3)^2}'; done
for sample in $(ls ../../corpora/SNACKKSS/$pert/mouse/dee2 | cut -d. -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/mouse/dee2/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}' | sort -k1,1 | join -t$'\t' -1 2 -2 1 <(zcat ../../corpora/entrez/gene2ensembl.gz | awk '$1 == '$speciesid | cut -f3,5 | awk 'BEGIN {FS = "\t"} $2 != "-" {gsub("\\..*", "", $2); print $1 "\t" $2}' | sort -k2,2) - | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat $pert/average_z/$targ.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3)^2}'; done
) | sort -k1,1 | awk 'BEGIN {FS = "\t"; gene=""; t = 0; n = 0} {if(gene != $1 && gene != ""){print gene "\t" sqrt(t / n); t = 0; n = 0} gene = $1; t += $2; n += 1} END {if(gene != ""){print gene "\t" sqrt(t / n)}}' > $pert/stdev_z/$targ.txt
cat $pert/average_z/$targ.txt | sort -k1,1 | join -t$'\t' - <(cat $pert/stdev_z/$targ.txt | sort -k1,1) | awk 'BEGIN {FS = "\t"} {if($1 == 0 || $3 == 0) {print $1 "\t0"} else{print $1 "\t" $2 / $3}}' | awk '$2 != 0' > $pert/nested_z/$targ.txt
rm $pert/average_z/$targ.txt $pert/stdev_z/$targ.txt) &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm $(wc -l $pert/nested_z/* | awk '$1 == 0 {print $2}')
done

#Remove the compounds you won't be evaluating
rm $(ls drug/nested_z/ | cut -d. -f1 | sort -u | comm -23 - <(cat dgidb_targnames.txt | cut -f1 | sort -u) | awk '{print "drug/nested_z/" $1 ".txt"}')

#Make a separate nested_z directory containing only the genes registered as modulators
mkdir gene/mod_nested_z
for gene in $(ls gene/nested_z/ | cut -d. -f1 | sort -u | comm -12 - <(cat reactome_targnames.txt | cut -f1 | sort -u)); do cp gene/nested_z/$gene.txt gene/mod_nested_z/$gene.txt; done

#Match signatures
mkdir f1_matches
mkdir f1_matches/drug f1_matches/gene
bash ../../src/match_signatures.sh drug/nested_z/ gene/nested_z f1_matches/drug &
bash ../../src/match_signatures.sh gene/mod_nested_z gene/nested_z f1_matches/gene &
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done

#For accuracy testing, convert the mouse genes to human orthologs
mkdir human_f1_matches
mkdir human_f1_matches/drug
for file in $(ls f1_matches/drug); do cat f1_matches/drug/$file | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) | cut -f2- | awk '{print $1 "\t" $3 "\t" $2}' | sort -u > human_f1_matches/drug/$file
done
mkdir human_f1_matches/gene
for file in $(ls f1_matches/gene); do cat f1_matches/gene/$file | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) - | cut -f2- | sort -u > human_f1_matches/gene/$file
done

#Convert the targets to gene symbols so you can link them to ARCHS4's correlations
mkdir symbol_target_f1_matches
for pert in gene drug; do
mkdir symbol_target_f1_matches/$pert
for file in $(ls f1_matches/$pert); do
cat f1_matches/$pert/$file  | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../../corpora/archs4/mouse_column_gene_entrez.txt | cut -f2- | sort -k2,2) - | awk 'BEGIN {FS = "\t"} {print $3 "\t" $2 "\t" $4}' | sort -u > symbol_target_f1_matches/$pert/$file
done
done

stage=f1_matches
mkdir loo_$stage
mkdir loo_$stage/drug
bash ../../src/loo.sh human_$stage/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_$stage/drug/pos.txt &
bash ../../src/loo.sh human_$stage/drug ../../corpora/dgidb/mod_to_entrez.txt '>' '-' > loo_$stage/drug/neg.txt &
mkdir loo_$stage/gene
bash ../../src/loo.sh human_$stage/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_$stage/gene/pos.txt &
bash ../../src/loo.sh human_$stage/gene ../../corpora/reactome/reactome_entrez.txt '<' '+' > loo_$stage/gene/neg.txt &
#Predict indirect relations
mkdir symbol_predictions
mkdir symbol_predictions/drug symbol_predictions/gene
bash ../../src/indirect_predictions.sh symbol_target_f1_matches/drug dgidb_targnames.txt ../../corpora/archs4/mouse_correlation_table.txt symbol_predictions/drug &
bash ../../src/indirect_predictions.sh symbol_target_f1_matches/gene reactome_targnames.txt ../../corpora/archs4/mouse_correlation_table.txt symbol_predictions/gene &
while [ $(jobs | grep indirect_predictions | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done

mkdir predictions
for pert in gene drug; do
mkdir predictions/$pert
for file in $(ls symbol_predictions/$pert/); do
cat symbol_predictions/$pert/$file | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat ../../corpora/archs4/mouse_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k1,1) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $4 "\t" $3}' | sort -u > predictions/$pert/$file
done
done

mkdir human_predictions
mkdir human_predictions/drug
for file in $(ls predictions/drug); do cat predictions/drug/$file | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) | cut -f2- | awk '{print $1 "\t" $3 "\t" $2}' | sort -u > human_predictions/drug/$file
done
mkdir human_predictions/gene
for file in $(ls predictions/gene); do cat predictions/gene/$file | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) - | cut -f2- | sort -u > human_predictions/gene/$file
done

stage=predictions
#LOO cross-validation
mkdir loo_$stage
mkdir loo_$stage/drug
bash ../../src/loo.sh human_$stage/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_$stage/drug/pos.txt &
bash ../../src/loo.sh human_$stage/drug ../../corpora/dgidb/mod_to_entrez.txt '>' '-' > loo_$stage/drug/neg.txt &
mkdir loo_$stage/gene
bash ../../src/loo.sh human_$stage/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_$stage/gene/pos.txt &
bash ../../src/loo.sh human_$stage/gene ../../corpora/reactome/reactome_entrez.txt '<' '+' > loo_$stage/gene/neg.txt &
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

#Accuracy estimation for overshadowing tests
mkdir loo_prediction_accuracy_estimates
bash ../../src/loo_accuracy_estimates.sh loo_predictions/drug/pos.txt loo_predictions/drug/neg.txt predictions/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_prediction_accuracy_estimates/drug.txt
bash ../../src/loo_accuracy_estimates.sh loo_predictions/gene/pos.txt loo_predictions/gene/neg.txt predictions/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_prediction_accuracy_estimates/gene.txt


