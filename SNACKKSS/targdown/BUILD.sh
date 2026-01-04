#Identify the perturbed samples where the targeted gene had decreased expression
mkdir targetdiff
for species in human mouse; do
speciesid=9606
if [ $(echo $species | grep mouse | wc -l) -gt 0 ]; then speciesid=10090; fi
for db in archs4 recount3 dee2; do
ensemblindex=3
if [ $(echo $db | grep dee2 | wc -l) -gt 0 ]; then ensemblindex=5; fi
for file in $(ls ../../corpora/SNACKKSS/gene/$species/$db/); do entrez=$(echo $file | cut -d_ -f2 | cut -d. -f1); zcat ../../corpora/entrez/gene2ensembl.gz | cut -f1,2,$ensemblindex | awk '$1 == "'$speciesid'" && $2 == "'$entrez'"' | cut -f3 | cut -d. -f1 | sort -u | grep -wf - <(cat ../../corpora/SNACKKSS/gene/$species/$db/$file) | awk 'BEGIN {FS = "\t"} {print "'${file%.txt}'\t" $0}'; done > targetdiff/${species}_${db}.txt &
done
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done


#Aggregate all of the samples with the same gene perturbed and calculate overall signatures
pert=gene
mkdir -p $pert
mkdir -p $pert/average_z $pert/stdev_z $pert/nested_z
speciesid=9606
mkdir $pert/average_z/ $pert/stdev_z/ $pert/nested_z/
for targ in $(ls ../../corpora/SNACKKSS/$pert/human/*/ | cut -d. -f1 | cut -d_ -f2 | sort -u); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 10 ]; do jobs; sleep 0.1; done
(
(
for sample in $(cat targetdiff/human_archs4.txt | awk 'BEGIN {FS = "\t"} $3 < 0' | cut -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/human/archs4/${sample}_${targ}.txt; done;
for sample in $(cat targetdiff/human_recount3.txt | awk 'BEGIN {FS = "\t"} $3 < 0' | cut -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/human/recount3/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}'; done
for sample in $(cat targetdiff/human_dee2.txt | awk 'BEGIN {FS = "\t"} $3 < 0' | cut -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/human/dee2/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}' | sort -k1,1 | join -t$'\t' -1 2 -2 1 <(zcat ../../corpora/entrez/gene2ensembl.gz | awk '$1 == '$speciesid | cut -f3,5 | awk 'BEGIN {FS = "\t"} $2 != "-" {gsub("\\..*", "", $2); print $1 "\t" $2}' | sort -k2,2) - | cut -f2-; done
) | sort -k1,1 | awk 'BEGIN {FS = "\t"; gene=""; t = 0; n = 0} {if(gene != $1 && gene != ""){print gene "\t" t / n; t = 0; n = 0} gene = $1; t += $2; n += 1} END {if(gene != ""){print gene "\t" t / n}}' > $pert/average_z/$targ.txt
(
for sample in $(cat targetdiff/human_archs4.txt | awk 'BEGIN {FS = "\t"} $3 < 0' | cut -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/human/archs4/${sample}_${targ}.txt | sort -k1,1 | join -t$'\t' - <(cat $pert/average_z/$targ.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3)^2}'; done;
for sample in $(cat targetdiff/human_recount3.txt | awk 'BEGIN {FS = "\t"} $3 < 0' | cut -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/human/recount3/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}' | sort -k1,1 | join -t$'\t' - <(cat $pert/average_z/$targ.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3)^2}'; done
for sample in $(cat targetdiff/human_dee2.txt | awk 'BEGIN {FS = "\t"} $3 < 0' | cut -f1 | sed 's/_/\t/g' | awk '$2 == "'$targ'"' | cut -f1 | sort -u); do cat ../../corpora/SNACKKSS/$pert/human/dee2/${sample}_${targ}.txt | awk 'BEGIN {FS = "\t"} {gsub("\\..*", "", $1); print $1 "\t" $2}' | sort -k1,1 | join -t$'\t' -1 2 -2 1 <(zcat ../../corpora/entrez/gene2ensembl.gz | awk '$1 == '$speciesid | cut -f3,5 | awk 'BEGIN {FS = "\t"} $2 != "-" {gsub("\\..*", "", $2); print $1 "\t" $2}' | sort -k2,2) - | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat $pert/average_z/$targ.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3)^2}'; done
) | sort -k1,1 | awk 'BEGIN {FS = "\t"; gene=""; t = 0; n = 0} {if(gene != $1 && gene != ""){print gene "\t" sqrt(t / n); t = 0; n = 0} gene = $1; t += $2; n += 1} END {if(gene != ""){print gene "\t" sqrt(t / n)}}' > $pert/stdev_z/$targ.txt
cat $pert/average_z/$targ.txt | sort -k1,1 | join -t$'\t' - <(cat $pert/stdev_z/$targ.txt | sort -k1,1) | awk 'BEGIN {FS = "\t"} {if($1 == 0 || $3 == 0) {print $1 "\t0"} else{print $1 "\t" $2 / $3}}' | awk '$2 != 0' > $pert/nested_z/$targ.txt
rm $pert/average_z/$targ.txt $pert/stdev_z/$targ.txt) &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm $(wc -l $pert/nested_z/* | awk '$1 == 0 {print $2}')

#Make a separate nested_z directory containing only the genes registered as modulators
mkdir gene/mod_nested_z
for gene in $(ls gene/nested_z/ | cut -d. -f1 | sort -u | comm -12 - <(cat ../../corpora/reactome/reactome_entrez.txt | cut -f1 | sort -u)); do cp gene/nested_z/$gene.txt gene/mod_nested_z/$gene.txt; done

#Wait for the dependencies from the default pipeline...
while [ $(ls ../default | grep f1_matches | wc -l) -lt 1 ]; do sleep 1; done
#Match signatures
mkdir f1_matches
mkdir f1_matches/drug f1_matches/gene
bash ../../src/match_signatures.sh ../default/drug/nested_z/ gene/nested_z f1_matches/drug &
bash ../../src/match_signatures.sh ../default/gene/mod_nested_z gene/nested_z f1_matches/gene &
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done

#Convert the targets to gene symbols so you can link them to ARCHS4's correlations
mkdir symbol_target_f1_matches
for pert in gene drug; do
mkdir symbol_target_f1_matches/$pert
for file in $(ls f1_matches/$pert); do
cat f1_matches/$pert/$file  | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -k2,2) - | awk 'BEGIN {FS = "\t"} {print $3 "\t" $2 "\t" $4}' | sort -u > symbol_target_f1_matches/$pert/$file
done
done

stage=f1_matches
mkdir loo_$stage
mkdir loo_$stage/drug
bash ../../src/loo.sh $stage/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_$stage/drug/pos.txt &
bash ../../src/loo.sh $stage/drug ../../corpora/dgidb/mod_to_entrez.txt '>' '-' > loo_$stage/drug/neg.txt &
mkdir loo_$stage/gene
bash ../../src/loo.sh $stage/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_$stage/gene/pos.txt &
bash ../../src/loo.sh $stage/gene ../../corpora/reactome/reactome_entrez.txt '<' '+' > loo_$stage/gene/neg.txt &
#Predict indirect relations
mkdir symbol_predictions
mkdir symbol_predictions/drug symbol_predictions/gene
bash ../../src/indirect_predictions.sh symbol_target_f1_matches/drug ../dgidb_targnames.txt ../../corpora/archs4/human_correlation_table.txt symbol_predictions/drug &
bash ../../src/indirect_predictions.sh symbol_target_f1_matches/gene ../reactome_targnames.txt ../../corpora/archs4/human_correlation_table.txt symbol_predictions/gene &
while [ $(jobs | grep indirect_predictions | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done

mkdir predictions
for pert in gene drug; do
mkdir predictions/$pert
for file in $(ls symbol_predictions/$pert/); do
cat symbol_predictions/$pert/$file | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat ../../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k1,1) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $4 "\t" $3}' | sort -u > predictions/$pert/$file
done
done

stage=predictions
#LOO cross-validation
mkdir loo_$stage
mkdir loo_$stage/drug
bash ../../src/loo.sh $stage/drug ../../corpora/dgidb/mod_to_entrez.txt '<' '-' > loo_$stage/drug/pos.txt &
bash ../../src/loo.sh $stage/drug ../../corpora/dgidb/mod_to_entrez.txt '>' '-' > loo_$stage/drug/neg.txt &
mkdir loo_$stage/gene
bash ../../src/loo.sh $stage/gene ../../corpora/reactome/reactome_entrez.txt '>' '+' > loo_$stage/gene/pos.txt &
bash ../../src/loo.sh $stage/gene ../../corpora/reactome/reactome_entrez.txt '<' '+' > loo_$stage/gene/neg.txt &
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

mkdir output_stats
(for db in archs4 recount3 dee2; do for species in human mouse; do for sgn in increased decreased; do echo ${db}_${species}_${sgn}; done; done; done | paste -sd$'\t' | awk '{print "#Threshold\t" $0}'
for i in $(seq 0 200); do for db in archs4 recount3 dee2; do for species in human mouse; do cat targetdiff/${species}_${db}.txt | awk 'BEGIN {FS = "\t"; p = 0; n = 0} sqrt($3^2) > '$i' {if($3 > 0){p++} else{n++}} END {print p "\t" n}'; done; done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'; done) > output_stats/target_differential_expression.txt
(for pert in CRISPR shRNA OE; do for meas in landmark bestinferred inferred; do for sgn in increased decreased; do echo ${pert}_${meas}_${sgn}; done; done; done | paste -sd$'\t' | awk '{print "#Threshold\t" $0}'
for i in $(seq 0 200); do for pert in xpr shrna oe; do for meas in landmark bestinferred inferred; do cat ../../ConnectivityMap/target_diff/${pert}_${meas}.txt | awk 'BEGIN {FS = "\t"; p = 0; n = 0} sqrt($2^2) > '$i' {if($2 > 0){p++} else{n++}} END {print p "\t" n}'; done; done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'; done) > output_stats/CMap_target_differential_expression.txt

