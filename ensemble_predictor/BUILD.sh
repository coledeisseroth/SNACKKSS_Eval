#Note that this part of the pipeline was not containerized.
#Find the optimal DEG thresholds for the signature-based predictors
cat ../SNACKKSS/output_stats/signature_based_predictor_logrank.txt | grep 'default\|mouse' | grep 'pos\|neg' | awk 'BEGIN {FS = "\t"} {champ = 6; champval=$6; for(i = 7; i <= 15; i++){if($i > champval){champ = i; champval = $i}} print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" (champ - 6)/10 "\t" champval}' > signature_based_optima.txt

#Since the evaluation of the CMap-based predictors limited the drugs to those in DGIdb, we need to recompute them.
mkdir ConnectivityMap
mkdir ConnectivityMap/compound_average_z ConnectivityMap/compound_nested_z
for gene in $(ls ../ConnectivityMap/compound_sample_zscores | cut -d. -f1 | sort -u | comm -12 - <(cat ../ConnectivityMap/landmark_genes.txt | sort -u)); do
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 30 ]; do jobs; sleep 1; done
(
zcat ../ConnectivityMap/compound_sample_zscores/$gene.txt | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" t / n; t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" t/n}' > ConnectivityMap/compound_average_z/$gene.txt
zcat ../ConnectivityMap/compound_sample_zscores/$gene.txt | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat ConnectivityMap/compound_average_z/$gene.txt | sort -k1,1) | awk '{print $1 "\t" ($2 - $3) ^ 2}' | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" sqrt(t / n); t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" sqrt(t/n)}' | join -t$'\t' - <(cat ConnectivityMap/compound_average_z/$gene.txt | sort -k1,1) | awk 'BEGIN {FS = "\t"} $2 != 0 {print $1 "\t" ($3 / $2)}' > ConnectivityMap/compound_nested_z/$gene.txt
rm ConnectivityMap/compound_average_z/$gene.txt) &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r ConnectivityMap/compound_average_z
mkdir ConnectivityMap/compound_nested_z_bytarget
for target in $(cat ../ConnectivityMap/id_mapping/compound_pcid_1to1.txt | cut -f1 | sort -u); do
targetpcid=$(cat ../ConnectivityMap/id_mapping/compound_pcid_1to1.txt | awk '$1 == "'$target'"' | cut -f2 | head -1)
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 30 ]; do jobs; sleep 1; done
for gene in $(ls ConnectivityMap/compound_nested_z | cut -d. -f1); do cat ConnectivityMap/compound_nested_z/$gene.txt | awk 'BEGIN {FS = "\t"} {x = "'$target'"; gsub("#", " ", x)} $1 == x {print "'$gene'\t" $2}'; done > ConnectivityMap/compound_nested_z_bytarget/$targetpcid.txt &
done
while [ $(jobs | grep 'Running\|Done' | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r ConnectivityMap/compound_nested_z
rm $(wc -l ConnectivityMap/compound_nested_z_bytarget/* | awk '$1 == 0 {print $2}')

mkdir SNACKKSS
for db in SNACKKSS ConnectivityMap; do
for perm in default mouse; do
species=human
if [ $(echo $perm | grep mouse | wc -l) -gt 0 ]; then species=mouse; fi
if [ $(echo $perm $db | grep ConnectivityMap | grep mouse | wc -l) -gt 0 ]; then continue; fi
mkdir $db/$species
pert=drug
mkdir $db/$species/$pert/
for stage in f1_matches predictions; do
outfolder=f1_matches
if [ $(echo $stage | grep predictions | wc -l) -gt 0 ]; then outfolder=pre_predictions; fi
mkdir $db/$species/$pert/$outfolder
for sign in pos neg; do
mkdir $db/$species/$pert/$outfolder/$sign
thresh=$(cat signature_based_optima.txt | awk '$1 == "'$db'" && $2 == "'$perm'" && $3 == "'$pert'" && $4 == "'$stage'" && $5 == "'$sign'" {print $6}')
modz=../SNACKKSS/$perm/$pert/nested_z
if [ $(echo $db $pert | grep ConnectivityMap | grep drug | wc -l) -gt 0 ]; then modz=ConnectivityMap/compound_nested_z_bytarget; fi
if [ $(echo $db $pert | grep ConnectivityMap | grep gene | wc -l) -gt 0 ]; then modz=../ConnectivityMap/default/kokd_nested_z_bytarget; fi
targz=../SNACKKSS/$perm/gene/nested_z
if [ $(echo $db | grep ConnectivityMap | wc -l) -gt 0 ]; then targz=../ConnectivityMap/default/kokd_nested_z_bytarget; fi
for targ in $(ls $targz | cut -d. -f1 | sort -u); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
for mod in $(ls $modz | cut -d. -f1 | sort -u); do
cat $modz/$mod.txt | awk 'sqrt($2^2) > '$thresh | sort -k1,1 | join -t$'\t' -a 1 -a 2 -o auto -e 0 - <(cat $targz/$targ.txt | awk 'sqrt($2^2) > '$thresh | sort -k1,1) | awk 'BEGIN {FS = "\t"; ptp = 0; pfp = 0; pfn = 0; ntp = 0; nfp = 0; nfn = 0} {if(sqrt($3^2) <= '$thresh' && sqrt($2^2) <= '$thresh'){next} else if(sqrt($3^2) <= '$thresh'){pfp++; nfp++} else if(sqrt($2^2) <= '$thresh'){pfn++; nfn++} else if($2 * $3 > 0){ptp++; nfp++} else if($2 * $3 < 0){ntp++; pfp++}} END {pprec = ptp / (ptp+pfp+1); prec = ptp / (ptp+pfn+1); nprec = ntp / (ntp+nfp+1); nrec = ntp / (ntp+nfn+1); pf1 = 3 * pprec * prec / (pprec + prec+1); nf1 = 3 * nprec * nrec / (nprec + nrec+1); print "'$mod'\t'$targ'\t" ptp "\t" pfp "\t" pfn "\t" ntp "\t" nfp "\t" nfn "\t" pf1 "\t" nf1 "\t" (pf1-nf1)*2*sqrt((pf1-nf1)^2)/(pf1+nf1+1)}' | cut -f1,2,11 | awk '$3 != 0'
done > $db/$species/$pert/$outfolder/$sign/$targ.txt &
done
done
done
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

#Make fast reference files for easy ARCHS4-linking
for species in human mouse; do ls SNACKKSS/$species/drug/pre_predictions/* | grep .txt | cut -d. -f1 | sort -u | join -t$'\t' -1 1 -2 2 - <(cat ../corpora/archs4/${species}_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k2,2) | cut -f2 | sort -u | awk '{print "#GENE#" $1 "#GENE#"}' | sort -u | grep -wf - <(cat ../corpora/archs4/${species}_correlation_table.txt | awk '{print "#GENE#" $1 "#GENE#\t" $0}') | cut -f2- | sort -u | sort -k1,1 > SNACKKSS/shortened_${species}_correlation_table.txt; done
ls ConnectivityMap/human/drug/pre_predictions/* | rev | cut -d. -f2- | rev | sort -u | awk '{print "#GENE#" $0 "#GENE#"}' | sort -u | grep -wf - <(cat ../corpora/archs4/human_correlation_table.txt | awk 'BEGIN {FS = "\t"} {print "#GENE#" $1 "#GENE#\t" $0}') | cut -f2- | sort -u | sort -k1,1 > ConnectivityMap/shortened_human_correlation_table.txt

for db in SNACKKSS ConnectivityMap; do
mkdir $db/correlations
for pair in $(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f1,3 | sed 's/\t/_/g' | sort -u); do
column=$(echo $pair | cut -d_ -f1)
entrez=$(echo $pair | cut -d_ -f2)
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
cat $db/shortened_human_correlation_table.txt | cut -f1,$column > $db/correlations/$entrez.txt &
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

#SNACKKSS drugs
for sign in pos neg; do
mkdir -p SNACKKSS/human/drug/prepreds_quickref/$sign/
for mod in $(ls ../SNACKKSS/default/drug/nested_z/ | cut -d. -f1 | sort -u); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
cat SNACKKSS/human/drug/pre_predictions/$sign/* | awk '$1 == "'$mod'"' | cut -f2- | sort -k1,1 | join -t$'\t' -1 2 -2 1 <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k2,2) - | cut -f2- | sort -u | sort -k1,1 > SNACKKSS/human/drug/prepreds_quickref/$sign/$mod.txt &
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

#CMap drugs
for sign in pos neg; do
mkdir -p ConnectivityMap/human/drug/prepreds_quickref/$sign/
for mod in $(ls ConnectivityMap/compound_nested_z_bytarget/ | cut -d. -f1 | sort -u); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
cat ConnectivityMap/human/drug/pre_predictions/pos/* | awk '$1 == "'$mod'"' | cut -f2- | sort -u | sort -k1,1 | join -t$'\t' - <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2 | sort -u) > ConnectivityMap/human/drug/prepreds_quickref/$sign/$mod.txt &
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

for db in SNACKKSS ConnectivityMap; do
mkdir $db/human/drug/predictions
for sign in pos neg; do
mkdir $db/human/drug/predictions/$sign
for targ in $(ls $db/correlations | cut -d. -f1 | sort -u); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
for mod in $(ls $db/human/drug/prepreds_quickref/$sign/ | rev | cut -d. -f2- | rev | sort -u); do
cat $db/correlations/$targ.txt | join -t$'\t' - <(cat $db/human/drug/prepreds_quickref/$sign/$mod.txt) | cut -f2- | awk 'BEGIN {FS = "\t"; p = 0; n = 0} $1 != 0 && $2 != 0 {L = $1 * $2 / (sqrt($1^2) + sqrt($2^2)); if(L > 0){p += L} else{n -= L}} END {if(p - n != 0){print "'$mod'\t'$targ'\t"(p - n) * sqrt((p-n)^2) / (p+n)}}'
done > $db/human/drug/predictions/$sign/$targ.txt &
done
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

db=SNACKKSS
for sign in pos neg; do
comp='<'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='>'; fi
optimum=$(cat signature_based_optima.txt | awk '$1 == "'$db'" && $2 == "default" && $3 == "drug" && $4 == "predictions" && $5 == "'$sign'"' | cut -f6 | sort -u | head -1)
cat ../$db/default/predictions/drug/$optimum.txt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat ../corpora/dgidb/mod_to_entrez.txt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $1 '$comp' 0 {print (0.5 - (0.5*$1*$2/sqrt($1^2))) "\t" sqrt($1^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != int($2*10000)/10000){print cur "\t" p /(p+n+1)} cur = int($2*10000)/10000; if($1 > 0){p++} else{n++}} END {print "0\t" p/(p+n+1)}' | sort -k1,1g -k2,2gr | awk 'BEGIN {FS = "\t"; cur = 0} $2 > cur{print; cur = $2}' > $db/${sign}_human_drug_scoretable.txt
done

db=ConnectivityMap
for sign in pos neg; do
comp='<'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='>'; fi
optimum=$(cat signature_based_optima.txt | awk '$1 == "'$db'" && $2 == "default" && $3 == "drug" && $4 == "predictions" && $5 == "'$sign'"' | cut -f6 | sort -u | head -1)
cat ../ConnectivityMap/default/predictions/drug/$optimum.txt | sort -t$'\t' -k2,2 | join -t$'\t' -1 1 -2 2 <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k1,1) - | cut -f2- | sort -t$'\t' -k2,2 | join -t$'\t' -1 1 -2 2 <(cat ../ConnectivityMap/id_mapping/compound_pcid_1to1.txt | sort -t$'\t' -k1,1) - | cut -f2- | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat ../corpora/dgidb/mod_to_entrez.txt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $1 '$comp' 0 {print (0.5 - (0.5*$1*$2/sqrt($1^2))) "\t" sqrt($1^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != int($2*10000)/10000){print cur "\t" p /(p+n+1)} cur = int($2*10000)/10000; if($1 > 0){p++} else{n++}} END {print "0\t" p/(p+n+1)}' | sort -k1,1g -k2,2gr | awk 'BEGIN {FS = "\t"; cur = 0} $2 > cur{print; cur = $2}' > $db/${sign}_human_drug_scoretable.txt
done

for db in SNACKKSS ConnectivityMap; do
mkdir $db/human/drug/predictions/both
for file in $(ls $db/human/drug/predictions/pos); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
cat $db/human/drug/predictions/pos/$file | sort -k1,1 | join -t$'\t' - <(cat $db/human/drug/predictions/neg/$file | sort -k1,1) | cut -f-3,5 | awk 'BEGIN {FS = "\t"} {if($3 * $4 <= 0){next} if($3 < 0){print $1 "\t" $2 "\t" $3} else{print $1 "\t" $2 "\t" $4}}' > $db/human/drug/predictions/both/$file &
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

for db in SNACKKSS ConnectivityMap; do
for sign in pos neg; do
comp='<'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='>'; fi
mkdir $db/human/drug/predictions/${sign}_estimated
for file in $(ls $db/human/drug/predictions/both/); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 1; done
cat $db/human/drug/predictions/both/$file | awk 'BEGIN {FS = "\t"} $3 '$comp' 0 {print ".\t" $0}' | join -t$'\t' - <(cat $db/${sign}_human_drug_scoretable.txt | awk '{print ".\t" $0}') | cut -f2- | awk 'sqrt($3^2) > $4' | sort -k5,5gr | sort -k1,1 -k2,2 -u | cut -f1,2,3,5 > $db/human/drug/predictions/${sign}_estimated/$file &
done
done
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

cd PARMESAN
bash BUILD.sh
cd ../Pubtator3
bash BUILD.sh
cd ..

mkdir aggregate_preds
for gene in $((ls SNACKKSS/human/drug/predictions/*_estimated/ | grep .txt | cut -d. -f1 | sort -u; cat PARMESAN/*_consensus_preds.txt PubTator3/pos_consensus_preds.txt | cut -f2 | sort -u; ls PARMESAN/*_indirect_preds/ PubTator3/*_indirect_preds | grep .txt | cut -d. -f1 | sort -u; ls PARMESAN/*_pa4_preds PubTator3/*_p3a4_preds | grep .txt | cut -d. -f1 | sort -u) | sort -u); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 0.1; done
cat SNACKKSS/human/drug/predictions/*_estimated/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1 | join -t$'\t' -a 1 -a 2 -o auto -e 0 - <(cat PARMESAN/*_consensus_preds.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} $2 == "'$gene'" {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PARMESAN/*_indirect_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PARMESAN/*_pa4_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PubTator3/*_consensus_preds.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} $2 == "'$gene'" {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PubTator3/*_indirect_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PubTator3/*_p3a4_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | sed 's/_/\t/g' > aggregate_preds/$gene.txt &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

zcat ../corpora/entrez/gene_info.gz | awk '$1 == 9606' | cut -f2,3 | sed 's/ //g' | sort -k2,2 | sort -k1,1 -u > entrez_primary_name.txt

touch all_pcids.txt
for file in $(ls aggregate_preds); do
(cat aggregate_preds/$file | cut -f1 | sort -u; cat all_pcids.txt) | sort -u > tmp; mv tmp all_pcids.txt
done

for file in $(ls ../corpora/pubchem/split_100K_clean); do cat all_pcids.txt | sort -k1,1 | join -t$'\t' - <(cat ../corpora/pubchem/split_100K_clean/$file | awk '{print $1 "\t" toupper($2) "\t" length($2)}' | sort -t$'\t' -k3,3gr | sort -t$'\t' -k1,1 -u); done | sort -k3,3gr | sort -k1,1 -u | cut -f-2 > pcid_to_longest_name.txt
for file in $(ls ../corpora/pubchem/split_100K_clean); do cat all_pcids.txt | sort -k1,1 | join -t$'\t' - <(cat ../corpora/pubchem/split_100K_clean/$file | awk '{print $1 "\t" toupper($2) "\t" length($2)}' | sort -t$'\t' -k3,3g | sort -t$'\t' -k1,1 -u); done | sort -k3,3g | sort -k1,1 -u | cut -f-2 > pcid_to_shortest_name.txt

#This is the final output file for the ensemble of predictors.
mkdir ensemble_predictions
for file in $(ls aggregate_preds); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 0.1; done
(echo $'Drug PubChem ID\tDrug name\tGene Entrez ID\tGene symbol\tSA4 score\tSA4 estimated accuracy\tPARMESAN consensus score\tPARMESAN consensus estimated accuracy\tPARMESAN indirect score\tPARMESAN indirect estimated accuracy\tPA4 score\tPA4 estimated accuracy\tPubTator3 consensus score\tPubTator3 consensus estimated accuracy\tPubTator3 indirect score\tPubTator3 indirect estimated accuracy\tP3A4 score\tP3A4 estimated accuracy\tMost confidently predicted direction\tBest estimated accuracy'; cat aggregate_preds/$file | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat entrez_primary_name.txt | sort -k1,1) - | sort -t$'\t' -k3,3 | join -t$'\t' -1 1 -2 3 <(cat pcid_to_longest_name.txt | sort -t$'\t' -k1,1) - | awk 'BEGIN {FS = "\t"} {champindex = 5; champacc = $6; for(i=6; i <= NF; i += 2){if($i > champacc){champacc=$i; champindex=(i-1)}} if($champindex == 0){next} sign=($champindex / sqrt(($champindex)^2)); if(champindex < 8){sign = sign * -1} print $0 "\t" sign "\t" champacc}' | sort -t$'\t' -k22,22gr) > ensemble_predictions/$file &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

tar -czf ensemble_predictions.tar.gz ensemble_predictions/

#Also generate this dataset with CMA4 included.
mkdir aggregate_preds_with_cma4
for gene in $((ls SNACKKSS/human/drug/predictions/*_estimated/ ConnectivityMap/human/drug/predictions/*_estimated/ | grep .txt | cut -d. -f1 | sort -u; cat PARMESAN/*_consensus_preds.txt PubTator3/pos_consensus_preds.txt | cut -f2 | sort -u; ls PARMESAN/*_indirect_preds/ PubTator3/*_indirect_preds | grep .txt | cut -d. -f1 | sort -u; ls PARMESAN/*_pa4_preds PubTator3/*_p3a4_preds | grep .txt | cut -d. -f1 | sort -u) | sort -u); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 0.1; done
cat SNACKKSS/human/drug/predictions/*_estimated/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1 | join -t$'\t' -a 1 -a 2 -o auto -e 0 - <(cat ConnectivityMap/human/drug/predictions/*_estimated/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a 1 -a 2 -o auto -e 0 - <(cat PARMESAN/*_consensus_preds.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} $2 == "'$gene'" {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PARMESAN/*_indirect_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PARMESAN/*_pa4_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PubTator3/*_consensus_preds.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} $2 == "'$gene'" {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PubTator3/*_indirect_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | join -t$'\t' -a1 -a2 -o auto -e 0 - <(cat PubTator3/*_p3a4_preds/$gene.txt | awk 'BEGIN {FS = "\t"; print ".\t.\t."} {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | sed 's/_/\t/g' > aggregate_preds_with_cma4/$gene.txt &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

touch all_pcids_with_cma4.txt
for file in $(ls aggregate_preds_with_cma4); do
(cat aggregate_preds_with_cma4/$file | cut -f1 | sort -u; cat all_pcids_with_cma4.txt) | sort -u > tmp; mv tmp all_pcids_with_cma4.txt
done

for file in $(ls ../corpora/pubchem/split_100K_clean); do cat all_pcids_with_cma4.txt | sort -k1,1 | join -t$'\t' - <(cat ../corpora/pubchem/split_100K_clean/$file | awk '{print $1 "\t" toupper($2) "\t" length($2)}' | sort -t$'\t' -k3,3gr | sort -t$'\t' -k1,1 -u); done | sort -k3,3gr | sort -k1,1 -u | cut -f-2 > pcid_to_longest_name_with_cma4.txt
for file in $(ls ../corpora/pubchem/split_100K_clean); do cat all_pcids_with_cma4.txt | sort -k1,1 | join -t$'\t' - <(cat ../corpora/pubchem/split_100K_clean/$file | awk '{print $1 "\t" toupper($2) "\t" length($2)}' | sort -t$'\t' -k3,3g | sort -t$'\t' -k1,1 -u); done | sort -k3,3g | sort -k1,1 -u | cut -f-2 > pcid_to_shortest_name_with_cma4.txt

#This is the final output file for the ensemble of predictors, including CMA4.
mkdir ensemble_predictions_with_cma4
for file in $(ls aggregate_preds_with_cma4); do
while [ $(jobs | grep Running | wc -l) -gt 30 ]; do jobs; sleep 0.1; done
(echo $'Drug PubChem ID\tDrug name\tGene Entrez ID\tGene symbol\tSA4 score\tSA4 estimated accuracy\tCMA4 score\tCMA4 estimated accuracy\tPARMESAN consensus score\tPARMESAN consensus estimated accuracy\tPARMESAN indirect score\tPARMESAN indirect estimated accuracy\tPA4 score\tPA4 estimated accuracy\tPubTator3 consensus score\tPubTator3 consensus estimated accuracy\tPubTator3 indirect score\tPubTator3 indirect estimated accuracy\tP3A4 score\tP3A4 estimated accuracy\tMost confidently predicted direction\tBest estimated accuracy'; cat aggregate_preds_with_cma4/$file | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat entrez_primary_name.txt | sort -k1,1) - | sort -t$'\t' -k3,3 | join -t$'\t' -1 1 -2 3 <(cat pcid_to_longest_name_with_cma4.txt | sort -t$'\t' -k1,1) - | awk 'BEGIN {FS = "\t"} {champindex = 5; champacc = $6; for(i=6; i <= NF; i += 2){if($i > champacc){champacc=$i; champindex=(i-1)}} if($champindex == 0){next} sign=($champindex / sqrt(($champindex)^2)); if(champindex < 8){sign = sign * -1} print $0 "\t" sign "\t" champacc}' | sort -t$'\t' -k22,22gr) > ensemble_predictions_with_cma4/$file &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done
tar -czf ensemble_predictions_with_cma4.tar.gz ensemble_predictions_with_cma4/

