#For indirect predictions, gather the relationships that you can actually test
cat ../corpora/reactome/reactome_entrez.txt | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k2,2) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $4 "\t" $3}' | sort -u > reactome_targnames.txt
cat ../corpora/dgidb/mod_to_entrez.txt | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -t$'\t' -k2,2) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $4 "\t" $3}' | sort -u > dgidb_targnames.txt

#Run each permutation of SNACKKSS' prediction pipeline
cd default
bash BUILD.sh &
cd ../mouse
bash BUILD.sh &
cd ../targdown
bash BUILD.sh &
cd ../archs4
bash BUILD.sh &
cd ..
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

mkdir output_stats
#Test the accuracy of the ARCHS4 correlations...
(for species in Human Mouse; do for sign in positive negative; do for res in true false; do echo ${species} ${res} ${sign}; done; done; done | paste -sd$'\t' | awk '{print "#Quantile\t" $0}'
for i in $(seq 0 99 | awk '{print $1 / 100}'); do
for species in human mouse; do
for sign in pos neg; do
comp='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='<'; fi
cat ../correlations/${species}_archs4_correlation_preds.txt | awk '$3 '$comp' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat ../corpora/reactome/reactome_entrez.txt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5+($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $2){print cur "\t" p "\t" n} cur = $2; if($1 == 1){p++} else{n++}} END {print cur "\t" p "\t" n}' | sort -k2,2gr -k3,3gr | awk '{if(NR == 1){count=$2+$3} print (1-(($2+$3)/count)) "\t" $2 "\t" $3}' | awk '$1 > '$i | sort -k1,1g | head -1 | cut -f2,3
done
done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'
done) > output_stats/A4C_accuracy.txt

#Test the accuracy of the consensuses from PARMESAN and PubTator3
(for pert in Gene Drug; do for sign in positive negative; do for res in true false; do echo ${pert} ${res} ${sign}; done; done; done | paste -sd$'\t' | awk '{print "#Quantile\t" $0}'
for i in $(seq 0 99 | awk '{print $1 / 100}'); do
for pert in gene drug; do
gt=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then gt=../corpora/dgidb/mod_to_entrez.txt; fi
for sign in pos neg; do
comp='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='<'; fi
cat ../corpora/PARMESAN/bulk_download/${pert}_consensus.txt | cut -f-3 | awk '$3 '$comp' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5+($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $2){print cur "\t" p "\t" n} cur = $2; if($1 == 1){p++} else{n++}} END {print cur "\t" p "\t" n}' | sort -k2,2gr -k3,3gr | awk '{if(NR == 1){count=$2+$3} print (1-(($2+$3)/count)) "\t" $2 "\t" $3}' | awk '$1 > '$i | sort -k1,1g | head -1 | cut -f2,3
done
done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'
done) > output_stats/PARMESAN_consensus_accuracy.txt
(for pert in Gene Drug; do for sign in positive negative; do for res in true false; do echo ${pert} ${res} ${sign}; done; done; done | paste -sd$'\t' | awk '{print "#Quantile\t" $0}'
for i in $(seq 0 100 | awk '{print $1 / 100}'); do
for pert in gene drug; do
gt=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then gt=../corpora/dgidb/mod_to_entrez.txt; fi
for sign in pos neg; do
comp='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='<'; fi
cat ../corpora/pubtator3/$pert/consensus_directionality.txt | cut -f-3 | awk '$3 '$comp' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5+($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $2){print cur "\t" p "\t" n} cur = $2; if($1 == 1){p++} else{n++}} END {print cur "\t" p "\t" n}' | sort -k2,2gr -k3,3gr | awk '{if(NR == 1){count=$2+$3} print (1-(($2+$3)/count)) "\t" $2 "\t" $3}' | awk '$1 > '$i | sort -k1,1g | head -1 | cut -f2,3
done
done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'
done) > output_stats/PubTator3_consensus_accuracy.txt

#Test the accuracy of the predictions from PARMESAN and PubTator3
for db in PARMESAN PubTator3; do
for preds in hypotheses archs4_predictions; do
(for pert in Gene Drug; do for sign in positive negative; do for res in true false; do echo ${pert} ${res} ${sign}; done; done; done | paste -sd$'\t' | awk '{print "#Quantile\t" $0}'
for i in $(seq 0 99 | awk '{print $1 / 100}'); do
for pert in gene drug; do
gt=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then gt=../corpora/dgidb/mod_to_entrez.txt; fi
for sign in pos neg; do
comp='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then comp='<'; fi
cat ../literature/$db/${pert}_${preds}.txt | cut -f-3 | awk '$3 '$comp' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5+($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $2){print cur "\t" p "\t" n} cur = $2; if($1 == 1){p++} else{n++}} END {print cur "\t" p "\t" n}' | sort -k2,2gr -k3,3gr | awk '{if(NR == 1){count=$2+$3} print (1-(($2+$3)/count)) "\t" $2 "\t" $3}' | awk '$1 > '$i | sort -k1,1g | head -1 | cut -f2,3
done
done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'
done) > output_stats/${db}_${preds}_accuracy.txt
done
done

#Test the accuracy of SNACKKSS- and CMap-based predictions.
for cohort in ConnectivityMap.default.inferred.mcf7.oe_corrected.shrna_only SNACKKSS.default.archs4.mouse.targdown; do
db=$(echo $cohort | cut -d. -f1)
for perm in $(echo $cohort | cut -d. -f2- | sed 's/\./\t/g'); do
for stage in f1_matches predictions; do
(for pert in Gene Drug; do for sign in positive negative; do for res in true false; do echo ${pert} ${res} ${sign}; done; done; done | paste -sd$'\t' | awk '{print "#Quantile\t" $0}'
for i in $(seq 0 99 | awk '{print $1 / 100}'); do
for pert in gene drug; do
gt=../corpora/reactome/reactome_entrez.txt
sgn='+'
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then gt=../corpora/dgidb/mod_to_entrez.txt; sgn='-'; fi
for sign in pos neg; do
comp='>'
if [ $(echo $sign $pert | grep neg | grep gene | wc -l) -gt 0 ]; then comp='<'; fi
if [ $(echo $sign $pert | grep pos | grep drug | wc -l) -gt 0 ]; then comp='<'; fi
cat ../$db/$perm/loo_${stage}/$pert/$sign.txt | cut -f1,3 | awk '$2 '$comp' 0' | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5 '$sgn' ($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}' | sort -k2,2gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $2){print cur "\t" p "\t" n} cur = $2; if($1 == 1){p++} else{n++}} END {print cur "\t" p "\t" n}' | sort -k2,2gr -k3,3gr | awk '{if(NR == 1){count=$2+$3} print (1-(($2+$3)/count)) "\t" $2 "\t" $3}' | awk 'BEGIN {print "1\t0\t0"} $1 > '$i | sort -k1,1g | head -1 | cut -f2,3
done
done | paste -sd$'\t' | awk '{print "'$i'\t" $0}'
done) > output_stats/${db}_${perm}_${stage}_accuracy.txt
done
done
done

#Plot accuracy against coverage for all predictors
(for file in $(ls output_stats | grep _accuracy.txt); do for col in $(seq $(cat output_stats/$file | head -1 | awk 'BEGIN {FS = "\t"}{print int(NF / 2)}') | awk '{print $1*2}'); do head -1 output_stats/$file | cut -f$col | awk '{print "'$file' "$0}' | sed 's/_accuracy.txt//g' | sed 's/ true//g' | sed 's/Gene/gene/g' | sed 's/Drug/drug/g' | sed 's/_/ /g'; done; done | paste -sd$'\t' | awk '{print "\t" $0}'; for acc in $(seq 0 999 | awk '{print $1 / 1000}'); do (echo $acc; for file in $(ls output_stats | grep _accuracy.txt); do for col in $(seq $(cat output_stats/$file | head -1 | awk 'BEGIN {FS = "\t"}{print int(NF / 2)}') | awk '{print $1*2}'); do cat output_stats/$file | cut -f$col,$(echo $col | awk '{print $1 + 1}') | awk 'BEGIN {print 0} $1 / ($1+$2+1) > '$acc | cut -f1 | sort -gr | head -1; done; done) | paste -sd$'\t'; done) > output_stats/accuracy_vs_coverage.txt

#Get the logrank test statistics of the literature- and ARCHS4-correlation-based predictions
for pair in $(echo 'PARMESAN_gene_consensus:../corpora/PARMESAN/bulk_download/gene_consensus.txt PARMESAN_drug_consensus:../corpora/PARMESAN/bulk_download/drug_consensus.txt PARMESAN_gene_hypotheses:../literature/PARMESAN/gene_hypotheses.txt PARMESAN_drug_hypotheses:../literature/PARMESAN/drug_hypotheses.txt PARMESAN_gene_ARCHS4_linked_hypotheses:../literature/PARMESAN/gene_archs4_predictions.txt PARMESAN_drug_ARCHS4_linked_hypotheses:../literature/PARMESAN/drug_archs4_predictions.txt PubTator3_gene_consensus:../corpora/pubtator3/gene/consensus_directionality.txt PubTator3_drug_consensus:../corpora/pubtator3/drug/consensus_directionality.txt PubTator3_gene_hypotheses:../literature/PubTator3/gene_hypotheses.txt PubTator3_drug_hypotheses:../literature/PubTator3/drug_hypotheses.txt PubTator3_gene_ARCHS4_linked_hypotheses:../literature/PubTator3/gene_archs4_predictions.txt PubTator3_drug_ARCHS4_linked_hypotheses:../literature/PubTator3/drug_archs4_predictions.txt ARCHS4_human_gene_correlations:../correlations/human_archs4_correlation_preds.txt ARCHS4_mouse_gene_correlations:../correlations/mouse_archs4_correlation_preds.txt'); do
label=$(echo $pair | cut -d':' -f1)
file=$(echo $pair | cut -d':' -f2)
gt=../corpora/reactome/reactome_entrez.txt
if [ $(echo $label | grep drug | wc -l) -gt 0 ]; then gt=../corpora/dgidb/mod_to_entrez.txt; fi
for sign in positive negative; do
comp='>'
if [ $(echo $sign | grep negative | wc -l) -gt 0 ]; then comp='<'; fi
python3 ../src/logrank.py <(cat $file | grep -v '#' | grep -v nan | sed 's/_/\t/g' | cut -f-3 | awk 'BEGIN {FS = "\t"} $3 '$comp' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} {print 0.5 + (0.5 * $1 * $2 / sqrt($1^2)) "\t" sqrt($1^2)}') | awk '{print "'$label'\t'$sign'\t" $0}'
done
done > output_stats/literature_archs4_predictor_logrank.txt

#Get the logrank test statistics of the signature-based predictions
(echo $'Database\tModification\tRegulator type\tPrediction stage\tPositive/negative\t'$(seq 0 9 | awk '{print $1 / 10}' | paste -sd$'_')$'\tLOO statistic\tLOO pvalue' | sed 's/_/\t/g'
for pair in ConnectivityMap_default ConnectivityMap_mcf7 ConnectivityMap_shrna_only ConnectivityMap_inferred ConnectivityMap_oe_corrected SNACKKSS_default SNACKKSS_archs4 SNACKKSS_mouse SNACKKSS_targdown; do
db=$(echo $pair | cut -d_ -f1)
perm=$(echo $pair | cut -d_ -f2-)
for pert in gene drug; do
gt=../corpora/reactome/reactome_entrez.txt
sgn='+'
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then gt=../corpora/dgidb/mod_to_entrez.txt; sgn='-'; fi
for stage in f1_matches predictions; do
untrainedstage=$stage
if [ $(echo $db | grep ConnectivityMap | wc -l) -gt 0 ]; then untrainedstage=id_${stage}; fi
if [ $(echo $perm | grep mouse | wc -l) -gt 0 ]; then untrainedstage=human_${stage}; fi
for sign in all pos neg; do
comp='>'
if [ $(echo $sign $pert | grep neg | grep gene | wc -l) -gt 0 ]; then comp='<'; fi
if [ $(echo $sign $pert | grep pos | grep drug | wc -l) -gt 0 ]; then comp='<'; fi
if [ $(echo $sign | grep all | wc -l) -gt 0 ]; then comp='!='; fi
(echo $db$'\t'$perm$'\t'$pert$'\t'$stage$'\t'$sign
for thresh in $(seq 0 9 | awk '{print $1 / 10}'); do
python3 ../src/logrank.py <(cat ../$db/$perm/$untrainedstage/$pert/$thresh.txt | grep -v nan | grep -v '#' | awk '$3 '$comp' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5 '$sgn' ($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}') | cut -f1
done
if [ $(echo $sign | grep all | wc -l) -lt 1 ]; then
python3 ../src/logrank.py <(cat ../$db/$perm/loo_${stage}/$pert/$sign.txt | grep -v nan | grep -v '#' | cut -f1,3 | awk '$2 '$comp' 0' | sort -k1,1 | join -t$'\t' - <(cat ../$db/$perm/loo_$stage/$pert/pos.txt | cut -f1,3 | sort -k1,1 | join -t$'\t' - <(cat ../$db/$perm/loo_$stage/$pert/neg.txt | cut -f1,3 | sort -k1,1) | awk '$2 * $3 > 0' | cut -f1 | sort -u) | sort -k1,1 | join -t$'\t' - <(cat $gt | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk '{print (0.5 '$sgn' ($2*$3*0.5/sqrt($2^2))) "\t" sqrt($2^2)}')
fi) | paste -sd$'\t'
done
done
done
done) > output_stats/signature_based_predictor_logrank.txt

#Count CMap mentions of C-646 vs. C646
cat ../ConnectivityMap/sample_compound.txt | grep 'C646\|C-646' | sort -u | cut -f2 | sort | uniq -c | awk '{print $2 "\t" $1}' > output_stats/CMap_c646_mentions.txt

#Count CMap OE samples, and those that also have KO/KD data
(echo $'Total\t'$(cat ../ConnectivityMap/id_mapping/oe_entrez_1to1.txt | cut -f1 | sort -u | wc -l)
echo $'With KO/KD data\t'$(cat ../ConnectivityMap/id_mapping/oe_entrez_1to1.txt | cut -f1 | sort -u | comm -12 - <(cat ../ConnectivityMap/id_mapping/shrna_entrez_1to1.txt ../ConnectivityMap/id_mapping/xpr_entrez_1to1.txt | cut -f1 | sort -u) | wc -l)) > output_stats/CMap_OE_gene_coverage.txt

#Count the samples with increased/decreased target expression levels in SNACKKSS' curation
((echo Minimum expression z-score
for species in Human Mouse; do for db in ARCHS4 Recount3 DEE2; do for sign in increased deceased; do echo $species $db $sign; done; done; done) | paste -sd$'\t'
for i in $(seq 0 1000); do
(echo $i
for species in human mouse; do
for db in archs4 recount3 dee2; do
cat targdown/targetdiff/${species}_${db}.txt | awk 'BEGIN {FS = "\t"; p = 0; n = 0} sqrt($3^2) > '$i' {if($3 > 0){p++} else{n++}} END {print p "\t" n}'
done
done
) | paste -sd$'\t'
done) > output_stats/SNACKKSS_targetdiff.txt
Count the samples with increased/decreased target expression levels in CMap
((echo Minimum expression z-score
for measurement in Landmark Best-inferred Inferred; do for pert in knockout knockdown overexpression; do for sign in increased decreased; do echo $measurement $pert $sign; done; done; done) | paste -sd$'\t'
for i in $(seq 0 1000); do
(echo $i
for measurement in landmark bestinferred inferred; do
for pert in xpr shrna oe; do
cat ../ConnectivityMap/target_diff/${pert}_${measurement}.txt | awk 'BEGIN {FS = "\t"; p = 0; n = 0} sqrt($2^2) > '$i' {if($2 > 0){p++} else{n++}} END {print p "\t" n}'
done
done
) | paste -sd$'\t'
done) > output_stats/CMap_targetdiff.txt

#Get stats for one predicted relation, as an example
mod=532631
targ=2064
modz=default/drug/nested_z/
targz=default/gene/nested_z/
posthresh=$(cat default/loo_f1_matches/drug/pos.txt | grep -w ${mod}_${targ} | cut -f2 | sort -u | head -1)
negthresh=$(cat default/loo_f1_matches/drug/neg.txt | grep -w ${mod}_${targ} | cut -f2 | sort -u | head -1)
for thresh in $posthresh $negthresh; do
echo "DEG threshold: "$thresh
cat $modz/$mod.txt | awk 'sqrt($2^2) > '$thresh | sort -k1,1 | join -t$'\t' -a 1 -a 2 -o auto -e 0 - <(cat $targz/$targ.txt | awk 'sqrt($2^2) > '$thresh | sort -k1,1) | awk 'BEGIN {FS = "\t"; ptp = 0; pfp = 0; pfn = 0; ntp = 0; nfp = 0; nfn = 0} {if(sqrt($3^2) <= '$thresh' && sqrt($2^2) <= '$thresh'){next} else if(sqrt($3^2) <= '$thresh'){pfp++; nfp++} else if(sqrt($2^2) <= '$thresh'){pfn++; nfn++} else if($2 * $3 > 0){ptp++; nfp++} else if($2 * $3 < 0){ntp++; pfp++}} END {pprec = ptp / (ptp+pfp+1); prec = ptp / (ptp+pfn+1); nprec = ntp / (ntp+nfp+1); nrec = ntp / (ntp+nfn+1); pf1 = 3 * pprec * prec / (pprec + prec+1); nf1 = 3 * nprec * nrec / (nprec + nrec+1); print "Modifier: '$mod'\nTarget: '$targ'\nSupportive true positives: " ptp "\nSupportive false positives: " pfp "\nSupportive false negatives: " pfn "\nOpposing true positives: " ntp "\nOpposing false positives: " nfp "\nOpposing false negatives: " nfn "\nFalse positives: " (pfp - ntp) " = " (nfp - ptp) "\nSupportive precision: " pprec "\nSupportive recall: " prec "\nSupportive F1: " pf1 "\nOpposing precision: " nprec "\nOpposing recall: " nrec "\nOpposing F1: " nf1 "\nDF1: " (pf1-nf1)*2*sqrt((pf1-nf1)^2)/(pf1+nf1+1)}'
echo
done > output_stats/df1_example.txt


#Justify the top evaluated coexpression-linked inhibitory drug prediction from SNACKKSS
topresult=$(cat default/loo_predictions/drug/neg.txt | sort -k3,3gr | head -1 | sed 's/\t/_/g')
thresh=$(echo $topresult | cut -d_ -f3)
targ=$(echo $topresult | cut -d_ -f2)
mod=$(echo $topresult | cut -d_ -f1)
score=$(echo $topresult | cut -d_ -f4)
symbol=$(cat ../corpora/archs4/human_column_gene_entrez.txt | awk '$3 == "'$targ'"' | cut -f2 | sort -u | head -1)
(echo "Modifier: "$mod
echo "Target: "$targ" ("$symbol")"
echo "DEG threshold: "$thresh
echo "SA4 prediction score: "$score
echo $'Intermediate gene Entrez ID\tDF1 score, modifier to intermediate gene\tARCHS4 pearson correlation, intermediate to target\tLink score'
cat ../corpora/archs4/human_correlation_table.txt | cut -f1,$(cat ../corpora/archs4/human_column_gene_entrez.txt | awk '$2 == "'$symbol'"' | cut -f1 | sort -u | head -1) | sort -k1,1 | join -t$'\t' <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -k1,1) - | cut -f2- | sort -k1,1 | join -t$'\t' <(cat default/f1_matches/drug/$thresh.txt | awk '$1 == "'$mod'"' | cut -f2- | sort -k1,1) - | awk '$2 * $3 != 0 {print $0 "\t" $2 * $3 / (sqrt($2^2)+sqrt($3^2))}' | awk 'BEGIN {FS = "\t"} {print $0 "\t" sqrt($4^2)}' | sort -t$'\t' -k5,5gr | cut -f-4) > output_stats/prediction_justification.txt

#Ablation test
genepredfiles="../literature/PARMESAN/gene_loo_consensus.txt ../literature/PARMESAN/gene_loo_hypotheses.txt ../literature/PARMESAN/gene_loo_archs4_predictions.txt ../literature/PubTator3/gene_loo_consensus.txt ../literature/PubTator3/gene_loo_hypotheses.txt ../literature/PubTator3/gene_loo_archs4_predictions.txt ../correlations/human_archs4_loo_preds.txt ../correlations/mouse_archs4_loo_preds.txt ../ConnectivityMap/default/loo_prediction_accuracy_estimates/gene.txt ../SNACKKSS/default/loo_prediction_accuracy_estimates/gene.txt"
drugpredfiles=$(echo $genepredfiles | sed 's/ /\n/g' | grep -vw correlations | sed 's/gene/drug/g' | paste -sd' ')
for pert in gene drug; do
predfiles=$genepredfiles
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then predfiles=$drugpredfiles; fi
for sign in pos neg; do
sgn='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then sgn='<'; fi
(if [ $(echo $pert | grep gene | wc -l) -gt 0 ]; then echo $'Mimimum accuracy\tNothing\tPARMESAN consensus\tPARMESAN hypotheses\tPARMESAN ARCHS4-linked hypotheses\tPubTator3 consensuses\tPubTator3 hypotheses\tPubTator3 ARCHS4-linked hypotheses\tHuman ARCHS4 coexpression\tMouse ARCHS4 coexpression\tCMap ARCHS4-linked hypotheses\tSNACKKSS ARCHS4-linked hypotheses'
else echo $'Mimimum accuracy\tNothing\tPARMESAN consensus\tPARMESAN hypotheses\tPARMESAN ARCHS4-linked hypotheses\tPubTator3 consensuses\tPubTator3 hypotheses\tPubTator3 ARCHS4-linked hypotheses\tCMap ARCHS4-linked hypotheses\tSNACKKSS ARCHS4-linked hypotheses'
fi
for i in $(seq 0 999 | awk '{print $1 / 1000}'); do echo -n $i$'\t'; for excluded in everything $predfiles; do cat $(echo $predfiles | sed 's/ /\n/g' | grep -vw $excluded | paste -sd' ') | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 '$sgn' 0' | sort -k3,3gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $3){print cur "\t" p "\t" n "\t" p/(p+n+1)} cur = $3; if($4 * $5 > 0){p++} else{n++}} END {print cur "\t" p "\t" n "\t" p/(p+n+1); print "1\t0\t0\t1"}' | awk '$4 > '$i | sort -k2,2gr | head -1 | cut -f2; done | paste -sd$'\t'
done) > output_stats/${pert}_${sign}_ablation_test.txt
done
done

#Ablation-esque LOO test using each predictor alone
genepredfiles="../literature/PARMESAN/gene_loo_consensus.txt ../literature/PARMESAN/gene_loo_hypotheses.txt ../literature/PARMESAN/gene_loo_archs4_predictions.txt ../literature/PubTator3/gene_loo_consensus.txt ../literature/PubTator3/gene_loo_hypotheses.txt ../literature/PubTator3/gene_loo_archs4_predictions.txt ../correlations/human_archs4_loo_preds.txt ../correlations/mouse_archs4_loo_preds.txt ../ConnectivityMap/default/loo_prediction_accuracy_estimates/gene.txt ../SNACKKSS/default/loo_prediction_accuracy_estimates/gene.txt"
drugpredfiles=$(echo $genepredfiles | sed 's/ /\n/g' | grep -vw correlations | sed 's/gene/drug/g' | paste -sd' ')
for pert in gene drug; do
predfiles=$genepredfiles
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then predfiles=$drugpredfiles; fi
for sign in pos neg; do
sgn='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then sgn='<'; fi
(if [ $(echo $pert | grep gene | wc -l) -gt 0 ]; then echo $'Mimimum accuracy\tPARMESAN consensus\tPARMESAN hypotheses\tPARMESAN ARCHS4-linked hypotheses\tPubTator3 consensuses\tPubTator3 hypotheses\tPubTator3 ARCHS4-linked hypotheses\tHuman ARCHS4 coexpression\tMouse ARCHS4 coexpression\tCMap ARCHS4-linked hypotheses\tSNACKKSS ARCHS4-linked hypotheses'
else echo $'Mimimum accuracy\tPARMESAN consensus\tPARMESAN hypotheses\tPARMESAN ARCHS4-linked hypotheses\tPubTator3 consensuses\tPubTator3 hypotheses\tPubTator3 ARCHS4-linked hypotheses\tCMap ARCHS4-linked hypotheses\tSNACKKSS ARCHS4-linked hypotheses'
fi
for i in $(seq 0 999 | awk '{print $1 / 1000}'); do echo -n $i$'\t'; for preds in $predfiles; do cat $preds | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 '$sgn' 0' | sort -k3,3gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $3){print cur "\t" p "\t" n "\t" p/(p+n+1)} cur = $3; if($4 * $5 > 0){p++} else{n++}} END {print cur "\t" p "\t" n "\t" p/(p+n+1); print "1\t0\t0\t1"}' | awk '$4 > '$i | sort -k2,2gr | head -1 | cut -f2; done | paste -sd$'\t'
done) > output_stats/${pert}_${sign}_loo_test.txt
done
done


#Ablation test with a focus on number of targets instead of number of relations
for i in $(seq 0 999 | awk '{print $1 / 1000}'); do echo -n $i$'\t'; for excluded in nothing '../SNACKKSS/default/loo_prediction_accuracy_estimates/drug.txt'; do
cat $(echo $drugpredfiles | sed 's/ /\n/g' | grep -vw $excluded | paste -sd' ') | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 < 0' | sort -k3,3gr | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {print $2 "\t" $3 "\t" p/(p+n+1); if($4 * $5 > 0){p++} else{n++}}' | sort -k2,2g -k3,3gr | awk 'BEGIN {FS = "\t"; cur = ""} {if(cur < $3){cur = $3} if(cur > '$i'){print $1 "\t" cur}}' | cut -f1 | sort -u | wc -l
done | paste -sd$'\t'
done > output_stats/SA4_target_coverage_ablation_test.txt


#Ablation statistical test: Count the number of accuracy thresholds where the coverage improved after adding each predictor
(echo $'Perturbation type\tDirection\tExcluded database\tThresholds improved\tThresholds not improved'
for pert in gene drug; do
predfiles=$genepredfiles
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then predfiles=$drugpredfiles; fi
for sign in pos neg; do
sgn='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then sgn='<'; fi
for excluded in nothing $predfiles; do
cat $predfiles | sed 's/_/\t/g' | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | sort -k3,3gr | awk 'BEGIN {FS = "\t"; p = 0; n = 0; cur = ""} $4 '$sgn' 0 {if(cur != "" && cur != $3){print cur "\t" p "\t" p/(p+n+1)} cur = $3; if($4 * $5 > 0){p++} else{n++}} END {print cur "\t" p "\t" p/(p+n+1)}' | cut -f2- | sort -k1,1gr -k2,2gr | awk 'BEGIN {prev = 0} $2 > prev {print ".\t" $0; prev = $2}' | sort -k1,1 | join -t$'\t' - <(cat $(echo $predfiles | sed 's/ /\n/g' | grep -vw $excluded | paste -sd' ') | sed 's/_/\t/g' | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | sort -k3,3gr | awk 'BEGIN {FS = "\t"; p = 0; n = 0; cur = ""} $4 '$sgn' 0 {if(cur != "" && cur != $3){print cur "\t" p "\t" p/(p+n+1)} cur = $3; if($4 * $5 > 0){p++} else{n++}} END {print cur "\t" p "\t" p/(p+n+1)}' | cut -f2- | sort -k1,1gr -k2,2gr | awk 'BEGIN {prev = 0} $2 > prev {print ".\t" $0; prev = $2}' | sort -k1,1) | cut -f2- | awk '$2 == 0 || $2 > $4' | sort -k1,1gr | sort -k4,4 -u | sort -k4,4gr -k1,1gr | awk 'BEGIN {FS = "\t"; cur = 0; p = 0; n = 0} {if($1 > cur){cur = $1} if(cur > $3){p++} else{n++}} END {print "'$pert'\t'$sign'\t'$excluded'\t" p "\t" n}' | sed 's/\//\t/g' | sed 's/\.\.\t//g' | sed 's/\tliterature\t/\t/g' | sed 's/\tdefault\t/\t/g' | sed 's/loo_//g' | sed 's/gene_//g' | sed 's/drug_//g' | sed 's/\.txt//g' | sed 's/PARMESAN\t/PARMESAN /g' | sed 's/PubTator3\t/PubTator3 /g' | sed 's/prediction_accuracy_estimates\tgene\t//g' | sed 's/prediction_accuracy_estimates\tdrug\t//g' | sed 's/correlations\t//g' | sed 's/_archs4_preds/ ARCHS4 correlations/g' | sed 's/SNACKKSS/SA4/g' | sed 's/ConnectivityMap/CMA4/g' | sed 's/archs4_predictions/ARCHS4-linked hypotheses/g' | sed 's/\tpos\t/\t+\t/g' | sed 's/\tneg\t/\t-\t/g'
done
done
done) > output_stats/ablation_statistics.txt

#Get the exact accuracy caps after ablating each predictor
(echo $'Perturbation type\tDirection\tExcluded database\tAccuracy cap'
for pert in gene drug; do
predfiles=$genepredfiles
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then predfiles=$drugpredfiles; fi
for sign in pos neg; do
sgn='>'
if [ $(echo $sign | grep neg | wc -l) -gt 0 ]; then sgn='<'; fi
for excluded in nothing $predfiles; do
cat $(echo $predfiles | sed 's/ /\n/g' | grep -vw $excluded | paste -sd' ') | sed 's/_/\t/g' | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | sort -k3,3gr | awk 'BEGIN {FS = "\t"; p = 0; n = 0; cur = ""; champ=0} $4 '$sgn' 0 {if(cur != "" && cur != $3){acc = p/(p+n+1); if(acc > champ){champ = acc}} cur = $3; if($4 * $5 > 0){p++} else{n++}} END {print "'$pert'\t'$sign'\t'$excluded'\t" champ}'
done
done
done) > output_stats/ablation_accuracy_caps.txt

#Get examples of how adding SA4 to our repertoire changed our predictions:
(echo $'\tPredicted accuracy\tPredicted direction\tActual direction\tPredicted accuracy without SA4\tPredicted direction without SA4'
echo -n $'New correct prediction\t'; cat $drugpredfiles | cut -f-2 | sed 's/\t/_/g' | sort -u | comm -23 - <(cat $(echo $drugpredfiles | sed 's/ /\n/g' | grep -vw SNACKKSS) | cut -f-2 | sed 's/\t/_/g' | sort -u) | join -t$'\t' - <(cat $drugpredfiles | awk '{print $1 "_" $2 "\t" $3 "\t" $4 "\t" $5}' | sort -k1,1) | sed 's/_/\t/g' | awk '$4 * $5 > 0' | sort -k3,3gr | head -1
echo -n $'New incorrect prediction\t'; cat $drugpredfiles | cut -f-2 | sed 's/\t/_/g' | sort -u | comm -23 - <(cat $(echo $drugpredfiles | sed 's/ /\n/g' | grep -vw SNACKKSS) | cut -f-2 | sed 's/\t/_/g' | sort -u) | join -t$'\t' - <(cat $drugpredfiles | awk '{print $1 "_" $2 "\t" $3 "\t" $4 "\t" $5}' | sort -k1,1) | sed 's/_/\t/g' | awk '$4 * $5 < 0' | sort -k3,3gr | head -1
echo -n $'Incorrect prediction made correct\t'; cat $drugpredfiles | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 * $5 > 0 {print $1 "_" $2 "\t" $3 "\t" $4 "\t" $5}' | sort -k1,1 | join -t$'\t' - <(cat $(echo $drugpredfiles | sed 's/ /\n/g' | grep -vw SNACKKSS) | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 * $5 < 0 {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | sed 's/_/\t/g' | sort -k3,3gr | head -1
echo -n $'Correct prediction made incorrect\t'; cat $drugpredfiles | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 * $5 < 0 {print $1 "_" $2 "\t" $3 "\t" $4 "\t" $5}' | sort -k1,1 | join -t$'\t' - <(cat $(echo $drugpredfiles | sed 's/ /\n/g' | grep -vw SNACKKSS) | sort -k3,3gr -k4,4gr | sort -k1,1 -k2,2 -u | awk '$4 * $5 > 0 {print $1 "_" $2 "\t" $3 "\t" $4}' | sort -k1,1) | sed 's/_/\t/g' | sort -k3,3gr | head -1) > output_stats/sa4_ablation_examples.txt

#Measure the bias favoring positive over negative signature matches
(echo $'Perturbation type\tDEG Z-threshold\tLog-rank statistic\tLog-rank p'
for pert in gene drug; do
for i in $(seq 0 9 | awk '{print $1 / 10}'); do
python3 ../src/logrank.py <(cat default/f1_matches/$pert/$i.txt | awk 'BEGIN {FS = "\t"} $3 != 0 {print int(0.5 + ($3 * 0.5 / sqrt($3^2))) "\t" sqrt($3^2)}') | awk '{print "'$pert'\t'$i'\t" $0}'
done
done) > output_stats/SNACKKSS_signature_bias.txt

#Measure the directional bias of Reactome and DIGdb. Also note that two lines in the processed DGIdb table were out of format. This script removes those two lines. This should not affect the accuracy calculations, as these out-of-format lines would not have been taken into consideration.
(cat ../corpora/reactome/reactome_entrez.txt | cut -f3 | sort | uniq -c | awk '{print "Reactome\t" $2 "\t" $1}'; cat ../corpora/dgidb/mod_to_entrez.txt | cut -f3 | grep 1 | sort | uniq -c | awk '{print "DGIdb\t" $2 "\t" $1}') > output_stats/mcdb_directional_bias.txt


