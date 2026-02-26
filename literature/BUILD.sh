#!/bin/bash
#Link the consensuses from each literature-derived database to the coexpression matrix from ARCHS4
mkdir PARMESAN PubTator3
for db in PARMESAN PubTator3; do
for pert in gene drug; do
consensusdb='../corpora/PARMESAN/bulk_download/'${pert}'_consensus.txt'
if [ $(echo $db | grep PubTator3 | wc -l) -gt 0 ]; then consensusdb='../corpora/pubtator3/'${pert}'/consensus_directionality.txt'; fi
mcdb=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then mcdb=../corpora/dgidb/mod_to_entrez.txt; fi
for target in $(cat $consensusdb | cut -f1 | sort -u | join -t$'\t' - <(cat $mcdb | sort -k1,1) | cut -f2 | sort -u | comm -23 - <(cat ../corpora/archs4/human_column_gene_entrez.txt | sort -u)); do
index=$(cat ../corpora/archs4/human_column_gene_entrez.txt | awk '$3 == "'$target'"' | cut -f1 | sort -gu | head -1)
cat $consensusdb | cut -f-3 | sort -k1,1 | join -t$'\t' - <(cat $mcdb | awk '$2 == "'$target'"' | cut -f1 | sort -u) | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -k2,2) - | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat ../corpora/archs4/human_correlation_table.txt | cut -f1,$index | sort -k1,1) | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} $2 * $3 != 0 {if(cur != "" && cur != $1){print cur "\t'$target'\t" (p-n)*sqrt((p-n)^2)/(p+n); p = 0; n = 0} cur = $1; x = $2 * $3; if(x > 0){p += x} else if(x < 0){n -= x}} END {print cur "\t'$target'\t" (p-n)*sqrt((p-n)^2)/(p+n)}'
done > $db/${pert}_archs4_predictions.txt
done
done

#Run each literature-derived database through the indirect-hypothesis formula
for db in PARMESAN PubTator3; do
for pert in gene drug; do
consensusdb='../corpora/PARMESAN/bulk_download/'${pert}'_consensus.txt'
genedb='../corpora/PARMESAN/bulk_download/gene_consensus.txt'
if [ $(echo $db | grep PubTator3 | wc -l) -gt 0 ]; then consensusdb='../corpora/pubtator3/'${pert}'/consensus_directionality.txt'; genedb='../corpora/pubtator3/gene/consensus_directionality.txt'; fi
mcdb=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then mcdb=../corpora/dgidb/mod_to_entrez.txt; fi
for target in $(cat $consensusdb | cut -f1 | sort -u | join -t$'\t' - <(cat $mcdb | sort -k1,1) | cut -f2 | sort -u); do
cat $mcdb | awk '$2 == "'$target'"' | cut -f1 | sort -u | join -t$'\t' - <(cat $consensusdb | cut -f-3 | sort -k1,1) | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat $genedb | cut -f-3 | awk '$2 == "'$target'"' | cut -f1,3 | sort -u | sort -k1,1) | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} $2 * $3 != 0 {if(cur != "" && cur != $1){print cur "\t'$target'\t" (p-n)*sqrt((p-n)^2)/(p+n); p = 0; n = 0} cur = $1; x = $2 * $3; if(x > 0){p += x} else if(x < 0){n -= x}} END {print cur "\t'$target'\t" (p-n)*sqrt((p-n)^2)/(p+n)}'
done > $db/${pert}_hypotheses.txt
done
done

#Estimate accuracy with LOO cross-validation
for db in PARMESAN PubTator3; do
for pert in gene drug; do
for preds in hypotheses archs4_predictions; do
mcdb=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then mcdb=../corpora/dgidb/mod_to_entrez.txt; fi
for settings in '>_gr' '<_g'; do
comp_sgn=$(echo $settings | cut -d_ -f1)
order=$(echo $settings | cut -d_ -f2)
for pair in $(cat $db/${pert}_${preds}.txt | awk '$3 '$comp_sgn' 0' | cut -f1,2 | sed 's/\t/_/g' | sort -u | comm -12 - <(cat $mcdb | cut -f-2 | sed 's/\t/_/g' | sort -u)); do
mod=$(echo $pair | cut -d_ -f1)
targ=$(echo $pair | cut -d_ -f2)
score=$(cat $db/${pert}_${preds}.txt | awk '$1 == "'$mod'" && $2 == "'$targ'"' | cut -f3 | head -1)
truth=$(cat $mcdb | awk '$1 == "'$mod'" && $2 == "'$targ'" {print $3}' | head -1)
cat $db/${pert}_${preds}.txt | awk '$1 != "'$mod'" && $2 != "'$targ'" && $3 '$comp_sgn' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $mcdb | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | sort -k1,1$order | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" p/(p+n+1)} cur = $1; if($1 * $2 > 0){p++} else{n++}} END {print cur "\t" p/(p+n+1)}' | awk 'sqrt($1^2) < sqrt(('$score')^2)' | cut -f2 | sort -gr | head -1 | awk '{x = '$score'; print "'$pair'\t" $1 "\t" (x/sqrt(x^2)) "\t'$truth'"}' | sed 's/_/\t/g'
done
done > $db/${pert}_loo_${preds}.txt &
done
done
done

#Also do this for the consensuses
for db in PARMESAN PubTator3; do
for pert in gene drug; do
dbfile=../corpora/PARMESAN/bulk_download/${pert}_consensus.txt
if [ $(echo $db | grep PubTator3 | wc -l) -gt 0 ]; then dbfile=../corpora/pubtator3/$pert/consensus_directionality.txt; fi
mcdb=../corpora/reactome/reactome_entrez.txt
if [ $(echo $pert | grep drug | wc -l) -gt 0 ]; then mcdb=../corpora/dgidb/mod_to_entrez.txt; fi
for settings in '>_gr' '<_g'; do
comp_sgn=$(echo $settings | cut -d_ -f1)
order=$(echo $settings | cut -d_ -f2)
for pair in $(cat $dbfile | awk '$3 '$comp_sgn' 0' | cut -f1,2 | sed 's/\t/_/g' | sort -u | comm -12 - <(cat $mcdb | cut -f-2 | sed 's/\t/_/g' | sort -u)); do
mod=$(echo $pair | cut -d_ -f1)
targ=$(echo $pair | cut -d_ -f2)
score=$(cat $dbfile | awk '$1 == "'$mod'" && $2 == "'$targ'"' | cut -f3 | head -1)
truth=$(cat $mcdb | awk '$1 == "'$mod'" && $2 == "'$targ'" {print $3}' | head -1)
cat $dbfile | awk '$1 != "'$mod'" && $2 != "'$targ'" && $3 '$comp_sgn' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $mcdb | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | sort -k1,1$order | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" p/(p+n+1)} cur = $1; if($1 * $2 > 0){p++} else{n++}} END {print cur "\t" p/(p+n+1)}' | awk 'sqrt($1^2) < sqrt(('$score')^2)' | cut -f2 | sort -gr | head -1 | awk '{x = '$score'; print "'$pair'\t" $1 "\t" (x/sqrt(x^2)) "\t'$truth'"}' | sed 's/_/\t/g'
done
done > $db/${pert}_loo_consensus.txt &
done
done

while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done

