#Translate the coexpression matrix from ARCHS4 into a set of relationship predictions, for humans and for mice.
for target in $(cat ../corpora/reactome/reactome_entrez.txt | cut -f2 | sort -u | comm -12 - <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f3 | sort -u)); do
index=$(cat ../corpora/archs4/human_column_gene_entrez.txt | awk '$3 == '$target | cut -f1 | sort -gu | head -1)
cat ../corpora/archs4/human_correlation_table.txt | cut -f1,$index | sort -k1,1 | join -t$'\t' - <(cat ../corpora/archs4/human_column_gene_entrez.txt | cut -f2- | sort -k1,1) | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat ../corpora/reactome/reactome_entrez.txt | awk '$2 == "'$target'"' | cut -f1 | sort -u) | awk '{print $1 "\t'$target'\t" $2}'
done > human_archs4_correlation_preds.txt

for target in $(cat ../corpora/reactome/reactome_entrez.txt | cut -f2 | sort -u | join -t$'\t' - <(cat ../corpora/diopt/human_mouse_1to1.txt | sort -k1,1) | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat ../corpora/archs4/mouse_column_gene_entrez.txt | cut -f3 | sort -u) | sed 's/\t/_/g' | sort -u); do
humantarg=$(echo $target | cut -d_ -f2)
mousetarg=$(echo $target | cut -d_ -f1)
index=$(cat ../corpora/archs4/mouse_column_gene_entrez.txt | awk '$3 == '$mousetarg | cut -f1 | sort -gu | head -1)
cat ../corpora/archs4/mouse_correlation_table.txt | cut -f1,$index | sort -k1,1 | join -t$'\t' - <(cat ../corpora/archs4/mouse_column_gene_entrez.txt | cut -f2- | sort -k1,1) | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat ../corpora/diopt/human_mouse_1to1.txt | sort -k2,2) - | cut -f2- | sort -k1,1 | join -t$'\t' - <(cat ../corpora/reactome/reactome_entrez.txt | awk '$2 == "'$humantarg'"' | cut -f1 | sort -u) | awk '{print $1 "\t'$humantarg'\t" $2}'
done > mouse_archs4_correlation_preds.txt

#Run leave-one-out cross-validation to estimate accuracy prior to predicting.
mcdb=../corpora/reactome/reactome_entrez.txt
for species in human mouse; do
for settings in '>_+_gr' '<_-_g'; do
comp_sgn=$(echo $settings | cut -d_ -f1)
arith_sgn=$(echo $settings | cut -d_ -f2)
order=$(echo $settings | cut -d_ -f3)
for pair in $(cat ${species}_archs4_correlation_preds.txt | awk '$3 '$comp_sgn' 0' | cut -f1,2 | sed 's/\t/_/g' | sort -u | comm -12 - <(cat $mcdb | cut -f-2 | sed 's/\t/_/g' | sort -u)); do
mod=$(echo $pair | cut -d_ -f1)
targ=$(echo $pair | cut -d_ -f2)
score=$(cat ${species}_archs4_correlation_preds.txt | awk '$1 == "'$mod'" && $2 == "'$targ'"' | cut -f3 | head -1)
truth=$(cat $mcdb | awk '$1 == "'$mod'" && $2 == "'$targ'" {print $3}' | head -1)
cat ${species}_archs4_correlation_preds.txt | awk '$1 != "'$mod'" && $2 != "'$targ'" && $3 '$comp_sgn' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $mcdb | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | sort -k1,1$order | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" p/(p+n+1)} cur = $1; if($1 * $2 '$comp_sgn' 0){p++} else{n++}} END {print cur "\t" p/(p+n+1)}' | awk 'sqrt($1^2) < sqrt(('$score')^2)' | cut -f2 | sort -gr | head -1 | awk '{x = '$score'; print "'$pair'\t" $1 "\t" ((0 '$arith_sgn' 1)*x/sqrt(x^2)) "\t'$truth'"}' | sed 's/_/\t/g'
done
done > ${species}_archs4_loo_preds.txt
done

