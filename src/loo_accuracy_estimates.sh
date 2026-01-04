posloo=$1
negloo=$2
preds=$3
relations=$4
pos_comp_sgn=$5
pos_arith_sgn=$6

neg_comp_sign='<'
if [ $(echo $pos_comp_sgn | grep '<' | wc -l) -gt 0 ]; then neg_comp_sgn='>'; fi
neg_arith_sign='-'
if [ $(echo $pos_arith_sgn | grep '-' | wc -l) -gt 0 ]; then neg_arith_sgn='+'; fi
pos_order=gr; neg_order=g
if [ $(echo $pos_comp_sgn | grep '<' | wc -l) -gt 0 ]; then pos_order=g; neg_order=gr; fi

for pair in $(cat $posloo | awk '$3 '$pos_comp_sgn' 0' | cut -f1 | sort -u | comm -23 - <(cat $posloo | sort -k1,1 | join -t$'\t' - <(cat $negloo | sort -k1,1) | awk '$3 * $5 < 0' | cut -f1 | sort -u) | comm -12 - <(cat $relations | cut -f-2 | sed 's/\t/_/g' | sort -u)); do score=$(cat $posloo | awk '$1 == "'$pair'"' | cut -f3 | head -1); thresh=$(cat $posloo | awk '$1 == "'$pair'"' | cut -f2 | head -1); mod=$(echo $pair | cut -d_ -f1); targ=$(echo $pair | cut -d_ -f2); truth=$(cat $relations | awk '$1 == "'$mod'" && $2 == "'$targ'" {print $3}' | head -1); cat $preds/$thresh.txt | sed 's/_/\t/g' | awk '$1 != "'$mod'" && $2 != "'$targ'" && $3 '$pos_comp_sgn' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $relations | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | sort -k1,1$pos_order | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" p/(p+n+1)} cur = $1; if($1 * $2 '$pos_comp_sgn' 0){p++} else{n++}} END {print cur "\t" p/(p+n+1)}' | awk 'sqrt($1^2) < sqrt(('$score')^2)' | cut -f2 | sort -gr | head -1 | awk '{x = '$score'; print "'$pair'\t" $1 "\t" ((0 '$pos_arith_sgn' 1)*x/sqrt(x^2)) "\t'$truth'"}' | sed 's/_/\t/g'; done
for pair in $(cat $negloo | awk '$3 '$neg_comp_sgn' 0' | cut -f1 | sort -u | comm -23 - <(cat $posloo | sort -k1,1 | join -t$'\t' - <(cat $negloo | sort -k1,1) | awk '$3 * $5 < 0' | cut -f1 | sort -u) | comm -12 - <(cat $relations | cut -f-2 | sed 's/\t/_/g' | sort -u)); do score=$(cat $negloo | awk '$1 == "'$pair'"' | cut -f3 | head -1); thresh=$(cat $negloo | awk '$1 == "'$pair'"' | cut -f2 | head -1); mod=$(echo $pair | cut -d_ -f1); targ=$(echo $pair | cut -d_ -f2); truth=$(cat $relations | awk '$1 == "'$mod'" && $2 == "'$targ'" {print $3}' | head -1); cat $preds/$thresh.txt | sed 's/_/\t/g' | awk '$1 != "'$mod'" && $2 != "'$targ'" && $3 '$neg_comp_sgn' 0 {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $relations | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | cut -f2- | sort -k1,1$neg_order | awk 'BEGIN {FS = "\t"; cur = ""; p = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" p/(p+n+1)} cur = $1; if($1 * $2 '$pos_comp_sgn' 0){p++} else{n++}} END {print cur "\t" p/(p+n+1)}' | awk 'sqrt($1^2) < sqrt(('$score')^2)' | cut -f2 | sort -gr | head -1 | awk '{x = '$score'; print "'$pair'\t" $1 "\t" ((0 '$pos_arith_sgn' 1)*x/sqrt(x^2)) "\t'$truth'"}' | sed 's/_/\t/g'; done

