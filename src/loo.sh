srcdir=$(dirname "$(realpath $0)")
preds=$1
relations=$2
comp_sgn=$3
arith_sgn=$4

for mod in $(cat $preds/* | cut -f1 | uniq | sort -u | comm -12 - <(cat $relations | cut -f1 | sort -u)); do
thresh=$(for threshold in $(ls $preds | rev | cut -d. -f2- | rev | sort -u); do python3 $srcdir/logrank.py <(cat $preds/$threshold.txt | grep -vw nan | awk '$3 '$comp_sgn' 0 && $1 != "'$mod'" {print $1 "_" $2 "\t" $3}' | sort -k1,1 | grep -vf <(cat $relations | awk '$1 == "'$mod'" {print "_" $2 "\t"}' | sort -u) | join -t$'\t' - <(cat $relations | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1) | awk 'BEGIN {FS = "\t"} {print 0.5 '$arith_sgn' ($2 * $3 * 0.5/ sqrt($2^2)) "\t" sqrt($2^2)}') | awk '{print "'$threshold'\t" $1}'; done | sort -k2,2gr -k1,1g | head -1 | cut -f1); cat $preds/$thresh.txt | grep -vw nan | awk '$1 == "'$mod'" {print $1 "_" $2 "\t" $3}' | sort -k1,1 | join -t$'\t' - <(cat $relations | awk '$1 == "'$mod'" {print $1 "_" $2}' | sort -u) | awk '{print $1 "\t'$thresh'\t" $2}'
done

