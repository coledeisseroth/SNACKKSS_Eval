wget https://dgidb.org/data/2024-Dec/interactions.tsv


cat interactions.tsv | cut -f3,6,12 | awk 'BEGIN {FS = "\t"} $1 != "" && $2 != "" && $3 != "" && NR > 3' | sort -t$'\t' -k3,3 | join -t$'\t' -1 3 -2 1 - <(cat label_directionality.txt | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $3 != 0 {print $2 "\t" $1 "\t" $3}' | sort -u > dgidb_annotations.txt

for split in $(ls ../pubchem/split_100K_clean/); do
python3 ../../src/resolve_synonyms.py <(python3 ../../src/clean_column.py <(python3 ../../src/clean_column.py dgidb_annotations.txt 1) 0 | sort -t$'\t' -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../entrez/human_aliases_tall_clean.txt | sort -t$'\t' -k2,2) | awk 'BEGIN {FS = "\t"} {print $2 "_" $3 "\t" $1 "\t" $4}' | sort -t$'\t' -k1,1) | cut -f1,3 | sed 's/_/\t/g' | sort -t$'\t' -k1,1 | join -t$'\t' -1 1 -2 2 - <(cat ../pubchem/split_100K_clean/$split | sort -t$'\t' -k2,2) | awk 'BEGIN {FS = "\t"} {print $3 "_" $2 "\t" $1 "\t" $4}'
done > options.txt
python3 ../../src/resolve_synonyms.py <(cat options.txt | sort -u | sort -t$'\t' -k1,1) | cut -f1,3 | sed 's/_/\t/g' | awk '{print $3 "\t" $1 "\t" $2}' | sort -u > mod_to_entrez.txt
rm options.txt

