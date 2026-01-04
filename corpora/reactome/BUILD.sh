wget http://cpws.reactome.org/caBigR3WebApp2025/FIsInGene_04142025_with_annotations.txt.zip
unzip FIsInGene_04142025_with_annotations.txt.zip

cat FIsInGene_04142025_with_annotations.txt | cut -f1,2,4 | awk 'NR > 1' | awk 'BEGIN {FS = "\t"} {back=substr($3, 0, 1); forward=substr($3, length($3)); if(back == "<"){print $2 "\t" $1 "\t1"} if(back == "|") {print $2 "\t" $1 "\t-1"} if(forward == ">"){print $1 "\t" $2 "\t1"} if(forward == "|"){print $1 "\t" $2 "\t-1"}}' > reactome_annotations.txt
python3 ../../src/resolve_synonyms.py <(python3 ../../src/resolve_synonyms.py <(python3 ../../src/clean_column.py <(python3 ../../src/clean_column.py reactome_annotations.txt 0) 1 | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../entrez/human_aliases_tall_clean.txt | sort -k2,2) | awk '{print $2 "_" $3 "\t" $1 "\t" $4}' | sort -k1,1) | cut -f1,3 | sed 's/_/\t/g' | sort -k1,1 | join -t$'\t' -1 1 -2 2 - <(cat ../entrez/human_aliases_tall_clean.txt | sort -k2,2) | awk '{print $3 "_" $2 "\t" $1 "\t" $4}' | sort -k1,1) | cut -f1,3 | sed 's/_/\t/g' | awk '{print $3 "\t" $1 "\t" $2}' | sort -u > reactome_entrez.txt
rm reactome_annotations.txt

