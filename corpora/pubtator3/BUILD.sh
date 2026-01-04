#Download the relevant data
wget https://ftp.ncbi.nlm.nih.gov/pub/lu/PubTator3/chemical2pubtator3.gz
wget https://ftp.ncbi.nlm.nih.gov/pub/lu/PubTator3/relation2pubtator3.gz
zcat relation2pubtator3.gz | awk '$2 == "stimulate" || $2 == "inhibit" || $2 == "negative_correlate" || $2 == "positive_correlate"' | sed 's/|/\t/g' | awk '$3 == "Chemical" || $3 == "Gene"' | awk '$5 == "Gene"' | cut -f1,2,4,6 > pubtator_relations.txt

#Get consensuses for the gene-gene relations
mkdir gene
cat pubtator_relations.txt | grep -v MESH | awk 'BEGIN {FS = "\t"} {print $1 "\t" $3 "\t" $4 "\t" $2}' | sed 's/positive_correlate/1/g' | sed 's/negative_correlate/-1/g' | sort -u > gene/pmid_modentrez_targentrez_direction.txt
cat gene/pmid_modentrez_targentrez_direction.txt | sort -k2,2 | join -t$'\t' -1 2 -2 4 -a 1 -o auto -e "." - <(cat ../diopt/diopt_orthologs.txt | cut -f-4 | grep -v "#" | awk '$2 / $3 > 0.5' | sort -k4,4) | sort -k3,3 | join -t$'\t' -1 3 -2 4 -a 1 -o auto -e "." - <(cat ../diopt/diopt_orthologs.txt | cut -f-4 | grep -v "#" | awk '$2 / $3 > 0.5' | sort -k4,4) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $0}' | cut -f1,2,4- | sort -u > gene/ortholog_mapping.txt
cat gene/ortholog_mapping.txt | awk 'BEGIN {FS = "\t"} {if($5 == "."){mcoef = 1; mod = $1} else{mcoef = $6 / $7; mod = $5} if($8 == "."){tcoef = 1; targ = $2} else{tcoef = $9 / $10; targ = $8} score = mcoef * tcoef * $4; print score / sqrt(score ^ 2) "\t" sqrt(score ^ 2) "\t" $3 "\t" mod "\t" targ "\t" mcoef * tcoef * $4}' | sort -k2,2gr | sort -k1,1 -k3,3 -k4,4 -k5,5 -u | cut -f3- > gene/directionality.txt
cat gene/directionality.txt | sort -t$'\t' -k3,3 | join -t$'\t' -1 3 -2 1 - <(cat ../entrez/human_aliases_tall_clean.txt | cut -f1 | sort -u) | sort -t$'\t' -k3,3 | join -t$'\t' -1 3 -2 1 - <(cat ../entrez/human_aliases_tall_clean.txt | cut -f1 | sort -u) | awk 'BEGIN {FS = "\t"} {print $3 "\t" $1 "\t" $2 "\t" $4}' > tmp; mv tmp gene/directionality.txt
cat gene/directionality.txt | cut -f2- | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1 | awk 'BEGIN {rel = ""; pos = 0; neg = 0} {if($1 != rel && rel != ""){print rel "\t" pos "\t" neg; pos = 0; neg = 0} rel = $1; if($2 > 0){pos += $2} if($2 < 0){neg -= $2}} END {print rel "\t" pos "\t" neg}' | sed 's/_/\t/g' > gene/consensus_sums.txt
cat gene/consensus_sums.txt | awk '{print $1 "\t" $2 "\t" ($3 - $4) * sqrt(($3 - $4) ** 2) / ($3 + $4)}' | awk '$3 != 0' | awk '$1 != $2' > gene/consensus_directionality.txt

#Get consensuses for drug-gene relations
mkdir drug
cat pubtator_relations.txt | grep MESH | cut -f1,3 | uniq | sort -u > drug/id_mesh_pairs.txt

mkdir drug/1_split
cd drug/1_split
split -l 1000 ../id_mesh_pairs.txt
cd ../..

mkdir drug/2_pmid_mesh_name
for file in $(ls drug/1_split); do
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done
zcat chemical2pubtator3.gz | cut -f1,3,4 | grep -wf drug/1_split/$file | sort -u > drug/2_pmid_mesh_name/$file &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r drug/1_split

mkdir drug/3_clean
for file in $(ls drug/2_pmid_mesh_name); do
while [ $(jobs | grep Running | wc -l) -gt 20 ]; do jobs; sleep 1; done
python3 ../../src/clean_column.py <(cat drug/2_pmid_mesh_name/$file | sed 's/|/\t/g' | awk 'BEGIN {FS = "\t"} {for(i=3; i <= NF; i++){print $1 "\t" $2 "\t" $i}}' | awk 'BEGIN {FS = "\t"} $1 != "" && $2 != "" && $3 != ""') 2 | awk 'BEGIN {FS = "\t"} $3 != ""' | sort -u | sort -t$'\t' -k3,3 > drug/3_clean/$file &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r drug/2_pmid_mesh_name

mkdir drug/4_mapped_chemicals
for file in $(ls drug/3_clean); do
while [ $(jobs | grep Running | wc -l) -gt 20 ]; do jobs; sleep 1; done
for file2 in $(ls ../pubchem/split_100K_clean/); do cat drug/3_clean/$file | join -t$'\t' -1 3 -2 2 - <(cat ../pubchem/split_100K_clean/$file2); done | sort -t$'\t' -k4,4 | sort -t$'\t' -k1,1 -k2,2 -k3,3 -u > drug/4_mapped_chemicals/$file &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r drug/3_clean

mkdir drug/5_relations
for file in $(ls drug/4_mapped_chemicals); do
while [ $(jobs | grep Running | wc -l) -gt 20 ]; do jobs; sleep 1; done
cat drug/4_mapped_chemicals/$file | awk 'BEGIN {FS = "\t"} {print $2 "_" $3 "\t" $4}' | sort -t$'\t' -k1,1 | join -t$'\t' - <(cat pubtator_relations.txt | sed 's/positive_correlate/1/g' | sed 's/negative_correlate/-1/g' | awk 'BEGIN {FS = "\t"} {print $1 "_" $3 "\t" $4 "\t" $2}' | sort -k1,1) | sed 's/_/\t/g' | cut -f1,3- | sort -u > drug/5_relations/$file &
done
while [ $(jobs | grep Running | wc -l) -gt 0 ]; do jobs; sleep 1; done
rm -r drug/4_mapped_chemicals

cat drug/5_relations/* | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(cat ../dgidb/mod_to_entrez.txt | cut -f1 | sort -u) | awk '{print $2 "\t" $1 "\t" $3 "\t" $4}' > drug/pmid_mod_targentrez_direction.txt

cat drug/pmid_mod_targentrez_direction.txt | sort -k3,3 | join -t$'\t' -1 3 -2 4 -a 1 -o auto -e "." - <(cat ../diopt/diopt_orthologs.txt | cut -f-4 | grep -v "#" | awk '$2 / $3 > 0.5' | sort -k4,4) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $0}' | cut -f1,2,4- | sort -u > drug/ortholog_mapping.txt

cat drug/ortholog_mapping.txt | awk 'BEGIN {FS = "\t"} {mcoef = 1; mod = $3; if($5 == "."){tcoef = 1; targ = $2} else{tcoef = $6 / $7; targ = $5} score = mcoef * tcoef * $4; print score / sqrt(score ^ 2) "\t" sqrt(score ^ 2) "\t" $1 "\t" mod "\t" targ "\t" mcoef * tcoef * $4}' | sort -k2,2gr | sort -k1,1 -k3,3 -k4,4 -k5,5 -u | cut -f3- > drug/directionality.txt

cat drug/directionality.txt | sort -t$'\t' -k3,3 | join -t$'\t' -1 3 -2 1 - <(cat ../entrez/human_aliases_tall_clean.txt | cut -f1 | sort -u) | awk 'BEGIN {FS = "\t"} {print $2 "\t" $3 "\t" $1 "\t" $4}' > tmp; mv tmp drug/directionality.txt

cat drug/directionality.txt | cut -f2- | awk '{print $1 "_" $2 "\t" $3}' | sort -k1,1 | awk 'BEGIN {rel = ""; pos = 0; neg = 0} {if($1 != rel && rel != ""){print rel "\t" pos "\t" neg; pos = 0; neg = 0} rel = $1; if($2 > 0){pos += $2} if($2 < 0){neg -= $2}} END {print rel "\t" pos "\t" neg}' | sed 's/_/\t/g' > drug/consensus_sums.txt

cat drug/consensus_sums.txt | awk '$3 + $4 > 0 {print $1 "\t" $2 "\t" ($3 - $4) * sqrt(($3 - $4) ** 2) / ($3 + $4)}' | awk '$3 != 0' | awk '$1 != $2' > drug/consensus_directionality.txt

