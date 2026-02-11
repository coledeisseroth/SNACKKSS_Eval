#List the landmark and best-inferred genes
cat ../corpora/ConnectivityMap/geneinfo_beta.txt | cut -f1,7 | awk '$2 == "landmark"' | cut -f1 | sort -u > landmark_genes.txt
cat ../corpora/ConnectivityMap/geneinfo_beta.txt | cut -f1,7 | awk 'BEGIN {FS = "\t"} $2 == "best inferred"' | cut -f1 | sort -u > bestinferred_genes.txt

#Get the normalized expression levels
mkdir -p expression
for file in $(ls ../corpora/ConnectivityMap | grep '\.gctx' | grep level5 | grep 'sh\|ctl\|xpr\|cp\|oe' | sort -u); do
mkdir -p expression/${file%.gctx}
echo $file
for gene in $(cat ../corpora/ConnectivityMap/geneinfo_beta.txt | awk 'NR > 1' | cut -f1 | sort -u | comm -23 - <(ls expression/${file%.gctx} | cut -d. -f1 | sort -u)); do
python3 src/gctx_to_txt.py ../corpora/ConnectivityMap/$file $gene | gzip -c > expression/${file%.gctx}/$gene.gz
done
done

#Map sample IDs to their corresponding perturbations
cat ../corpora/ConnectivityMap/siginfo_beta.txt | awk 'BEGIN {FS = "\t"} $27 == "trt_cp"' | cut -f26,34 | sort -u > sample_compound.txt
cat ../corpora/ConnectivityMap/siginfo_beta.txt | awk 'BEGIN {FS = "\t"} $27 == "trt_sh"' | cut -f26,34 | sort -u > sample_shrna.txt
cat ../corpora/ConnectivityMap/siginfo_beta.txt | awk 'BEGIN {FS = "\t"} $27 == "trt_oe"' | cut -f26,34 | sort -u > sample_oe.txt
cat ../corpora/ConnectivityMap/siginfo_beta.txt | awk 'BEGIN {FS = "\t"} $27 == "trt_xpr"' | cut -f26,34 | sort -u > sample_xpr.txt

cat ../corpora/ConnectivityMap/siginfo_beta.txt | cut -f26,27,34 | grep ctl_vehicle | cut -f1,3 | sort -u > control_vehicles.txt
cat ../corpora/ConnectivityMap/siginfo_beta.txt | cut -f26,27,34 | grep ctl_vector | cut -f1,3 | sort -u > control_vectors.txt

#Get the control expression level distributions
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat control_vehicles.txt | awk '$2 == "DMSO"' | cut -f1 | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x"\t" $0}' | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(zcat expression/level5_beta_ctl_n58022x12328/$gene.gz | sort -k1,1) | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" t / n; t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" t / n}' | awk '{print "'$gene'\t" $0}'
done > dmso_averages.txt
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat dmso_averages.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1 | join -t$'\t' - <(zcat expression/level5_beta_ctl_n58022x12328/$gene.gz | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x"\t" $0}' | cut -f1,3 | sort -k1,1) | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" sqrt(t / n); t = 0; n = 0} cur = $1; t += ($3 - $2)^2; n++} END {print cur "\t" sqrt(t / n)}' | awk '{print "'$gene'\t" $0}'
done > dmso_stdev.txt
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat control_vectors.txt | cut -f1 | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x"\t" $0}' | sort -k2,2 | join -t$'\t' -1 2 -2 1 - <(zcat expression/level5_beta_ctl_n58022x12328/$gene.gz | sort -k1,1) | cut -f2- | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" t / n; t = 0; n = 0} cur = $1; t += $2; n++} END {print cur "\t" t / n}' | awk '{print "'$gene'\t" $0}'
done > control_vector_averages.txt
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat control_vector_averages.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1 | join -t$'\t' - <(zcat expression/level5_beta_ctl_n58022x12328/$gene.gz | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x"\t" $0}' | cut -f1,3 | sort -k1,1) | sort -k1,1 | awk 'BEGIN {FS = "\t"; cur = ""; t = 0; n = 0} {if(cur != "" && cur != $1){print cur "\t" sqrt(t / n); t = 0; n = 0} cur = $1; t += ($3 - $2)^2; n++} END {print cur "\t" sqrt(t / n)}' | awk '{print "'$gene'\t" $0}'
done > control_vector_stdev.txt

#Calculate control-normalized expression levels in perturbed samples
mkdir -p compound_sample_zscores
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat sample_compound.txt | sort -k1,1 | join -t$'\t' - <(zcat expression/level5_beta_trt_cp_n720216x12328/$gene.gz | sort -k1,1) | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x "\t" $0}' | sort -k1,1 | join -t$'\t' - <(cat dmso_averages.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | join -t$'\t' - <(cat dmso_stdev.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $5 != 0 {print $1 "\t" $2 "\t" (($3 - $4) / $5)}' | gzip -c > compound_sample_zscores/$gene.txt.gz
done
mkdir shrna_sample_zscores
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat sample_shrna.txt | sort -k1,1 | join -t$'\t' - <(zcat expression/level5_beta_trt_sh_n238351x12328/$gene.gz | sort -k1,1) | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x "\t" $0}' | sort -k1,1 | join -t$'\t' - <(cat control_vector_averages.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | join -t$'\t' - <(cat control_vector_stdev.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $5 != 0 {print $1 "\t" $2 "\t" (($3 - $4) / $5)}' | gzip -c > shrna_sample_zscores/$gene.txt.gz
done
mkdir xpr_sample_zscores
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat sample_xpr.txt | sort -k1,1 | join -t$'\t' - <(zcat expression/level5_beta_trt_xpr_n142901x12328/$gene.gz | sort -k1,1) | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x "\t" $0}' | sort -k1,1 | join -t$'\t' - <(cat control_vector_averages.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | join -t$'\t' - <(cat control_vector_stdev.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $5 != 0 {print $1 "\t" $2 "\t" (($3 - $4) / $5)}' | gzip -c > xpr_sample_zscores/$gene.txt.gz
done
mkdir oe_sample_zscores
for gene in $(ls expression/level5_beta_ctl_n58022x12328/ | cut -d. -f1 | sort -u); do
cat sample_oe.txt | sort -k1,1 | join -t$'\t' - <(zcat expression/level5_beta_trt_oe_n34171x12328/$gene.gz | sort -k1,1) | awk 'BEGIN {FS = "_"} {x = $2 "_" $3; gsub(":.*", "", x); print x "\t" $0}' | sort -k1,1 | join -t$'\t' - <(cat control_vector_averages.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | join -t$'\t' - <(cat control_vector_stdev.txt | awk '$1 == "'$gene'"' | cut -f2- | sort -k1,1) | cut -f2- | awk 'BEGIN {FS = "\t"} $5 != 0 {print $1 "\t" $2 "\t" (($3 - $4) / $5)}' | gzip -c > oe_sample_zscores/$gene.txt.gz
done

#Get entity IDs for the perturbagens
mkdir -p id_mapping
for split in $(ls ../corpora/pubchem/split_100K_clean); do python3 ../src/clean_column.py <(cat sample_compound.txt | cut -f2 | sort -u | awk '{print $1 "\t" $1}') 1 | sort -k2,2 | join -t$'\t' -1 2 -2 2 - <(cat ../corpora/pubchem/split_100K_clean/$split | sort -k2,2); done > id_mapping/compound_pcid_options.txt
python3 ../src/resolve_synonyms.py <(cat id_mapping/compound_pcid_options.txt | sort -u | sort -k2,2 -k1,1) | cut -f1,3 | sort -u > id_mapping/compound_pcids.txt
#If multiple compound names map to the same PCID, use the one that is named the most often, and ignore the rest.
cat sample_compound.txt | cut -f2 | grep -v ' ' | sort | uniq -c | awk '{print $2 "\t" $1}' | sort -k1,1 | join -t$'\t' - <(cat id_mapping/compound_pcids.txt | sort -k1,1) | sort -k2,2gr -k1,1 | sort -k3,3 -u | cut -f1,3 | sort -u > id_mapping/compound_pcid_1to1.txt
rm id_mapping/compound_pcid_options.txt id_mapping/compound_pcids.txt
#Do the same thing with Entrez IDs for gene perturbations
for pert in shrna xpr oe; do
python3 ../src/clean_column.py <(cat sample_${pert}.txt | cut -f2 | grep -v ' ' | sort | uniq -c | awk '{print $2 "\t" $2 "\t" $1}') 0 | sort -k1,1 | join -t$'\t' -1 1 -2 2 - <(cat ../corpora/entrez/human_aliases_tall_clean.txt | sort -k2,2) | cut -f2- | sort -k2,2gr -k3,3 | sort -k1,1 -u | sort -k2,2gr -k1,1 | sort -k3,3 -u  | awk '{print $3 "\t" $1}' | sort -u > id_mapping/${pert}_entrez_1to1.txt
done

#Measure the differential expression of the supposed target gene in each perturbed sample
mkdir -p target_diff
for pert in shrna xpr oe; do
for gene in $(ls ${pert}_sample_zscores/ | cut -d. -f1 | sort -u | comm -12 - <(cat bestinferred_genes.txt | sort -u) | comm -12 - <(cat id_mapping/${pert}_entrez_1to1.txt | cut -f1 | sort -u)); do symbol=$(cat id_mapping/${pert}_entrez_1to1.txt | awk '$1 == "'$gene'"' | cut -f2 | sort -u | head -1); zcat ${pert}_sample_zscores/$gene.txt.gz | awk '$2 == "'$symbol'"' | cut -f2-; done > target_diff/${pert}_bestinferred.txt
for gene in $(ls ${pert}_sample_zscores/ | cut -d. -f1 | sort -u | comm -12 - <(cat landmark_genes.txt | sort -u) | comm -12 - <(cat id_mapping/${pert}_entrez_1to1.txt | cut -f1 | sort -u)); do symbol=$(cat id_mapping/${pert}_entrez_1to1.txt | awk '$1 == "'$gene'"' | cut -f2 | sort -u | head -1); zcat ${pert}_sample_zscores/$gene.txt.gz | awk '$2 == "'$symbol'"' | cut -f2-; done > target_diff/${pert}_landmark.txt
for gene in $(ls ${pert}_sample_zscores/ | cut -d. -f1 | sort -u | comm -23 - <(cat bestinferred_genes.txt landmark_genes.txt | sort -u) | comm -12 - <(cat id_mapping/${pert}_entrez_1to1.txt | cut -f1 | sort -u)); do symbol=$(cat id_mapping/${pert}_entrez_1to1.txt | awk '$1 == "'$gene'"' | cut -f2 | sort -u | head -1); zcat ${pert}_sample_zscores/$gene.txt.gz | awk '$2 == "'$symbol'"' | cut -f2-; done > target_diff/${pert}_inferred.txt
done

#For simplicity, get named (rather than ID'd) versions of DGIdb and Reactome
cat ../corpora/dgidb/mod_to_entrez.txt  | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat id_mapping/shrna_entrez_1to1.txt id_mapping/xpr_entrez_1to1.txt id_mapping/oe_entrez_1to1.txt | sort -k1,1) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 2 -2 2 <(cat id_mapping/compound_pcid_1to1.txt | sort -k2,2) - | cut -f2- | sort -u > id_mapping/dgidb_names.txt
cat ../corpora/dgidb/mod_to_entrez.txt | sort -k1,1 | join -t$'\t' -1 2 -2 1 <(cat id_mapping/compound_pcid_1to1.txt | sort -k2,2) - | cut -f2- | sort -u > id_mapping/dgidb_modnames.txt
cat ../corpora/reactome/reactome_entrez.txt  | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat id_mapping/shrna_entrez_1to1.txt id_mapping/xpr_entrez_1to1.txt id_mapping/oe_entrez_1to1.txt | sort -k1,1) - | cut -f2- | sort -k2,2 | join -t$'\t' -1 1 -2 2 <(cat id_mapping/shrna_entrez_1to1.txt id_mapping/xpr_entrez_1to1.txt id_mapping/oe_entrez_1to1.txt | sort -k1,1) - | cut -f2- | sort -u > id_mapping/reactome_names.txt
cat ../corpora/reactome/reactome_entrez.txt  | sort -k1,1 | join -t$'\t' <(cat id_mapping/shrna_entrez_1to1.txt id_mapping/xpr_entrez_1to1.txt id_mapping/oe_entrez_1to1.txt | sort -k1,1) - | cut -f2- | sort -u > id_mapping/reactome_modnames.txt

cd default
bash BUILD.sh
cd ../shrna_only
bash BUILD.sh
cd ../oe_corrected
bash BUILD.sh
cd ../mcf7
bash BUILD.sh
cd ../inferred
bash BUILD.sh
cd ..

