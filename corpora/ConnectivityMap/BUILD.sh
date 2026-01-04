#Acquire the following files from https://clue.io/data/CMap2020#LINCS2020
#level5_beta_ctl_n58022x12328.gctx
#level5_beta_trt_oe_n34171x12328.gctx
#level5_beta_trt_sh_n238351x12328.gctx
#level5_beta_trt_xpr_n142901x12328.gctx
#level5_beta_trt_cp_n720216x12328.gctx
#siginfo_beta.txt
#geneinfo_beta.txt

#Remove the tags at the end
for file in $(ls | grep '?'); do mv $file $(echo $file | cut -d'?' -f1); done

#Check the md5 sums and make sure they were downloaded okay. If any are listed by this command, re-download them.
for file in $(ls | grep -wf <(cat checksums.txt | cut -f1)); do (md5sum $file | cut -d' ' -f1; cat checksums.txt | grep -w $file | cut -f2) | paste -sd$'\t' | awk '$1 != $2 {print "'$file'\t" $0}'; done
#The exception to this is the xpr file. The website says the checksum should be "c852ca26affaa144f1b042463036702b", but it's actually "f882dd971624d12f9e437b4017ace23c", as we have observed from downloading it multiple times.

