#Comparison with existing AMP databases

#1)  MMseqs2 (v17-b804f) with “easy-search” mode
mmseqs easy-search /mnt/data/project/amp/amp_cb/cd-hit_0.75_families/all_tissue/all_tissue_families.fasta /mnt/data/database/amp_index/AMPSphere_mmsqs_db/mmseqs_db/AMPSphere_latest.mmseqsdb /mnt/data/project/amp/homologs/AMPSphere/all_tissue_families_1 /mnt/data/project/amp/homologs/AMPSphere/tmp_1 -e 1e-5 --min-seq-id 0.75 --alignment-mode 3 --threads 48 > /mnt/data/project/amp/homologs/AMPSphere/all_tissue_families_1_log.txt 2>&1


#2)BLASTp (v2.12.0)

#for <30 aa:

blastp \
    -task blastp-short \
    -word_size 2 \
    -query /mnt/data/project/amp/14117841_AMPs/for_blast/14117841AMPs_maxlen_29aa.fasta \
    -db /mnt/data/project/amp/BLASTp/BLASTp_index/AEPs_BLASTp_db/AEPs_BLASTp_db \
    -evalue 0.05 \
    -max_hsps 1 \
    -num_threads 32 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp" \
    -out /mnt/data/project/amp/BLASTp/BLASTp_for_14117841AMPs_results/blastp-short_result/blastp_short_AEPsdb_out.tsv



#for ≥30 aa

blastp \
    -task blastp \
    -word_size 2 \
    -query /mnt/data/project/amp/14117841_AMPs/for_blast/AMPs_above_30aa.fasta \
    -db /mnt/data/project/amp/BLASTp/BLASTp_index/AEPs_BLASTp_db/AEPs_BLASTp_db \
    -evalue 0.05 \
    -max_hsps 1 \
    -num_threads 32 \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp" \
    -out /mnt/data/project/amp/BLASTp/BLASTp_for_14117841AMPs_results/blastp-above30aa_result/blastp_above_30aa_AEPsdb_out.tsv