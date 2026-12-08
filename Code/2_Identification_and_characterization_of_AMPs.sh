#Identification and characterization of AMPs

#1)Prodigal (v2.6.3)
for f in /mnt/data/project/amp/MAGs/filter_skin/filter_Shen_2023/*fa
do
    a=$(basename "${f}" .fa)
    b=$(echo ${a} )
    echo prodigal -i ${f} -o /mnt/data/project/amp/prodigal/MAGs/skin/Shen_2023/${b}_gene.gff -d /mnt/data/project/amp/prodigal/MAGs/skin/Shen_2023/${b}_gene.fasta -a /mnt/data/project/amp/prodigal/MAGs/skin/Shen_2023/${b}_protein.fasta -p meta -m '>' /mnt/data/project/amp/prodigal/MAGs/log/skin/Shen_2023/${b}_log.txt '2>&1'
done > run_prodigal_skin_MAGs_Shen_2023.txt


#2)Macrel
for f in /mnt/data/project/amp/cd-hit/smorf_cluster/MAGs/Peng_2024/*clustered
do
    a=$(basename "${f}")
    b=$(echo ${a/_filtered_protein_clustered/})
    echo macrel peptides --fasta ${f} --output /mnt/data/project/amp/macrel/MAGs/Peng_2024/${b} -t 4 '>' /mnt/data/project/amp/macrel/MAGs/log/Peng_2024/${b}_log.txt '2>&1'
done > run_macrel_Peng_2024.txt


#3）iAMPCN
for f in /mnt/data/project/amp/cd-hit/cleaned_fasta/cleaned_skin/*clustered_cleaned.fasta
do
    a=$(basename "${f}")
    b=$(echo ${a} | cut -d_ -f1)
    echo python /mnt/data/project/amp/iAMPCN/predict.py -output_file_name /mnt/data/project/amp/iampcn/skin/${b} -test_fasta_file ${f} '>' /mnt/data/project/amp/iampcn/log/skin/${b}_log.txt '2>&1'
done > run_iampcn_dump_skin.txt


#4)CD-HIT (v4.8.1) 
cd-hit -i /mnt/data/project/amp/amp_cb/convert_to_letter/new_14095768/new_14095768AMPs_with_singleton_aa.fasta -o /mnt/data/project/amp/cd-hit/amp_cd-hit-8-letter/infant_cd-hit_0.75/new_14095768AMPs_with_singleton/new_with_singleton_cluster -c 0.75 -n 5 -d 0 -M 16000 -T 16 > /mnt/data/project/amp/cd-hit/amp_cd-hit-8-letter/infant_cd-hit_0.75/new_14095768AMPs_with_singleton/new_with_singleton_cluster_log.txt