#Quantification of AMP gene coverage and abundance

#1)CoverM (v0.7.0)
bwa index 632751_cluster_smorf.fasta > 632751_cluster_smorf_log.txt 2>&1

for f in /mnt/data/public_data/fastq/*/*_kneaddata_paired_sorted_1.fastq.gz
do
    a=${f%_paired_sorted_1.fastq.gz}_paired_sorted_2.fastq.gz
    b=$(basename "${f%_kneaddata_paired_sorted_1.fastq.gz}")
    c=$(echo ${b} | cut -d_ -f1-5)
    echo coverm contig -1 ${f} -2 ${a} --reference /mnt/data/database/coverm_632751_cluster_smorf_index/632751_cluster_smorf.fasta --mapper bwa-mem --min-read-percent-identity 95 --min-read-aligned-percent 50 --min-covered-fraction 100 --methods rpkm --output-file /mnt/data/project/amp/coverM/all_U18AMPdb/coverm_result/new_632751/gut/${c}_coverm_rpkm_632751cluster.tsv --threads 4 '>' /mnt/data/project/amp/coverM/all_U18AMPdb/coverm_result/new_632751/log/gut/${c}_coverm_rpkm_632751cluster_log.txt '2>&1'
done > /mnt/data/project/amp/script/coverM/U18AMPdb/632751_cluster/run_coverm_632751cluster_6122gutsample.txt
