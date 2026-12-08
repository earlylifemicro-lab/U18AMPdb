#Taxonomic profiling and classification 

#1)GTDB-Tk (v2.5.2)
gtdbtk classify_wf --genome_dir /mnt/data/project/amp/MAGs/filter_gut/filter_Peng_2024/filter_Peng_batches/Peng_batch_002 --out_dir /mnt/data/project/amp/gtdb-tk/Peng_batch_002  --extension fa  --force --cpus 20 --tmpdir /mnt/data/project/amp/gtdb-tk/Peng_batch_002/tmp > /mnt/data/project/amp/gtdb-tk/Peng_batch_002/log/Peng_batch_002_log.txt


#2)MMseqs2 (v17-b804f) with “easy-taxonomy” mode
mmseqs easy-taxonomy /mnt/data/project/amp/megahit/milk/ERR10158142_final.contigs.fa  /mnt/data/database/mmseqs2/GTDB /mnt/data/project/amp/mmseqs2/ERR10158142 /mnt/data/project/amp/mmseqs2/mmseqs_tmp --threads 48 --tax-lineage 2 --orf-filter 1 --lca-ranks genus,family,order,class,phylum,superkingdom > /mnt/data/project/amp/mmseqs2/log/ERR10158142_log.txt 2>&1


#3)MetaPhlAn (v4.2.6) 
for f in /mnt/data/project/amp/kneaddata/milk/233_milk_sample/*_paired_1.fastq.gz
do
  a=${f%_paired_1.fastq.gz}
  b=$(basename "${f}")
  c=$(echo ${b} | cut -d_ -f1)
  echo metaphlan ${f},${a}_paired_2.fastq.gz --input_type fastq --index mpa_vJan26_CHOCOPhlAnSGB_202605 --db_dir /mnt/data/database/MetaPhlAn_426_db/ --mapout /mnt/data/project/amp/metaphlan/metaphlan_v426/milk/V426_milk_233/V426_${c}_bowtie2.bz2 --nproc 4 --output_file /mnt/data/project/amp/metaphlan/metaphlan_v426/milk/V426_milk_233/V426_${c}_profile.txt '>' /mnt/data/project/amp/metaphlan/metaphlan_v426/milk/V426_milk_233_log/V426_${c}_log.txt 2'>&'1
done > /mnt/data/project/amp/script/metaphlan/metaphlan_v426/V426_run_metaphlan4_milk_233.txt