#Sequencing data processing and genome quality assessment

#1) KneadData (v1.2.0)
for f in /mnt/data/*_1.fastq.gz
do
      a=${f%_1.fastq.gz} 
      b=$(basename "${f}")
      echo kneaddata --input1 ${f} --input2 ${a}_2.fastq.gz -db /mnt/data/database/kneaddata/human --threads 4 --reorder --run-fastqc-start --run-fastqc-end --remove-intermediate-output --trimmomatic /mnt/data/software/anaconda3/envs/kneaddata_120/share/trimmomatic-0.39-2 --output /mnt/data/project/amp/kneaddata/ '>' /mnt/data/project/amp/kneaddata/log/oral_log/${b%_1.fastq.gz}_log 2'>&'1
done > run_kneaddata.txt



#2) SortMeRNA (v4.3.7)
for f in /mnt/data/project/amp/kneaddata/37_DNA_RNA/37_RNA/*_R1_kneaddata_paired_1.fastq.gz
do
      a=${f%_R1_kneaddata_paired_1.fastq.gz} 
      b=$(basename "${f}")
      c=$(echo ${b} | cut -d "_" -f 1-3)
      echo sortmerna --ref /mnt/data/database/sortmeRNA_db/smr_v6.0.2_default_db/smr_v6.0.2_default_db.fasta --reads ${f} --reads ${a}_R1_kneaddata_paired_2.fastq.gz --workdir /mnt/data/project/amp/sortmeRNA/sortmeRNA_37/${c}_workdir --threads 4  -e 1e-5 --fastx --paired_in --out2 --other /mnt/data/project/amp/sortmeRNA/sortmeRNA_37/${c}_non_rRNA --aligned /mnt/data/project/amp/sortmeRNA/sortmeRNA_37/${c}_rRNA '>'  /mnt/data/project/amp/sortmeRNA/sortmeRNA_37_log/${c}_log.txt 2'>&'1
done > /mnt/data/project/amp/script/sortmeRNA/run_sortmeRNA_37_RNA.txt



#3) MEGAHIT (v1.2.9) 
for f in /mnt/data/project/amp/kneaddata/skin/*paired_1.fastq
do
    a=${f%_paired_1.fastq}_paired_2.fastq
    b=$(basename "${f}")
    c=$(echo ${b} | cut -d_ -f1)
    echo megahit -1 ${f} -2 ${a} -o /mnt/data/project/amp/megahit/skin/${c} -t 4 --min-contig-len 200 '>' /mnt/data/project/amp/megahit/log/skin_log/${c}_log.txt 2'>&'1

done > run_megahit_dump_skin.txt


#4) CheckM (v1.2.3) 
for f in /mnt/data/project/amp/MAGs/gut/part_*
do
    a=$(basename "${f}")
    mkdir -p /mnt/data/project/amp/checkm/result/${a}
    echo checkm lineage_wf -t 8 -x fa ${f} /mnt/data/project/amp/checkm/result/${a} '>' /mnt/data/project/amp/checkm/log/${a}_log.txt 2'>&'1
done  > run_checkm_Pasolli_2019.txt



#5) GUNC (v1.0.6)
gunc run --input_dir /mnt/data/project/amp/MAGs/gut/part_1/ --db_file /mnt/data/database/gunc_db_progenomes2.1.dmnd --threads 4 --detailed_output --temp_dir /mnt/data/project/amp/gun/part_1 --out_dir /mnt/data/project/amp/gun/part_1 >  /mnt/data/project/amp/gun/part_1/log_file.txt 2>&1