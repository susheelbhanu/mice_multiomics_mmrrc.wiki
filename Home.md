# metaG/metaT to compare two gut microbiota profiles in mice
- Analyses stems from the integrated assembly protocols established in [IMP](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-1116-8) with the updated [IMP v3.0](https://imp3.readthedocs.io/en/impiris/)

# Gettting files
```
cd /scratch/users/sbusi
mkdir aaron_metaG && cd aaron_metaG

# getting download script
wget --no-check-certificate -O download.sh https://oc1.rnet.missouri.edu/index.php/s/If22gaJAqay9puD/download
bash download.sh

# creating symlinks
mkdir IMP3 && cd IMP3
ln -vs /scratch/users/sbusi/aaron_metaG/*.gz .

# Rename files; text to remove == "_S*_R*_fastq.gz.A-"
cd /scratch/users/sbusi/aaron_metaG/IMP3
for file in *R1*.gz; do [ -f "$file" ] || continue; mv -vf "$file" "${file//S*_R1_001.fastq.gz/R1.fastq.gz}"; done
for file in *R2*.gz; do [ -f "$file" ] || continue; mv -vf "$file" "${file//S*_R2_001.fastq.gz/R2.fastq.gz}"; done

# created a snakefile to copy all the necessary config and IMP3 files
si  # interactive session
conda activate snakemake
snakemake -rp --cores 1
```

# launching IMP
```
cd /scratch/users/sbusi/aaron_metaG/IMP3
for i in `cat sample_list`
do  
    chmod -R 775 $i/      # adding permissions
    cd $i
    sbatch ./launchIMP.sh
    cd /scratch/users/sbusi/aaron_metaG/IMP3
done

# jobIDs: 2179614 - 2179619

# removing corrupt MT files
cd /scratch/users/sbusi/aaron_metaG/IMP3
for i in `cat sample_list`
do  
    rm -v "$i"/run1/Preprocessing/mt*
    rm -v "$i"/run1/status/inputs.done
    rm -v "$i"/run1/status/mt*
    rm -v "$i"/slurm-*
done

# due to failing IMP3 on metaT testing VGs imp3
# imp3 is here: /mnt/irisgpfs/users/vgalata/projects/imp3
# I would copy the file config/launch.imp.sh so you can modify it if needed.
# change the databases path in the config to: "/work/projects/ecosystem_biology/local_tools/IMP3/databases"
# To test whether everything works, I would add -n to the snakemake call in launch.imp.sh.
# launch.imp.sh <your snakemake conda env> <your imp config> <your imp slurm config> <where to create snakemake's conda envs>
# you should be able to use config/slurm.config.yaml as your slurm config.
# In the imp3 repo above, the master branch is currently checked out with the commit hash d53b4f3 -- 
# this is the latest version
# you can check the commit hash by git describe --always
cd /scratch/users/sbusi/aaron_metaG/IMP3
git clone https://git-r3lab.uni.lu/IMP/imp3.git

cd /scratch/users/sbusi/aaron_metaG/IMP3/imp3
git describe --always
# d53b4f3

./config/launch.imp.sh snakemake_old config/config.imp.yaml config/slurm.config.yaml /scratch/users/sbusi/tools/snakemake_envs
```

## Testing rRNAs with bbmap
- rule: https://git-r3lab.uni.lu/susheel.busi/ont_pilot_gitlab/-/blob/bright_future/workflow/rules/preprocessing.smk#L74
- env: https://git-r3lab.uni.lu/susheel.busi/ont_pilot_gitlab/-/blob/bright_future/workflow/envs/bbmap.yaml
- config: https://git-r3lab.uni.lu/susheel.busi/ont_pilot_gitlab/-/blob/bright_future/config/gdb/config.yaml#L153
- you might  need to adjust the parameters: qin, qout, k
- the full path for the files is /work/projects/ecosystem_biology/local_tools/IMP3/databases/sortmerna

# SUCCESS
* 2020-12-20 11:28:02
* IMP3 ran successfully with the following two changes
* 1. adding merge="" in the config.yaml file, under Assembly
* 2. adding TMPDIR=tmp in the runIMP.sh file
* Downstream analyses below

# Read Counts
- metaG
```
for file in `cat sample_list`
do 
    echo $file
    grep 'mg.r1.trimmed.fq' "$file"/run1/Stats/mg/mg.read_counts.txt
    grep 'mg.r2.trimmed.fq' "$file"/run1/Stats/mg/mg.read_counts.txt
done | sed 's/Preprocessing\/mg.r1.trimmed.fq/mg_r1/g' \
    | sed 's/Preprocessing\/mg.r2.trimmed.fq/mg_r2/g' | paste - - - > mgmt_read_counts.txt
```
- metaT
```
for file in `cat sample_list`
do 
    echo $file
    grep 'mt.r1.trimmed.fq' "$file"/run1/Stats/mt/mt.read_counts.txt
    grep 'mt.r2.trimmed.fq' "$file"/run1/Stats/mt/mt.read_counts.txt
done | sed 's/Preprocessing\/mt.r1.trimmed.fq/mt_r1/g' \
    | sed 's/Preprocessing\/mt.r2.trimmed.fq/mt_r2/g' | paste - - - >> mgmt_read_counts.txt
```

# Bins    
- Getting the list of Bins
```
cd /work/projects/nomis/aaron_metaG/IMP3
for i in `cat list`
do 
    ls -l "$i"/run1/Binning/selected_DASTool_bins | grep '^d' | cut -d ' ' -f 12 > "$i"_bin_list
done

# needed to re-run following manually due to some weird space
# legacy code for future reference: 
# ls -l NEB1_MG_S16/run1/Binning/selected_DASTool_bins | grep '^d' | cut -d ' ' -f 13 > NEB1_MG_S16_bin_list

for file in `cat list`
do 
    cd "$file"/run1/Binning/
    for i in `cat /work/projects/nomis/aaron_metaG/IMP3/"$file"_bin_list`
    do 
        echo "$i"
        cat selected_DASTool_bins/"$i"/GTDB/gtdbtk.bac120.summary.tsv \
            | grep 's__*' | cut -f1-2 | sed '/^user*/d'
    done | grep -B1 'contig' | sed '/^--/d' | paste - - | awk '{print $0=$1"\t"$3}' > "$file"_gtdbtk_classification.txt
    cp "$file"_gtdbtk_classification.txt /work/projects/nomis/aaron_metaG/IMP3/
    cd /work/projects/nomis/aaron_metaG/IMP3
done
```

# Merging taxonomy with bin abundance
- getting the contig depths for each bin
```
mkdir abundance
for file in `cat list`
do 
    for i in `cat /work/projects/nomis/aaron_metaG/IMP3/"$file"_bin_list`
    do 
        for header in $(grep ">" /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Binning/selected_DASTool_bins/"$i".contigs.fa | cat | sed 's/^>//')
        do 
            grep -w "$header" /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Stats/mg/mgmt.assembly.contig_depth.txt >> abundance/"$file"_"$i"_abundance.txt
        done
    done 
done

# Calculate average coverage depth
for file in `cat list`
do 
    for i in `cat /work/projects/nomis/aaron_metaG/IMP3/"$file"_bin_list`
    do 
        echo "$file"
        echo "$i"
        awk '{ total += $2 } END { print total/NR }' abundance/"$file"_"$i"_abundance.txt
    done 
done | paste - - - | sed $'1 i\\\nsample\tbin\tabundance' > aaron_bin_abundances.txt

# combine all gtdbtk taxonomy files into one, and give it a header
cat *_gtdbtk_classification.txt | sed $'1 i\\\nbin\ttaxonomy' > aaron_bin_taxonomy.txt

# merging taxonomy and abundance files
awk '{print $0=$2"\t"$1"\t"$3}' aaron_bin_abundances.txt > aaron_bin_abundances_ordered.txt

awk -F'\t' 'NR==FNR{a[$1]=$2"\t"$1"\t"$3; next} ($1 in a){print a[$1]"\t"$2}' \
    aaron_bin_abundances_ordered.txt aaron_bin_taxonomy.txt > merged_aaron_taxonomy_abundance.txt

# Merging completion, dastool summary etc. 
for file in `cat list`
do
    cat /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Binning/selected_DASTool_summary.txt >> bin_dastool_summary.txt
done

sed -i '1b;/^bin\t/d' bin_dastool_summary.txt       # remove lines starting with "bin" apart from first lines

awk '{print $2"\t"$1"\t"$3"\t"$4}' merged_aaron_taxonomy_abundance.txt > bin_taxonomy.txt

awk -F'\t' 'NR==FNR{a[$1]=$1"\t"$2"\t"$3"\t"$4; next} ($1 in a){print a[$1]"\t"$0}' \
    bin_taxonomy.txt bin_dastool_summary.txt  | cut --complement -f5  > aaron_bin_abund_comp_taxon.txt

# the file "aaron_bin_abund_comp_taxon.txt" used for visualisation in R
```

# KEGG counts 
- getting all the KEGG counts for each sample
```
cd /work/projects/nomis/aaron_metaG/IMP3
# metaG
for file in `cat list`
do
    tail -n +2  /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Analysis/annotation/mg.KEGG.counts.tsv | grep -E '\bK' | awk -F'\t' '{print $1"\t"$7}' > "$file"_mg_KEGG_counts
done

# metaT
for file in `cat list`
do
    tail -n +2  /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Analysis/annotation/mt.KEGG.counts.tsv | grep -E '\bK' | awk -F'\t' '{print $1"\t"$7}' > "$file"_mt_KEGG_counts
done

cp /work/projects/ecosystem_biology/COSMIC/2019_COSMIC_Analysis/kegg_counts/pathway2hierarchy.txt .

# combining all samples KEGG counts
# did this twice - 1. for "$file"_mg_KEGG_counts and 2. for "$file"_mt_KEGG_counts
conda activate renv
R 
library(tidyverse)

x1 <- read.table("GM1a_mt_KEGG_counts", header = FALSE, sep = "\t")
x2 <- read.table("GM1b_mt_KEGG_counts", header = FALSE, sep = "\t")
x3 <- read.table("GM1c_mt_KEGG_counts", header = FALSE, sep = "\t")
x4 <- read.table("GM4a_mt_KEGG_counts", header = FALSE, sep = "\t")
x5 <- read.table("GM4b_mt_KEGG_counts", header = FALSE, sep = "\t")
x6 <- read.table("GM4c_mt_KEGG_counts", header = FALSE, sep = "\t")

x1$Sample <- "GM1a"
x2$Sample <- "GM1b"
x3$Sample <- "GM1c"
x4$Sample <- "GM4a"
x5$Sample <- "GM4b"
x6$Sample <- "GM4c"

df_list <-list(x1,x2,x3,x4,x5,x6)
trial <- Reduce(rbind, df_list)
trial <- trial %>% group_by(V1, Sample) %>% summarise(V2=sum(V2))
trial <- trial %>% spread(Sample,V2)
trial[is.na(trial)]<-0

x <- trial
x <- as.data.frame(x)
rownames(x) <- x$V1
x$V1=NULL

write.table(x, file = "aaron_metaT_KEGG_counts_merged.txt", sep = "\t", quote = FALSE)
q()
# edited the aaron_metaG_KEGG_counts_merged.txt and aaron_metaT_KEGG_counts_merged.txt files to include "KEGG" in first row/column

# Merging the KEGG counts files with the pathways list
sed 's/K//' aaron_metaG_KEGG_counts_merged.txt > aaron_mg_KEGG_merged.txt
sed 's/K//' aaron_metaT_KEGG_counts_merged.txt > aaron_mt_KEGG_merged.txt

join -t$'\t' -1 1 -2 1 -o 1.2 2.2 2.3 2.4 2.5 2.6 2.7 \
        <(sort -t$'\t' -k1 pathway2hierarchy.txt) <(sort -t$'\t' -k1 aaron_mg_KEGG_merged.txt) > aaron_mg_KEGG_merged_pathways.txt

join -t$'\t' -1 1 -2 1 -o 1.2 2.2 2.3 2.4 2.5 2.6 2.7 \
        <(sort -t$'\t' -k1 pathway2hierarchy.txt) <(sort -t$'\t' -k1 aaron_mt_KEGG_merged.txt) > aaron_mt_KEGG_merged_pathways.txt
# edited the above script to change correct paths and filenames
# Output files include the following:
# "$file"_kegg_pathway_summary.txt

# Following files downloaded to desktop to run analyses in R
# 1. "$file"_KEGG_counts
# 2. aaron_bin_abund_comp_taxon.txt
# 3. aaron_mg_KEGG_merged_pathways.txt
# 4. aaron_mt_KEGG_merged_pathways.txt
```

# aaron Bin Analyses
- Comparing all the bins from the different mice methods
```
cd /work/projects/nomis/aaron_metaG/IMP3
mkdir bins

for file in `cat list`
do 
    for i in `cat /work/projects/nomis/aaron_metaG/IMP3/"$file"_bin_list`
    do 
        ln -vs /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Binning/selected_DASTool_bins/"$i".contigs.fa \
            /work/projects/nomis/aaron_metaG/IMP3/bins/"$file"_"$i".contigs.fa 
    done
done 

# copying sourmash files from "Datasets_external" and edited as needed
cd /work/projects/nomis/aaron_metaG/IMP3/bins
cp ../list .
for file in `cat list`
do 
    cp ../"$file"_bin_list .
done

# Running sourmash
si10        # interactive session
conda activate sourmash
sourmash compute -k 31 *.fa
sourmash compare *.sig -o aaron_sourmash_comp
sourmash compare *.sig --csv aaron_sourmash_comp.csv
# saving labels to: aaron_sourmash_comp.labels.txt
# saving distance matrix to: aaron_sourmash_comp
sourmash plot aaron_sourmash_comp --labels
# saving histogram of matrix values => aaron_sourmash_comp.hist.png
# wrote dendrogram to: aaron_sourmash_comp.dendro.png
# wrote numpy distance matrix to: aaron_sourmash_comp.matrix.png
sourmash plot aaron_sourmash_comp --labels --pdf
# saving histogram of matrix values => aaron_sourmash_comp.hist.pdf
# wrote dendrogram to: aaron_sourmash_comp.dendro.pdf
# wrote numpy distance matrix to: aaron_sourmash_comp.matrix.pdf

# downloaded the aaron_sourmash_comp.csv matrix and visualised in R
```

# QUAST 
```
si10 
cd /work/projects/nomis/aaron_metaG/IMP3
mkdir quast
cp /work/projects/nomis/aaron_metaG/IMP3/list /work/projects/nomis/aaron_metaG/IMP3/quast/
cd /work/projects/nomis/aaron_metaG/IMP3/quast
conda activate quast 
#quast-download-gridss       # only run when setting up quast
#quast-download-silva       # only run when setting up quast
#quast-download-busco       # only run when setting up quast

# Getting assembly files and running quast for metagenomes
for file in `cat list`
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Assembly/mgmt.assembly.merged.fa /work/projects/nomis/aaron_metaG/IMP3/quast/"$file"_mg.assembly.merged.fa
done

metaquast.py --max-ref-number 0 --threads 28 *assembly.merged.fa -o aaron_quast_results

# RESULTS:
#   Text versions of total report are saved to /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/quast/aaron_quast_results/report.txt, report.tsv, and report.tex
#   Text versions of transposed total report are saved to /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/quast/aaron_quast_results/transposed_report.txt, transposed_report.tsv, and transposed_report.tex
#   HTML version (interactive tables and plots) is saved to /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/quast/aaron_quast_results/report.html
#   PDF version (tables and plots) is saved to /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/quast/aaron_quast_results/report.pdf
#   Icarus (contig browser) is saved to /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/quast/aaron_quast_results/icarus.html
#   Log is saved to /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/quast/aaron_quast_results/quast.log
# Downloaded to Desktop: "/Users/susheel.busi/Documents/R_data/Aaron_Ericsson/metaG_metaT_dec_2020"
```

# mOTUS 
- collecting all the mOTU information for barplots/heatmaps
```
cd /work/projects/nomis/aaron_metaG/IMP3
mkdir motus 

# gathering all motu counts with 'species' resolution
for file in `cat sample_list`
do
  awk '/s__/' "$file"/run1/Analysis/taxonomy/mOTUs/mg.mOTU.counts.tsv > motus/"$file"_motu_counts.txt 
done

# downloaded the files to the Desktop and worked in R to make the motu figures
```

# BIN ABUNDANCE/COVERAGE
- Estimating bin abundances
```
cd /work/projects/nomis/aaron_metaG/IMP3
si4    # interactive session
# Thanks to the new IMP3, the coverages for the bins are already calculated in the following files:
# "$sample"/run1/Stats/mg/mg.bins.tsv
# Example below to figure out which columns we need
WORD="bin"; head -n1 GM1a/run1/Stats/mgmt/mgmt.bins.tsv | tr "\t" "\n" | grep -n $WORD
# 3
WORD="Coverage"; head -n1 GM1a/run1/Stats/mgmt/mgmt.bins.tsv | tr "\t" "\n" | grep -n $WORD
# 32
WORD="classification"; head -n1 GM1a/run1/Stats/mgmt/mgmt.bins.tsv | tr "\t" "\n" | grep -n $WORD
# 35

# getting coverages for bins from each sample
mkdir coverages 
for file in `cat sample_list`
do
  awk -F"\t" '{print $0=$1"\t"$3"\t"$32}' "$file"/run1/Stats/mgmt/mgmt.bins.tsv | awk -F'\t' '$1!=""' | awk '{print $0=$2"\t"$3}' |\
    sed 1d > coverages/"$file"_coverages.txt
done
```

# Pfam COUNTS
```
cd /work/projects/nomis/aaron_metaG/IMP3
mkdir Pfam

for file in `cat sample_list`
do 
    cp -v "$file"/run1/Analysis/annotation/mg.Pfam_A.counts.tsv Pfam/"$file"_mg_Pfam_counts.tsv
    cp -v "$file"/run1/Analysis/annotation/mt.Pfam_A.counts.tsv Pfam/"$file"_mt_Pfam_counts.tsv
done

srun -p interactive -t 4:00:00 -N1 -n 4 --pty bash -i 
cd /work/projects/nomis/aaron_metaG/IMP3/Pfam

# Merging all Pfam counts together
conda activate renv
R
library(tidyverse)

x1 <- read.table("GM1a_mt_Pfam_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "Pfam" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(Pfam, tpm)
x2 <- read.table("GM1b_mt_Pfam_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "Pfam" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(Pfam, tpm)
x3 <- read.table("GM1c_mt_Pfam_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "Pfam" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(Pfam, tpm)
x4 <- read.table("GM4a_mt_Pfam_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "Pfam" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(Pfam, tpm)
x5 <- read.table("GM4b_mt_Pfam_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "Pfam" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(Pfam, tpm)
x6 <- read.table("GM4c_mt_Pfam_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "Pfam" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(Pfam, tpm)

x1$Sample <- "GM1a"
x2$Sample <- "GM1b"
x3$Sample <- "GM1c"
x4$Sample <- "GM4a"
x5$Sample <- "GM4b"
x6$Sample <- "GM4c"

df_list <-list(x1,x2,x3,x4,x5,x6)
trial <- Reduce(rbind, df_list)
trial <- trial %>% group_by(Pfam, Sample) %>% summarise(tpm=sum(tpm))
trial <- trial %>% spread(Sample,tpm)
trial[is.na(trial)]<-0

x <- trial
x <- x[,c("Pfam",
"GM1a",
"GM1b",
"GM1c",
"GM4a",
"GM4b",
"GM4c")]

write.table(x, file = "aaron_metaT_Pfam.txt", sep = "\t", quote = FALSE, row.names = FALSE)
quit()
# Downloaded the "aaron_metaG_Pfam.txt" and "aaron_metaT_Pfam.txt" files to R for visualization
# repeat the same as above, but replace "select(Pfam, count)"  with "select(Pfam, tpm)" and save the files as "nomis_merged_Pfam.txt"
```

# dbCAN/CAZyme COUNTS 
- CAZyme abundances
```
cd /work/projects/nomis/aaron_metaG/IMP3/
mkdir dbcan

for file in `cat sample_list`
do 
    cp -v "$file"/run1/Analysis/annotation/mg.dbCAN.counts.tsv dbcan/"$file"_mg_dbcan_counts.tsv
    cp -v "$file"/run1/Analysis/annotation/mt.dbCAN.counts.tsv dbcan/"$file"_mt_dbcan_counts.tsv
done

srun -p interactive -t 4:00:00 -N1 -n 4 --pty bash -i 
cd /work/projects/nomis/aaron_metaG/IMP3/dbcan

# Merging all dbcan counts together
conda activate renv
R
library(tidyverse)

x1 <- read.table("GM1a_mt_dbcan_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "dbcan" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(dbcan, tpm)
x2 <- read.table("GM1b_mt_dbcan_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "dbcan" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(dbcan, tpm)
x3 <- read.table("GM1c_mt_dbcan_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "dbcan" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(dbcan, tpm)
x4 <- read.table("GM4a_mt_dbcan_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "dbcan" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(dbcan, tpm)
x5 <- read.table("GM4b_mt_dbcan_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "dbcan" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(dbcan, tpm)
x6 <- read.table("GM4c_mt_dbcan_counts.tsv", skip = 2, header = F, sep="\t") %>% select(V1, V6, V7) %>% rename(., "dbcan" = V1, "length" = V6, "count" = V7) %>% mutate(rpk=(count/(length/1000))) %>% mutate(tpm=(rpk/(sum(rpk)/1000000))) %>% select(dbcan, tpm)

x1$Sample <- "GM1a"
x2$Sample <- "GM1b"
x3$Sample <- "GM1c"
x4$Sample <- "GM4a"
x5$Sample <- "GM4b"
x6$Sample <- "GM4c"

df_list <-list(x1,x2,x3,x4,x5,x6)
trial <- Reduce(rbind, df_list)
trial <- trial %>% group_by(Pfam, Sample) %>% summarise(tpm=sum(tpm))
trial <- trial %>% spread(Sample,tpm)
trial[is.na(trial)]<-0

x <- trial
x <- x[,c("dbcan",
"GM1a",
"GM1b",
"GM1c",
"GM4a",
"GM4b",
"GM4c")]

write.table(x, file = "aaron_metaT_dbcan.txt", sep = "\t", quote = FALSE, row.names = FALSE)
quit()

# Downloaded the "aaron_metaG_dbcan.txt" and "aaron_metaT_dbcan.txt" files to R for visualization
```

# GTDBtk 
- Ran GTDBtk and CheckM on the bins by creating a Snakefile
- Reason: IMP3 gtdbtk does not have species level classification
- Downloaded the following file to the DESKTOP and merged with exisiting MAGs classification and abundance in R
- "/work/projects/nomis/aaron_metaG/IMP3/gtdbtk_output/classify/gtdbtk.bac120.summary.tsv"
- saved file to: "/Users/susheel.busi/Documents/R_data/Aaron_Ericsson/metaG_metaT_dec_2020/bins"
```
cd /work/projects/nomis/aaron_metaG/IMP3/
(date && checkm bin_qa_plot --image_type png --width 8 --dpi 200 --font_size 8 -x fa -q checkm_output $(dirname gtdbtk_bins/GM4c_P99.2.contigs.fa) checkm_plots && date)
Activating conda environment: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/.snakemake/conda/767469bd
# checkm bin_qa_plot discontinued after newest update
```


# Saccharimonadaceae bins 
- Saccharimonadaceae  is enriched
- So, using anvi'o to further analyse the strains
```
cd /work/projects/nomis/aaron_metaG/IMP3
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i    # interactive
# getting the Saccharimonadaceae bin names from R

mkdir Saccharimonadaceae
cd /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae 
conda activate anvio-6.2
# renaming files to make it easier downstream
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM1a_G75.2.2.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1a_G75.2.2.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM1a_G75.2.1.2.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1a_G75.2.1.2.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM1b_G3.2.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1b_G3.2.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM1c_G16.2.2.2.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1c_G16.2.2.2.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM1c_maxbin_res.067.fasta_sub.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1c_maxbin_res.067.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM4a_G33.2.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4a_G33.2.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM4a_G33.1.2.2.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4a_G33.1.2.2.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM4b_maxbin_res.110.fasta_sub.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4b_maxbin_res.110.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM4b_G53.2.1.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4b_G53.2.1.fa
cp -v /work/projects/nomis/aaron_metaG/IMP3/bins/GM4c_maxbin_res.107.fasta.contigs.fa /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4c_maxbin_res.107.fa

ls -1 *.fa | sed 's/\.fa//g' > list

# generating contigs databases for anvio
for i in `cat list`
do
    anvi-gen-contigs-database -f "$i".fa -o "$i".db -n "$i"
done

# created a file "saccharimonadaceae-genomes.txt" with the following:
awk -v PWD="$PWD" '{print $0=$1"\t"ENVIRON["PWD"]"/"$1}' list | \
    awk -F'\t' -vOFS='\t' '{gsub(/\./,"_",$1); print}' | \
    sed 's/$/\.db/' | sed $'1 i\\\nname\tcontigs_db_path' > saccharimonadaceae-genomes.txt

# name    contigs_db_path
# GM1a_G75_2_1_2  /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1a_G75.2.1.2.db
# GM1a_G75_2_2    /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1a_G75.2.2.db
# GM1b_G3_2       /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1b_G3.2.db
# GM1c_G16_2_2_2  /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1c_G16.2.2.2.db
# GM1c_maxbin_res_067     /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM1c_maxbin_res.067.db
# GM4a_G33_1_2_2  /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4a_G33.1.2.2.db
# GM4a_G33_2      /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4a_G33.2.db
# GM4b_G53_2_1    /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4b_G53.2.1.db
# GM4b_maxbin_res_110     /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4b_maxbin_res.110.db
# GM4c_maxbin_res_107     /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/GM4c_maxbin_res.107.db

# setting up NCBI cogs
anvi-setup-ncbi-cogs -T 24 # only run this once for all time

# running COG and HMM annotations (takes a while, so may have to restart the interactive session)
for i in `cat list`
do
    anvi-run-ncbi-cogs -c "$i".db -T 24
    anvi-run-hmms -c "$i".db -T 24
done

# storing all genomes together
anvi-gen-genomes-storage -e saccharimonadaceae-genomes.txt -o saccharimonadaceae-GENOMES.db
# * GM1a_G75_2_1_2 is stored with 814 genes (34 of which were partial)
# * GM1a_G75_2_2 is stored with 962 genes (25 of which were partial)
# * GM1b_G3_2 is stored with 996 genes (31 of which were partial)
# * GM1c_G16_2_2_2 is stored with 959 genes (28 of which were partial)
# * GM1c_maxbin_res_067 is stored with 856 genes (56 of which were partial)
# * GM4a_G33_1_2_2 is stored with 911 genes (56 of which were partial)
# * GM4a_G33_2 is stored with 738 genes (34 of which were partial)
# * GM4b_G53_2_1 is stored with 877 genes (60 of which were partial)
# * GM4b_maxbin_res_110 is stored with 833 genes (50 of which were partial)
# * GM4c_maxbin_res_107 is stored with 722 genes (39 of which were partial)

# Running pangenome analysis
anvi-pan-genome -g saccharimonadaceae-GENOMES.db -n "Saccharimonadaceae_bins" \
    --output-dir saccharimonadaceae_pangenome_output --num-threads 24 --minbit 0.5 --mcl-inflation 10 \
        --exclude-partial-gene-calls --overwrite-output-destinations

# log file: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/saccharimonadaceae_pangenome_output/log.txt

# created "additional layer data" with file name: saccharimonadaceae_layer-additional-data.txt
anvi-import-misc-data saccharimonadaceae_layer-additional-data.txt \
                      -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db \
                      --target-data-table layers


# saccharimonadaceae_layer-additional-data.txt
bin     group   abundance
GM1a_G75_2_1_2  GM1     152.52
GM1a_G75_2_2    GM1     36.04
GM1b_G3_2       GM1     89.91
GM1c_G16_2_2_2  GM1     157.12
GM1c_maxbin_res_067     GM1     23.99
GM4a_G33_1_2_2  GM4     58.43
GM4a_G33_2      GM4     15.87
GM4b_G53_2_1    GM4     11.99
GM4b_maxbin_res_110     GM4     22.27
GM4c_maxbin_res_107     GM4     18.94

* # display pangenome. if this does not work, follow the below Alternate viewing method
* # re-open the terminal and login with the following:
* ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
* # NOTE: change "iris-001" to whichever node the in above line

si     # interactive session
# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae
conda activate anvio-6.2
# run the pangenome interactive and make changes as needed
anvi-display-pan -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db -g saccharimonadaceae-GENOMES.db --server-only -P 8080
# on DESKTOP in chrome: go to "http://localhost:20202/"
# created bins and "stored the collection" as "default"
### IRIS having issues with SSH-tunneling, so downloaded the "Saccharimonadaceae" folder to the DESKTOP and ran the pangenome there

# Computing ANI and functional differences
# based on here: https://merenlab.org/data/spiroplasma-pangenome/
anvi-compute-genome-similarity -e saccharimonadaceae-genomes.txt \
    -o ANI -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db -T 4

anvi-get-sequences-for-gene-clusters -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db \
                                     -g saccharimonadaceae-GENOMES.db \
                                     --min-num-genomes-gene-cluster-occurs 2 \
                                     --max-num-genes-from-each-genome 1 \
                                     --concatenate-gene-clusters \
                                     --output-file saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs.fa

# All gene clusters (2255) ....................................: GC_00002224, GC_00000678, GC_00001216, (... 2252 more (`--debug` will show all))
# Gene clusters that passed the filter (1616) .................: GC_00000678, GC_00001216, GC_00000960, (... 1613 more (`--debug` will show all))
# Genes clusters that failed the filter (639) .................: GC_00002224, GC_00001734, GC_00001764, (... 636 more (`--debug` will show all))

# INFO
# ===============================================
# Your filters resulted in 1616 gene clusters that contain a total of 16160 genes.
# for downstream analyses. Just so you know.

trimal -in saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs.fa \
       -out saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa \
       -gt 0.50

iqtree -s saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa \
       -nt 1 \
       -m WAG \
       -bb 1000

# Analysis results written to:
#   IQ-TREE report:                saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.iqtree
#   Maximum-likelihood tree:       saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.treefile
#   Likelihood distances:          saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.mldist

# Ultrafast bootstrap approximation results written to:
#   Split support values:          saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.splits.nex
#   Consensus tree:                saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.contree
#   Screen log file:               saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.log

# generate the file
echo -e "item_name\tdata_type\tdata_value" \
         > Saccharimonadaceae-phylogenomic-layer-order.txt

# add the newick tree as an order
echo -e "SCGs_Bayesian_Tree\tnewick\t`cat saccharimonadaceae_pangenome_output/saccharimonadaceae-SCGs-clean.fa.contree`" \
        >> Saccharimonadaceae-phylogenomic-layer-order.txt

# import the layers order file
anvi-import-misc-data -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db \
                      -t layer_orders Saccharimonadaceae-phylogenomic-layer-order.txt

# displaying the pangenome
anvi-display-pan -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db \
    -g saccharimonadaceae-GENOMES.db --server-only -P 8080

# from here: http://merenlab.org/2016/11/08/pangenomics-v2/#running-a-pangenome-analysis
# additional functional analyses
anvi-get-enriched-functions-per-pan-group -p saccharimonadaceae_pangenome_output/Saccharimonadaceae_bins-PAN.db \
                                          -g saccharimonadaceae-GENOMES.db \
                                          --category group \
                                          --annotation-source COG_FUNCTION \
                                          -o saccharimonadaceae-PAN-enriched-functions-group.txt \
                                          --functional-occurrence-table-output saccharimonadaceae-functions-occurrence-frequency.txt

# downloading all files to DESKTOP
# on the desktop - do the following:
```
* Notes
* 1. 
* 2. Running other analyses and figures in R


# Muribaculaceae bins 
* Date: 2021-01-06 09:39:08
* Using anvi'o to further analyse the strains
```
cd /work/projects/nomis/aaron_metaG/IMP3
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i    # interactive
# getting the Muribaculaceae bin names from R

mkdir Muribaculaceae
cd /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae 
conda activate anvio-7
# symlinking and renaming files to make it easier downstream
for file in $(cat bins)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/bins/"$file".fa /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/.
done

# renaming
for file in *.fa
do 
    rename ".contigs" "" "$file" 
done

ls -1 *.fa | sed 's/\b\.fa\b//g' > list
# sed 's/contigs/fa/g' bins > list      # alternate method to make the 'list' file

## Anvi'o steps below
# generating contigs databases for anvio
for i in `cat list`
do
    anvi-gen-contigs-database -f "$i".fa -o "$i".db -n "$i"
done

# created a file "muribaculaceae-genomes.txt" with the following:
awk -v PWD="$PWD" '{print $0=$1"\t"ENVIRON["PWD"]"/"$1}' list | \
    awk -F'\t' -vOFS='\t' '{gsub(/\./,"_",$1); print}' | \
    sed 's/$/\.db/' | sed $'1 i\\\nname\tcontigs_db_path' > muribaculaceae-genomes.txt

# name    contigs_db_path
# GM1a_P119       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1a_P119.db
# GM1a_P40        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1a_P40.db
# GM1a_P49_sub    /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1a_P49_sub.db
# GM1a_P82        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1a_P82.db
# GM1a_P95        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1a_P95.db
# GM1b_G40_1      /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1b_G40.1.db
# GM1b_G92        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1b_G92.db
# GM1b_P7_2       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1b_P7.2.db
# GM1b_P75        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1b_P75.db
# GM1b_P88        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1b_P88.db
# GM1c_G39        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1c_G39.db
# GM1c_P20        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1c_P20.db
# GM1c_P48_1      /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1c_P48.1.db
# GM1c_P54        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1c_P54.db
# GM1c_P68        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM1c_P68.db
# GM4a_G147       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_G147.db
# GM4a_G182       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_G182.db
# GM4a_G41        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_G41.db
# GM4a_G4 /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_G4.db
# GM4a_P113_1_2_1_2       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_P113.1.2.1.2.db
# GM4a_P146       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_P146.db
# GM4a_P193       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_P193.db
# GM4a_P45_2_1_1  /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_P45.2.1.1.db
# GM4a_P45_2_2    /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4a_P45.2.2.db
# GM4b_G167_1     /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_G167.1.db
# GM4b_G35_2      /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_G35.2.db
# GM4b_maxbin_res_029_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_maxbin_res.029.fasta_sub.db
# GM4b_maxbin_res_043_fasta       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_maxbin_res.043.fasta.db
# GM4b_maxbin_res_049_fasta       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_maxbin_res.049.fasta.db
# GM4b_maxbin_res_061_fasta       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_maxbin_res.061.fasta.db
# GM4b_P122       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_P122.db
# GM4b_P128       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4b_P128.db
# GM4c_G132       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_G132.db
# GM4c_G25_1_1    /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_G25.1.1.db
# GM4c_G53_1_1_2  /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_G53.1.1.2.db
# GM4c_maxbin_res_021_fasta       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_maxbin_res.021.fasta.db
# GM4c_maxbin_res_075_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_maxbin_res.075.fasta_sub.db
# GM4c_P105       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P105.db
# GM4c_P113_sub   /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P113_sub.db
# GM4c_P136       /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P136.db
# GM4c_P75_2      /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P75.2.db
# GM4c_P81        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P81.db
# GM4c_P84        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P84.db
# GM4c_P85        /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/GM4c_P85.db
# setting up NCBI cogs
anvi-setup-ncbi-cogs -T 24 # only run this once for all time

# running COG and HMM annotations (takes a while, so may have to restart the interactive session)
for i in `cat list`
do
    anvi-run-ncbi-cogs -c "$i".db -T 24
    anvi-run-hmms -c "$i".db -T 24
done

# storing all genomes together
anvi-gen-genomes-storage -e muribaculaceae-genomes.txt -o muribaculaceae-GENOMES.db
# * GM1a_P119 is stored with 1,783 genes (28 of which were partial)
# * GM1a_P40 is stored with 2,151 genes (29 of which were partial)
# * GM1a_P49_sub is stored with 2,140 genes (293 of which were partial)
# * GM1a_P82 is stored with 1,895 genes (63 of which were partial)
# * GM1a_P95 is stored with 2,146 genes (69 of which were partial)
# * GM1b_G40_1 is stored with 2,256 genes (50 of which were partial)
# * GM1b_G92 is stored with 1,889 genes (22 of which were partial)
# * GM1b_P75 is stored with 1,928 genes (47 of which were partial)
# * GM1b_P7_2 is stored with 1,906 genes (71 of which were partial)
# * GM1b_P88 is stored with 2,231 genes (72 of which were partial)
# * GM1c_G39 is stored with 1,775 genes (34 of which were partial)
# * GM1c_P20 is stored with 2,408 genes (36 of which were partial)
# * GM1c_P48_1 is stored with 1,939 genes (68 of which were partial)
# * GM1c_P54 is stored with 2,021 genes (44 of which were partial)
# * GM1c_P68 is stored with 2,150 genes (38 of which were partial)
# * GM4a_G147 is stored with 1,765 genes (43 of which were partial)
# * GM4a_G182 is stored with 1,695 genes (47 of which were partial)
# * GM4a_G4 is stored with 1,659 genes (36 of which were partial)
# * GM4a_G41 is stored with 2,162 genes (30 of which were partial)
# * GM4a_P113_1_2_1_2 is stored with 1,868 genes (31 of which were partial)
# * GM4a_P146 is stored with 1,919 genes (29 of which were partial)
# * GM4a_P193 is stored with 2,212 genes (28 of which were partial)
# * GM4a_P45_2_1_1 is stored with 1,864 genes (37 of which were partial)
# * GM4a_P45_2_2 is stored with 1,902 genes (67 of which were partial)
# * GM4b_G167_1 is stored with 1,830 genes (35 of which were partial)
# * GM4b_G35_2 is stored with 2,034 genes (60 of which were partial)
# * GM4b_P122 is stored with 1,722 genes (40 of which were partial)
# * GM4b_P128 is stored with 2,130 genes (22 of which were partial)
# * GM4b_maxbin_res_029_fasta_sub is stored with 1,819 genes (100 of which were partial)
# * GM4b_maxbin_res_043_fasta is stored with 1,767 genes (82 of which were partial)
# * GM4b_maxbin_res_049_fasta is stored with 1,912 genes (47 of which were partial)
# * GM4b_maxbin_res_061_fasta is stored with 2,020 genes (50 of which were partial)
# * GM4c_G132 is stored with 1,563 genes (34 of which were partial)
# * GM4c_G25_1_1 is stored with 1,970 genes (54 of which were partial)
# * GM4c_G53_1_1_2 is stored with 1,975 genes (28 of which were partial)
# * GM4c_P105 is stored with 2,085 genes (68 of which were partial)
# * GM4c_P113_sub is stored with 2,256 genes (36 of which were partial)
# * GM4c_P136 is stored with 1,915 genes (39 of which were partial)
# * GM4c_P75_2 is stored with 2,235 genes (47 of which were partial)
# * GM4c_P81 is stored with 1,858 genes (43 of which were partial)
# * GM4c_P84 is stored with 2,138 genes (44 of which were partial)
# * GM4c_P85 is stored with 2,233 genes (51 of which were partial)
# * GM4c_maxbin_res_021_fasta is stored with 999 genes (57 of which were partial)
# * GM4c_maxbin_res_075_fasta_sub is stored with 1,569 genes (62 of which were partial)

# Running pangenome analysis
anvi-pan-genome -g muribaculaceae-GENOMES.db -n "Muribaculaceae_bins" \
    --output-dir muribaculaceae_pangenome_output --num-threads 24 --minbit 0.5 --min-occurrence 2 --mcl-inflation 10 \
        --exclude-partial-gene-calls --overwrite-output-destinations

# log file: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/Muribaculaceae/muribaculaceae_pangenome_output/log.txt

# created "additional layer data" with file name: muribaculaceae_layer-additional-data.txt
anvi-import-misc-data muribaculaceae_layer-additional-data.txt \
                      -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db \
                      --target-data-table layers

# muribaculaceae_layer-additional-data.txt
bin     group   abundance       classification
GM1a_P119       GM1     19.2178 CAG-873 sp002490635
GM1a_P40        GM1     510.317 Muribaculum sp002492595
GM1a_P49_sub    GM1     22.2376 uknown UBA7173
GM1a_P82        GM1     102.031 CAG-485 sp002361215
GM1a_P95        GM1     178.303 unknown CAG-485
GM1b_G40_1      GM1     31.3305 CAG-485 sp001701295
GM1b_G92        GM1     137.979 UBA7173 sp001689685
GM1b_P7_2       GM1     168.84  unknown Muribaculaceae
GM1b_P75        GM1     44.7301 Muribaculum sp002473395
GM1b_P88        GM1     108.671 unknown CAG-485
GM1c_G39        GM1     46.1214 unknown CAG-873
GM1c_P20        GM1     37.1394 CAG-485 sp001701295
GM1c_P48_1      GM1     17.4712 unknown CAG-873
GM1c_P54        GM1     269.542 UBA7173 sp001689485
GM1c_P68        GM1     585.071 Muribaculum sp002492595
GM4a_G147       GM4     35.7308 CAG-485 sp002361215
GM4a_G182       GM4     48.6211 unknown CAG-873
GM4a_G41        GM4     28.2966 unknown CAG-873
GM4a_G4 GM4     25.6406 CAG-873 sp001689665
GM4a_P113_1_2_1_2       GM4     63.6435 CAG-873 sp002490635
GM4a_P146       GM4     163.165 Muribaculum sp002473395
GM4a_P193       GM4     212.236 Muribaculum sp002492595
GM4a_P45_2_1_1  GM4     275.069 UBA3263 sp001689615
GM4a_P45_2_2    GM4     640.572 Paramuribaculum intestinale
GM4b_G167_1     GM4     18.5871 unknown CAG-873
GM4b_G35_2      GM4     59.8751 unknown CAG-873
GM4b_maxbin_res_029_fasta_sub   GM4     159.61  UBA7173 sp001689485
GM4b_maxbin_res_043_fasta       GM4     76.1665 unknown UBA3263
GM4b_maxbin_res_049_fasta       GM4     64.3838 Muribaculum sp002473395
GM4b_maxbin_res_061_fasta       GM4     48.3586 Duncaniella sp001689575
GM4b_P122       GM4     39.3998 unknown CAG-873
GM4b_P128       GM4     240.182 Muribaculum sp002492595
GM4c_G132       GM4     71.6396 unknown CAG-873
GM4c_G25_1_1    GM4     55.5979 unknown CAG-873
GM4c_G53_1_1_2  GM4     128.406 unknown CAG-873
GM4c_maxbin_res_021_fasta       GM4     407.823 Duncaniella muris
GM4c_maxbin_res_075_fasta_sub   GM4     74.2143 CAG-485 sp002361155
GM4c_P105       GM4     220.497 CAG-485 sp002362485
GM4c_P113_sub   GM4     57.6107 CAG-873 sp001689665
GM4c_P136       GM4     330.504 Muribaculum sp002473395
GM4c_P75_2      GM4     578.681 Muribaculum intestinale
GM4c_P81        GM4     49.3386 unknown CAG-873
GM4c_P84        GM4     53.5019 unknown CAG-873
GM4c_P85        GM4     26.3157 Duncaniella sp002494015

# Computing ANI and functional differences
# based on here: https://merenlab.org/data/spiroplasma-pangenome/
anvi-compute-genome-similarity -e muribaculaceae-genomes.txt \
    -o ANI -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db -T 24

# ANI RESULTS
# ===============================================
# * Matrix and clustering of 'alignment coverage' written to output directory
# * Matrix and clustering of 'alignment lengths' written to output directory
# * Matrix and clustering of 'hadamard' written to output directory
# * Matrix and clustering of 'percentage identity' written to output directory
# * Matrix and clustering of 'similarity errors' written to output directory
# * Matrix and clustering of 'full percentage identity' written to output directory

# MISC DATA MAGIC FOR YOUR PAN DB
# ===============================================
# * Additional data and order for ANI alignment coverage are now in pan db
# * Additional data and order for ANI alignment lengths are now in pan db
# * Additional data and order for ANI hadamard are now in pan db
# * Additional data and order for ANI percentage identity are now in pan db
# * Additional data and order for ANI similarity errors are now in pan db
# * Additional data and order for ANI full percentage identity are now in pan db

# ✓ anvi-compute-genome-similarity took 1:41:47.856844

anvi-get-sequences-for-gene-clusters -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db \
                                     -g muribaculaceae-GENOMES.db \
                                     --min-num-genomes-gene-cluster-occurs 2 \
                                     --max-num-genes-from-each-genome 1 \
                                     --concatenate-gene-clusters \
                                     --output-file muribaculaceae_pangenome_output/muribaculaceae-SCGs.fa

#  All gene clusters (12267) ...................................: GC_00008100, GC_00000690, GC_00006637, (... 12264 more (`--debug` will show all))
# Gene clusters that passed the filter (11516) ................: GC_00008100, GC_00000690, GC_00006637, (... 11513 more (`--debug` will show all))
# Genes clusters that failed the filter (751) .................: GC_00001108, GC_00000886, GC_00000730, (... 748 more (`--debug` will show all))
# INFO
# ===============================================
# Your filters resulted in 11516 gene clusters that contain a total of 506704
# genes. for downstream analyses. Just so you know.

# Sequence type ...............................................: Amino acid
# Output file for phylogenomics ...............................: muribaculaceae_pangenome_output/muribaculaceae-SCGs.fa

trimal -in muribaculaceae_pangenome_output/muribaculaceae-SCGs.fa \
       -out muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa \
       -gt 0.50

iqtree -s muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa \
       -nt 1 \
       -m WAG \
       -bb 1000

# Analysis results written to:
#   IQ-TREE report:                muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.iqtree
#   Maximum-likelihood tree:       muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.treefile
#   Likelihood distances:          muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.mldist

# Ultrafast bootstrap approximation results written to:
#   Split support values:          muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.splits.nex
#   Consensus tree:                muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.contree
#   Screen log file:               muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.log

# generate the file
echo -e "item_name\tdata_type\tdata_value" \
         > Muribaculaceae-phylogenomic-layer-order.txt

# add the newick tree as an order
echo -e "SCGs_Bayesian_Tree\tnewick\t`cat muribaculaceae_pangenome_output/muribaculaceae-SCGs-clean.fa.contree`" \
        >> Muribaculaceae-phylogenomic-layer-order.txt

# import the layers order file
anvi-import-misc-data -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db \
                      -t layer_orders Muribaculaceae-phylogenomic-layer-order.txt


# from here: http://merenlab.org/2016/11/08/pangenomics-v2/#running-a-pangenome-analysis
# additional pathways analyses
anvi-compute-functional-enrichment -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db \
                                          -g muribaculaceae-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_PATHWAY \
                                          -o muribaculaceae-PAN-enriched-pathways-group.txt \
                                          --functional-occurrence-table-output muribaculaceae-pathways-occurrence-frequency.txt

# functional analyses
anvi-compute-functional-enrichment -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db \
                                          -g muribaculaceae-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_FUNCTION \
                                          -o muribaculaceae-PAN-enriched-functions-group.txt \
                                          --functional-occurrence-table-output muribaculaceae-functions-occurrence-frequency.txt
# downloading all files to DESKTOP

#############
# Pangenome #
#############
# display pangenome. if this does not work, follow the below Alternate viewing method
# re-open the terminal and login with the following:
ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
si     # interactive session
# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/Muribaculaceae
conda activate anvio-7
# run the pangenome interactive and make changes as needed
anvi-display-pan -p muribaculaceae_pangenome_output/Muribaculaceae_bins-PAN.db -g muribaculaceae-GENOMES.db --server-only -P 20202
# on DESKTOP in chrome: go to "http://localhost:20202/"
# created bins and "stored the collection" as "default"
### IRIS having issues with SSH-tunneling, so downloaded the "Muribaculaceae" folder to the DESKTOP and ran the pangenome there
# on the desktop - do the following:

# Anvi'o colors
# GM1 == #FED439FF
# GM4 == #709AE1FF
```

# Unknown Muribaculaceae bins
* Date: 2021-01-06 09:39:08
* unknown_Muribaculaceae  is the only one that increased after Abx.treatment
* So, using anvi'o to further analyse the strains
```
cd /work/projects/nomis/aaron_metaG/IMP3
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i    # interactive
# getting the unknown_Muribaculaceae bin names from R

mkdir unknown_Muribaculaceae
cd /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae 
conda activate anvio-7
# symlinking and renaming files to make it easier downstream
for file in $(cat bins)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/bins/"$file".fa /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/.
done

# renaming
for file in *.fa
do 
    rename ".contigs" "" "$file" 
done

ls -1 *.fa | sed 's/\b\.fa\b//g' > list
# sed 's/contigs/fa/g' bins > list      # alternate method to make the 'list' file

## Anvi'o steps below
# generating contigs databases for anvio
for i in `cat list`
do
    anvi-gen-contigs-database -f "$i".fa -o "$i".db -n "$i"
done

# created a file "unknown_muribaculaceae-genomes.txt" with the following:
awk -v PWD="$PWD" '{print $0=$1"\t"ENVIRON["PWD"]"/"$1}' list | \
    awk -F'\t' -vOFS='\t' '{gsub(/\./,"_",$1); print}' | \
    sed 's/$/\.db/' | sed $'1 i\\\nname\tcontigs_db_path' > unknown_muribaculaceae-genomes.txt

# name    contigs_db_path
# GM1a_P49_sub    /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM1a_P49_sub.db
# GM1a_P95        /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM1a_P95.db
# GM1b_P7_2       /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM1b_P7.2.db
# GM1b_P88        /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM1b_P88.db
# GM1c_G39        /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM1c_G39.db
# GM1c_P48_1      /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM1c_P48.1.db
# GM4a_G182       /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4a_G182.db
# GM4a_G4 /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4a_G4.db
# GM4b_G167_1     /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4b_G167.1.db
# GM4b_G35_2      /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4b_G35.2.db
# GM4b_maxbin_res_043_fasta       /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4b_maxbin_res.043.fasta.db
# GM4b_P122       /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4b_P122.db
# GM4c_G132       /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4c_G132.db
# GM4c_G25_1_1    /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4c_G25.1.1.db
# GM4c_G53_1_1_2  /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4c_G53.1.1.2.db
# GM4c_P81        /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4c_P81.db
# GM4c_P84        /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/GM4c_P84.db

# setting up NCBI cogs
anvi-setup-ncbi-cogs -T 24 # only run this once for all time

# running COG and HMM annotations (takes a while, so may have to restart the interactive session)
for i in `cat list`
do
    anvi-run-ncbi-cogs -c "$i".db -T 24
    anvi-run-hmms -c "$i".db -T 24
done

# storing all genomes together
anvi-gen-genomes-storage -e unknown_muribaculaceae-genomes.txt -o unknown_muribaculaceae-GENOMES.db

# * GM1a_P49_sub is stored with 2,140 genes (293 of which were partial)
# * GM1a_P95 is stored with 2,146 genes (69 of which were partial)
# * GM1b_P7_2 is stored with 1,906 genes (71 of which were partial)
# * GM1b_P88 is stored with 2,231 genes (72 of which were partial)
# * GM1c_G39 is stored with 1,775 genes (34 of which were partial)
# * GM1c_P48_1 is stored with 1,939 genes (68 of which were partial)
# * GM4a_G182 is stored with 1,695 genes (47 of which were partial)
# * GM4a_G4 is stored with 1,659 genes (36 of which were partial)
# * GM4b_G167_1 is stored with 1,830 genes (35 of which were partial)
# * GM4b_G35_2 is stored with 2,034 genes (60 of which were partial)
# * GM4b_P122 is stored with 1,722 genes (40 of which were partial)
# * GM4b_maxbin_res_043_fasta is stored with 1,767 genes (82 of which were partial)
# * GM4c_G132 is stored with 1,563 genes (34 of which were partial)
# * GM4c_G25_1_1 is stored with 1,970 genes (54 of which were partial)
# * GM4c_G53_1_1_2 is stored with 1,975 genes (28 of which were partial)
# * GM4c_P81 is stored with 1,858 genes (43 of which were partial)
# * GM4c_P84 is stored with 2,138 genes (44 of which were partial)

# Running pangenome analysis
anvi-pan-genome -g unknown_muribaculaceae-GENOMES.db -n "unknown_Muribaculaceae_bins" \
    --output-dir unknown_muribaculaceae_pangenome_output --num-threads 24 --minbit 0.5 --min-occurrence 2 --mcl-inflation 10 \
        --exclude-partial-gene-calls --overwrite-output-destinations

# log file: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae/unknown_muribaculaceae_pangenome_output/log.txt

# created "additional layer data" with file name: unknown_muribaculaceae_layer-additional-data.txt
anvi-import-misc-data unknown_muribaculaceae_layer-additional-data.txt \
                      -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db \
                      --target-data-table layers

# unknown_muribaculaceae_layer-additional-data.txt
bin     group   abundance       classification
GM1a_P49_sub    GM1     22.2376 uknown UBA7173
GM1a_P95        GM1     178.303 unknown CAG-485
GM1b_P7_2       GM1     168.84  unknown Muribaculaceae
GM1b_P88        GM1     108.671 unknown CAG-485
GM1c_G39        GM1     46.1214 unknown CAG-873
GM1c_P48_1      GM1     17.4712 unknown CAG-873
GM4a_G182       GM4     48.6211 unknown CAG-873
GM4a_G4 GM4     25.6406 unknown CAG-873
GM4b_G167_1     GM4     18.5871 unknown CAG-873
GM4b_G35_2      GM4     59.8751 unknown CAG-873
GM4b_maxbin_res_043_fasta       GM4     76.1665 unknown UBA3263
GM4b_P122       GM4     39.3998 unknown CAG-873
GM4c_G132       GM4     71.6396 unknown CAG-873
GM4c_G25_1_1    GM4     55.5979 unknown CAG-873
GM4c_G53_1_1_2  GM4     128.406 unknown CAG-873
GM4c_P81        GM4     49.3386 unknown CAG-873
GM4c_P84        GM4     53.5019 unknown CAG-873

# Computing ANI and functional differences
# based on here: https://merenlab.org/data/spiroplasma-pangenome/
anvi-compute-genome-similarity -e unknown_muribaculaceae-genomes.txt \
    -o ANI -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db -T 24

# ANI RESULTS
# ===============================================
# * Matrix and clustering of 'alignment coverage' written to output directory
# * Matrix and clustering of 'alignment lengths' written to output directory
# * Matrix and clustering of 'hadamard' written to output directory
# * Matrix and clustering of 'percentage identity' written to output directory
# * Matrix and clustering of 'similarity errors' written to output directory
# * Matrix and clustering of 'full percentage identity' written to output directory

# MISC DATA MAGIC FOR YOUR PAN DB
# ===============================================
# * Additional data and order for ANI alignment coverage are now in pan db
# * Additional data and order for ANI alignment lengths are now in pan db
# * Additional data and order for ANI hadamard are now in pan db
# * Additional data and order for ANI percentage identity are now in pan db
# * Additional data and order for ANI similarity errors are now in pan db
# * Additional data and order for ANI full percentage identity are now in pan db

# ✓ anvi-compute-genome-similarity took 0:15:37.157815

anvi-get-sequences-for-gene-clusters -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db \
                                     -g unknown_muribaculaceae-GENOMES.db \
                                     --min-num-genomes-gene-cluster-occurs 2 \
                                     --max-num-genes-from-each-genome 1 \
                                     --concatenate-gene-clusters \
                                     --output-file unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs.fa

# All gene clusters (5465) ....................................: GC_00000842, GC_00004550, GC_00003131, (... 5462 more (`--debug` will show all))
# Gene clusters that passed the filter (5157) .................: GC_00003296, GC_00001437, GC_00004922, (... 5154 more (`--debug` will show all))
# Genes clusters that failed the filter (308) .................: GC_00000139, GC_00003087, GC_00001297, (... 305 more (`--debug` will show all))

# INFO
# ===============================================
# Your filters resulted in 5157 gene clusters that contain a total of 87669 genes.
# for downstream analyses. Just so you know.

# Sequence type ...............................................: Amino acid
# Output file for phylogenomics ...............................: unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs.fa

trimal -in unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs.fa \
       -out unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa \
       -gt 0.50

iqtree -s unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa \
       -nt 1 \
       -m WAG \
       -bb 1000

# Analysis results written to:
#   IQ-TREE report:                unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.iqtree
#   Maximum-likelihood tree:       unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.treefile
#   Likelihood distances:          unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.mldist

# Ultrafast bootstrap approximation results written to:
#   Split support values:          unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.splits.nex
#   Consensus tree:                unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.contree
#   Screen log file:               unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.log


# generate the file
echo -e "item_name\tdata_type\tdata_value" \
         > unknown_Muribaculaceae-phylogenomic-layer-order.txt

# add the newick tree as an order
echo -e "SCGs_Bayesian_Tree\tnewick\t`cat unknown_muribaculaceae_pangenome_output/unknown_muribaculaceae-SCGs-clean.fa.contree`" \
        >> unknown_Muribaculaceae-phylogenomic-layer-order.txt

# import the layers order file
anvi-import-misc-data -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db \
                      -t layer_orders unknown_Muribaculaceae-phylogenomic-layer-order.txt


# from here: http://merenlab.org/2016/11/08/pangenomics-v2/#running-a-pangenome-analysis
# additional pathways analyses
anvi-compute-functional-enrichment -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db \
                                          -g unknown_muribaculaceae-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_PATHWAY \
                                          -o unknown_muribaculaceae-PAN-enriched-pathways-group.txt \
                                          --functional-occurrence-table-output unknown_muribaculaceae-pathways-occurrence-frequency.txt

# additional functional analyses
anvi-compute-functional-enrichment -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db \
                                          -g unknown_muribaculaceae-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_FUNCTION \
                                          -o unknown_muribaculaceae-PAN-enriched-functions-group.txt \
                                          --functional-occurrence-table-output unknown_muribaculaceae-functions-occurrence-frequency.txt
# downloading all files to DESKTOP

#############
# Pangenome #
#############
# display pangenome. if this does not work, follow the below Alternate viewing method
# re-open the terminal and login with the following:
ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
srun -p batch -w iris-001 --time=01:00:00 -N 1 -n 1 --pty bash -i     # interactive session (OR) sianvio

# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/unknown_Muribaculaceae
conda activate anvio-7
# run the pangenome interactive and make changes as needed
anvi-display-pan -p unknown_muribaculaceae_pangenome_output/unknown_Muribaculaceae_bins-PAN.db -g unknown_muribaculaceae-GENOMES.db --server-only -P 20202
# on DESKTOP in chrome: go to "http://localhost:20202/"
# created bins and "stored the collection" as "default"
### IRIS having issues with SSH-tunneling, so downloaded the "unknown_Muribaculaceae" folder to the DESKTOP and ran the pangenome there
# on the desktop - do the following:

# Anvi'o colors
# GM1 == #FED439FF
# GM4 == #709AE1FF
```
* Notes
* 1. Running other analyses and figures in R for the COGs


# Prevotella bins
* Date: 2021-01-11 06:48:00
* Prevotella is significantly diffeerent between groups
* So, using anvi'o to further analyse the strains
```
cd /work/projects/nomis/aaron_metaG/IMP3
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i    # interactive
# getting the Prevotella bin names from R

mkdir Prevotella
cd /work/projects/nomis/aaron_metaG/IMP3/Prevotella 
conda activate anvio-7
# symlinking and renaming files to make it easier downstream
for file in $(cat bins)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/bins/"$file".fa /work/projects/nomis/aaron_metaG/IMP3/Prevotella/.
done

# renaming
for file in *.fa
do 
    rename ".contigs" "" "$file" 
done

ls -1 *.fa | sed 's/\b\.fa\b//g' > list
# sed 's/contigs/fa/g' bins > list      # alternate method to make the 'list' file

## Anvi'o steps below
# generating contigs databases for anvio
for i in `cat list`
do
    anvi-gen-contigs-database -f "$i".fa -o "$i".db -n "$i"
done

# created a file "prevotella-genomes.txt" with the following:
awk -v PWD="$PWD" '{print $0=$1"\t"ENVIRON["PWD"]"/"$1}' list | \
    awk -F'\t' -vOFS='\t' '{gsub(/\./,"_",$1); print}' | \
    sed 's/$/\.db/' | sed $'1 i\\\nname\tcontigs_db_path' > prevotella-genomes.txt

# name    contigs_db_path
# GM1a_G61_sub    /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM1a_G61_sub.db
# GM1b_G55        /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM1b_G55.db
# GM1c_O106       /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM1c_O106.db
# GM4a_G143       /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM4a_G143.db
# GM4a_maxbin_res_007_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM4a_maxbin_res.007.fasta_sub.db
# GM4b_G14_2_2_1_2_sub    /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM4b_G14.2.2.1.2_sub.db
# GM4b_maxbin_res_015_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM4b_maxbin_res.015.fasta_sub.db
# GM4c_G135       /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM4c_G135.db
# GM4c_maxbin_res_016_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/Prevotella/GM4c_maxbin_res.016.fasta_sub.db

# running COG and HMM annotations (takes a while, so may have to restart the interactive session)
for i in `cat list`
do
    anvi-run-ncbi-cogs -c "$i".db -T 8
    anvi-run-hmms -c "$i".db -T 8
done

# storing all genomes together
anvi-gen-genomes-storage -e prevotella-genomes.txt -o prevotella-GENOMES.db

# * GM1a_G61_sub is stored with 1,726 genes (36 of which were partial)
# * GM1b_G55 is stored with 1,681 genes (29 of which were partial)
# * GM1c_O106 is stored with 1,719 genes (24 of which were partial)
# * GM4a_G143 is stored with 1,910 genes (26 of which were partial)
# * GM4a_maxbin_res_007_fasta_sub is stored with 992 genes (87 of which were partial)
# * GM4b_G14_2_2_1_2_sub is stored with 2,497 genes (354 of which were partial)
# * GM4b_maxbin_res_015_fasta_sub is stored with 1,939 genes (103 of which were partial)
# * GM4c_G135 is stored with 1,830 genes (25 of which were partial)
# * GM4c_maxbin_res_016_fasta_sub is stored with 1,329 genes (177 of which were partial)

# Running pangenome analysis
anvi-pan-genome -g prevotella-GENOMES.db -n "Prevotella_bins" \
    --output-dir prevotella_pangenome_output --num-threads 24 --minbit 0.5 --min-occurrence 2 --mcl-inflation 10 \
        --exclude-partial-gene-calls --overwrite-output-destinations

# log file: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/Prevotella/prevotella_pangenome_output/log.txt

# created "additional layer data" with file name: prevotella_layer-additional-data.txt
anvi-import-misc-data prevotella_layer-additional-data.txt \
                      -p prevotella_pangenome_output/Prevotella_bins-PAN.db \
                      --target-data-table layers

# prevotella_layer-additional-data.txt
bin     group   abundance       classification
GM1a_G61_sub    GM1     794.573 Prevotella sp002933775
GM1b_G55        GM1     335.329 Prevotella sp002933775
GM1c_O106       GM4     1074.19 Prevotella sp002933775
GM4a_G143       GM4     1039.05 Prevotella sp002933775
GM4a_maxbin_res_007_fasta_sub   GM4     757.876 Prevotellamassilia
GM4b_maxbin_res_015_fasta_sub   GM4     295.81  Prevotella sp002933775
GM4b_G14_2_2_1_2_sub    GM4     313.16  Prevotellamassilia
GM4c_G135       GM4     488.993 Prevotella sp002933775
GM4c_maxbin_res_016_fasta_sub   GM4     562.583 Prevotellamassilia

# Computing ANI and functional differences
# based on here: https://merenlab.org/data/spiroplasma-pangenome/
anvi-compute-genome-similarity -e prevotella-genomes.txt \
    -o ANI -p prevotella_pangenome_output/Prevotella_bins-PAN.db -T 8

# ANI RESULTS
# ===============================================
# * Matrix and clustering of 'alignment coverage' written to output directory
# * Matrix and clustering of 'alignment lengths' written to output directory
# * Matrix and clustering of 'hadamard' written to output directory
# * Matrix and clustering of 'percentage identity' written to output directory
# * Matrix and clustering of 'similarity errors' written to output directory
# * Matrix and clustering of 'full percentage identity' written to output directory

# MISC DATA MAGIC FOR YOUR PAN DB
# ===============================================
# * Additional data and order for ANI alignment coverage are now in pan db
# * Additional data and order for ANI alignment lengths are now in pan db
# * Additional data and order for ANI hadamard are now in pan db
# * Additional data and order for ANI percentage identity are now in pan db
# * Additional data and order for ANI similarity errors are now in pan db
# * Additional data and order for ANI full percentage identity are now in pan db

# ✓ anvi-compute-genome-similarity took 0:04:29.271205

anvi-get-sequences-for-gene-clusters -p prevotella_pangenome_output/Prevotella_bins-PAN.db \
                                     -g prevotella-GENOMES.db \
                                     --min-num-genomes-gene-cluster-occurs 2 \
                                     --max-num-genes-from-each-genome 1 \
                                     --concatenate-gene-clusters \
                                     --output-file prevotella_pangenome_output/prevotella-SCGs.fa

# All gene clusters (2760) ....................................: GC_00000413, GC_00001306, GC_00001907, (... 2757 more (`--debug` will show all))
# Gene clusters that passed the filter (2560) .................: GC_00000413, GC_00001306, GC_00001907, (... 2557 more (`--debug` will show all))
# Genes clusters that failed the filter (200) .................: GC_00001561, GC_00001444, GC_00001383, (... 197 more (`--debug` will show all))


# INFO
# ===============================================
# Your filters resulted in 2560 gene clusters that contain a total of 23040 genes.
# for downstream analyses. Just so you know.

# Sequence type ...............................................: Amino acid
# Output file for phylogenomics ...............................: prevotella_pangenome_output/prevotella-SCGs.fa

trimal -in prevotella_pangenome_output/prevotella-SCGs.fa \
       -out prevotella_pangenome_output/prevotella-SCGs-clean.fa \
       -gt 0.50

iqtree -s prevotella_pangenome_output/prevotella-SCGs-clean.fa \
       -nt 1 \
       -m WAG \
       -bb 1000

# Analysis results written to:
#   IQ-TREE report:                prevotella_pangenome_output/prevotella-SCGs-clean.fa.iqtree
#   Maximum-likelihood tree:       prevotella_pangenome_output/prevotella-SCGs-clean.fa.treefile
#   Likelihood distances:          prevotella_pangenome_output/prevotella-SCGs-clean.fa.mldist

# Ultrafast bootstrap approximation results written to:
#   Split support values:          prevotella_pangenome_output/prevotella-SCGs-clean.fa.splits.nex
#   Consensus tree:                prevotella_pangenome_output/prevotella-SCGs-clean.fa.contree
#   Screen log file:               prevotella_pangenome_output/prevotella-SCGs-clean.fa.log

# Date and Time: Mon Jan 11 08:12:30 2021

# generate the file
echo -e "item_name\tdata_type\tdata_value" \
         > Prevotella-phylogenomic-layer-order.txt

# add the newick tree as an order
echo -e "SCGs_Bayesian_Tree\tnewick\t`cat prevotella_pangenome_output/prevotella-SCGs-clean.fa.contree`" \
        >> Prevotella-phylogenomic-layer-order.txt

# import the layers order file
anvi-import-misc-data -p prevotella_pangenome_output/Prevotella_bins-PAN.db \
                      -t layer_orders Prevotella-phylogenomic-layer-order.txt


# from here: http://merenlab.org/2016/11/08/pangenomics-v2/#running-a-pangenome-analysis
# additional pathways analyses
anvi-compute-functional-enrichment -p prevotella_pangenome_output/Prevotella_bins-PAN.db \
                                          -g prevotella-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_PATHWAY \
                                          -o prevotella-PAN-enriched-pathways-group.txt \
                                          --functional-occurrence-table-output prevotella-pathways-occurrence-frequency.txt

# additional functional analyses
anvi-compute-functional-enrichment -p prevotella_pangenome_output/Prevotella_bins-PAN.db \
                                          -g prevotella-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_FUNCTION \
                                          -o prevotella-PAN-enriched-functions-group.txt \
                                          --functional-occurrence-table-output prevotella-functions-occurrence-frequency.txt
# downloading all files to DESKTOP

#############
# Pangenome #
#############
# display pangenome. if this does not work, follow the below Alternate viewing method
# re-open the terminal and login with the following:
ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
srun -p batch -w iris-001 --time=01:00:00 -N 1 -n 1 --pty bash -i     # interactive session (OR) sianvio

# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/Prevotella
conda activate anvio-7
# run the pangenome interactive and make changes as needed
anvi-display-pan -p prevotella_pangenome_output/Prevotella_bins-PAN.db -g prevotella-GENOMES.db --server-only -P 20202
# on DESKTOP in chrome: go to "http://localhost:20202/"
# created bins and "stored the collection" as "default"
### IRIS having issues with SSH-tunneling, so downloaded the "Prevotella" folder to the DESKTOP and ran the pangenome there
# on the desktop - do the following:

# Anvi'o colors
# GM1 == #FED439FF
# GM4 == #709AE1FF
```

# Alistipes bins 
* Date: 2021-01-11 06:48:00
* Alistipes is significantly diffeerent between groups
* So, using anvi'o to further analyse the strains
```
cd /work/projects/nomis/aaron_metaG/IMP3
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i    # interactive
# getting the Alistipes bin names from R

mkdir Alistipes
cd /work/projects/nomis/aaron_metaG/IMP3/Alistipes 
conda activate anvio-7
# symlinking and renaming files to make it easier downstream
for file in $(cat bins)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/bins/"$file".fa /work/projects/nomis/aaron_metaG/IMP3/Alistipes/.
done

# renaming
for file in *.fa
do 
    rename ".contigs" "" "$file" 
done

ls -1 *.fa | sed 's/\b\.fa\b//g' > list
# sed 's/contigs/fa/g' bins > list      # alternate method to make the 'list' file

## Anvi'o steps below
# generating contigs databases for anvio
for i in `cat list`
do
    anvi-gen-contigs-database -f "$i".fa -o "$i".db -n "$i"
done

# created a file "alistipes-genomes.txt" with the following:
awk -v PWD="$PWD" '{print $0=$1"\t"ENVIRON["PWD"]"/"$1}' list | \
    awk -F'\t' -vOFS='\t' '{gsub(/\./,"_",$1); print}' | \
    sed 's/$/\.db/' | sed $'1 i\\\nname\tcontigs_db_path' > alistipes-genomes.txt

# name    contigs_db_path
# GM1a_P79_1      /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM1a_P79.1.db
# GM1a_P79_2      /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM1a_P79.2.db
# GM1b_P66_2      /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM1b_P66.2.db
# GM1c_P28_1_sub  /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM1c_P28.1_sub.db
# GM4a_maxbin_res_023_fasta       /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM4a_maxbin_res.023.fasta.db
# GM4a_P128_1     /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM4a_P128.1.db
# GM4b_maxbin_res_134_fasta       /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM4b_maxbin_res.134.fasta.db
# GM4c_maxbin_res_057_fasta       /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM4c_maxbin_res.057.fasta.db
# GM4c_P99_1      /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM4c_P99.1.db
# GM4c_P99_2      /work/projects/nomis/aaron_metaG/IMP3/Alistipes/GM4c_P99.2.db

# running COG and HMM annotations (takes a while, so may have to restart the interactive session)
for i in `cat list`
do
    anvi-run-ncbi-cogs -c "$i".db -T 8
    anvi-run-hmms -c "$i".db -T 8
done

# storing all genomes together
anvi-gen-genomes-storage -e alistipes-genomes.txt -o alistipes-GENOMES.db

# * GM1a_P79_1 is stored with 1,830 genes (21 of which were partial)
# * GM1a_P79_2 is stored with 1,595 genes (26 of which were partial)
# * GM1b_P66_2 is stored with 1,689 genes (33 of which were partial)
# * GM1c_P28_1_sub is stored with 1,694 genes (29 of which were partial)
# * GM4a_P128_1 is stored with 1,834 genes (24 of which were partial)
# * GM4a_maxbin_res_023_fasta is stored with 1,438 genes (27 of which were partial)
# * GM4b_maxbin_res_134_fasta is stored with 2,279 genes (70 of which were partial)
# * GM4c_P99_1 is stored with 1,882 genes (30 of which were partial)
# * GM4c_P99_2 is stored with 1,663 genes (32 of which were partial)
# * GM4c_maxbin_res_057_fasta is stored with 1,701 genes (44 of which were partial)

# Running pangenome analysis
anvi-pan-genome -g alistipes-GENOMES.db -n "Alistipes_bins" \
    --output-dir alistipes_pangenome_output --num-threads 24 --minbit 0.5 --min-occurrence 2 --mcl-inflation 10 \
        --exclude-partial-gene-calls --overwrite-output-destinations

# log file: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/Alistipes/alistipes_pangenome_output/log.txt

# created "additional layer data" with file name: alistipes_layer-additional-data.txt
anvi-import-misc-data alistipes_layer-additional-data.txt \
                      -p alistipes_pangenome_output/Alistipes_bins-PAN.db \
                      --target-data-table layers

# alistipes_layer-additional-data.txt
bin	group	abundance	classification
GM1a_P79_1	GM1	179.546	Alistipes sp002362235
GM1a_P79_2	GM1	393.599	Alistipes
GM4c_maxbin_res_057_fasta	GM4	61.7492	Alistipes
GM1b_P66_2	GM4	233.332	Alistipes
GM1c_P28_1_sub	GM4	379.684	Alistipes
GM4a_maxbin_res_023_fasta	GM4	291.165	Alistipes sp002362235
GM4a_P128_1	GM4	46.0247	Alistipes
GM4b_maxbin_res_134_fasta	GM4	12.4258	Alistipes
GM4c_P99_1	GM4	69.1818	Alistipes
GM4c_P99_2	GM4	195.065	Alistipes sp002362235

# Computing ANI and functional differences
# based on here: https://merenlab.org/data/spiroplasma-pangenome/
anvi-compute-genome-similarity -e alistipes-genomes.txt \
    -o ANI -p alistipes_pangenome_output/Alistipes_bins-PAN.db -T 8

# ANI RESULTS
# ===============================================
# * Matrix and clustering of 'alignment coverage' written to output directory
# * Matrix and clustering of 'alignment lengths' written to output directory
# * Matrix and clustering of 'hadamard' written to output directory
# * Matrix and clustering of 'percentage identity' written to output directory
# * Matrix and clustering of 'similarity errors' written to output directory
# * Matrix and clustering of 'full percentage identity' written to output directory

# MISC DATA MAGIC FOR YOUR PAN DB
# ===============================================
# * Additional data and order for ANI alignment coverage are now in pan db
# * Additional data and order for ANI alignment lengths are now in pan db
# * Additional data and order for ANI hadamard are now in pan db
# * Additional data and order for ANI percentage identity are now in pan db
# * Additional data and order for ANI similarity errors are now in pan db
# * Additional data and order for ANI full percentage identity are now in pan db

# ✓ anvi-compute-genome-similarity took 0:07:20.588575

anvi-get-sequences-for-gene-clusters -p alistipes_pangenome_output/Alistipes_bins-PAN.db \
                                     -g alistipes-GENOMES.db \
                                     --min-num-genomes-gene-cluster-occurs 2 \
                                     --max-num-genes-from-each-genome 1 \
                                     --concatenate-gene-clusters \
                                     --output-file alistipes_pangenome_output/alistipes-SCGs.fa

# All gene clusters (3559) ....................................: GC_00002418, GC_00000382, GC_00001908, (... 3556 more (`--debug` will show all))
# Gene clusters that passed the filter (3408) .................: GC_00002418, GC_00000382, GC_00001908, (... 3405 more (`--debug` will show all))
# Genes clusters that failed the filter (151) .................: GC_00000003, GC_00000663, GC_00000051, (... 148 more (`--debug` will show all))


# INFO
# ===============================================
# Your filters resulted in 3408 gene clusters that contain a total of 34080 genes.
# for downstream analyses. Just so you know.

# Sequence type ...............................................: Amino acid
# Output file for phylogenomics ...............................: alistipes_pangenome_output/alistipes-SCGs.fa

trimal -in alistipes_pangenome_output/alistipes-SCGs.fa \
       -out alistipes_pangenome_output/alistipes-SCGs-clean.fa \
       -gt 0.50

iqtree -s alistipes_pangenome_output/alistipes-SCGs-clean.fa \
       -nt 1 \
       -m WAG \
       -bb 1000

# Computing bootstrap consensus tree...
# Reading input file alistipes_pangenome_output/alistipes-SCGs-clean.fa.splits.nex...
# 10 taxa and 19 splits.
# Consensus tree written to alistipes_pangenome_output/alistipes-SCGs-clean.fa.contree
# Reading input trees file alistipes_pangenome_output/alistipes-SCGs-clean.fa.contree
# Log-likelihood of consensus tree: -1969775.835

# Analysis results written to:
#   IQ-TREE report:                alistipes_pangenome_output/alistipes-SCGs-clean.fa.iqtree
#   Maximum-likelihood tree:       alistipes_pangenome_output/alistipes-SCGs-clean.fa.treefile
#   Likelihood distances:          alistipes_pangenome_output/alistipes-SCGs-clean.fa.mldist

# Ultrafast bootstrap approximation results written to:
#   Split support values:          alistipes_pangenome_output/alistipes-SCGs-clean.fa.splits.nex
#   Consensus tree:                alistipes_pangenome_output/alistipes-SCGs-clean.fa.contree
#   Screen log file:               alistipes_pangenome_output/alistipes-SCGs-clean.fa.log

# Date and Time: Mon Jan 11 09:46:40 2021

# generate the file
echo -e "item_name\tdata_type\tdata_value" \
         > Alistipes-phylogenomic-layer-order.txt

# add the newick tree as an order
echo -e "SCGs_Bayesian_Tree\tnewick\t`cat alistipes_pangenome_output/alistipes-SCGs-clean.fa.contree`" \
        >> Alistipes-phylogenomic-layer-order.txt

# import the layers order file
anvi-import-misc-data -p alistipes_pangenome_output/Alistipes_bins-PAN.db \
                      -t layer_orders Alistipes-phylogenomic-layer-order.txt


# from here: http://merenlab.org/2016/11/08/pangenomics-v2/#running-a-pangenome-analysis
# additional pathways analyses
anvi-compute-functional-enrichment -p alistipes_pangenome_output/Alistipes_bins-PAN.db \
                                          -g alistipes-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_PATHWAY \
                                          -o alistipes-PAN-enriched-pathways-group.txt \
                                          --functional-occurrence-table-output alistipes-pathways-occurrence-frequency.txt

# additional functional analyses
anvi-compute-functional-enrichment -p alistipes_pangenome_output/Alistipes_bins-PAN.db \
                                          -g alistipes-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_FUNCTION \
                                          -o alistipes-PAN-enriched-functions-group.txt \
                                          --functional-occurrence-table-output alistipes-functions-occurrence-frequency.txt
# downloading all files to DESKTOP

#############
# Pangenome #
#############
# display pangenome. if this does not work, follow the below Alternate viewing method
# re-open the terminal and login with the following:
ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
srun -p batch -w iris-001 --time=01:00:00 -N 1 -n 1 --pty bash -i     # interactive session (OR) sianvio

# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/Alistipes
conda activate anvio-7
# run the pangenome interactive and make changes as needed
anvi-display-pan -p alistipes_pangenome_output/Alistipes_bins-PAN.db -g alistipes-GENOMES.db --server-only -P 20202
# on DESKTOP in chrome: go to "http://localhost:20202/"
# created bins and "stored the collection" as "default"
### IRIS having issues with SSH-tunneling, so downloaded the "Alistipes" folder to the DESKTOP and ran the pangenome there
# on the desktop - do the following:

# Anvi'o colors
# GM1 == #FED439FF
# GM4 == #709AE1FF
```

# Saccharibacteria Phylogeny 
* To compare exisiting Saccharimonadaceae downloaded to following two genomes
* CP040003.fasta and CP040004.1.fasta from Genbank
* Adding one outgroup: B_subtillis.fa (from the Zymo MOCK collection)
```
cd /work/projects/nomis/aaron_metaG/IMP3
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i    # interactive
# getting the Saccharimonadaceae bin names from R
mkdir saccharibacteria
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria

# getting the bins
cp /work/projects/nomis/aaron_metaG/IMP3/Saccharimonadaceae/bins /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/.
for file in $(cat bins)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/bins/"$file".contigs.fa /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/"$file".fa
done

# installing gtotree
conda create -y -n gtotree -c conda-forge -c bioconda -c astrobiomike gtotree

ls *.fa > genome_list
awk '{print $0=$1"\t"$1}' genome_list | sed 's/.fa//2' > mapping_file # edited the mapping file with new names

# Running gtotree
GToTree -n 8 -f genome_list -m mapping_file \
  -H /scratch/users/sbusi/tools/miniconda3/envs/gtotree/share/gtotree/hmm_sets/Bacteria_and_Archaea.hmm \
      -o saccharibacteria_GToTree_output
# Log file written to:
#         saccharibacteria_GToTree_output/gtotree-runlog.txt

#     Programs used and their citations have been written to:
#         saccharibacteria_GToTree_output/citations.txt

# converting the tree file to distance matrix in R
conda activate renv
R
library(ape)
sac_tree<-read.tree("saccharibacteria_GToTree_output/saccharibacteria_GToTree_output.tre")
sac_PatristicDistMatrix<-cophenetic(sac_tree)
sac_matrix<-as.data.frame(as.matrix(sac_PatristicDistMatrix))
write.csv(sac_matrix,file = "saccharibacteria_Bsubtilis_tree_distance_matrix.csv", quote = FALSE)

# Running GToTree with "Bacteria.hmm"
GToTree -n 8 -f genome_list -m mapping_file \
  -H /scratch/users/sbusi/tools/miniconda3/envs/gtotree/share/gtotree/hmm_sets/Bacteria.hmm \
      -o saccharibacteria_BacteriaHMM_GToTree_output
# Log file written to:
#         saccharibacteria_BacteriaHMM_GToTree_output/gtotree-runlog.txt

#     Programs used and their citations have been written to:
#         saccharibacteria_BacteriaHMM_GToTree_output/citations.txt

# converting the tree file to distance matrix in R
conda activate renv
R
library(ape)
sac_bac_tree<-read.tree("saccharibacteria_BacteriaHMM_GToTree_output/saccharibacteria_BacteriaHMM_GToTree_output.tre")
sac_bac_PatristicDistMatrix<-cophenetic(sac_bac_tree)
sac_bac_matrix<-as.data.frame(as.matrix(sac_bac_PatristicDistMatrix))
write.csv(sac_bac_matrix,file = "saccharibacteria_BacteriaHMM_distance_matrix.csv", quote = FALSE)
```

# ANVI'O Saccharibacteria 
```
si # interactive session
conda activate anvio-7

anvi-script-reformat-fasta CP040003.fa -o CP040003_edited.fa --simplify-names --prefix CP040003
anvi-script-reformat-fasta CP040004.1.fa -o CP040004_1_edited.fa --simplify-names --prefix CP040004_1
# creating list of files after editing the headers of the two GENBANK files above

ls -1 *.fa | sed 's/\b\.fa\b//g' | sed '/\bCP040004.1\b/d' | sed -e '/\bCP040003\b/d' > list

# generating contigs databases for anvio
for i in `cat list`
do
    anvi-gen-contigs-database -f "$i".fa -o "$i".db -n "$i"
done

# created a file "saccharibacteria-genomes.txt" with the following:
awk -v PWD="$PWD" '{print $0=$1"\t"ENVIRON["PWD"]"/"$1}' list | \
    awk -F'\t' -vOFS='\t' '{gsub(/\./,"_",$1); print}' | \
    sed 's/$/\.db/' | sed $'1 i\\\nname\tcontigs_db_path' > saccharibacteria-genomes.txt

# name    contigs_db_path
# CP040003_edited /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/CP040003_edited.db
# CP040004_1_edited       /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/CP040004_1_edited.db
# GM1a_G75_2_1_2  /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM1a_G75.2.1.2.db
# GM1a_G75_2_2    /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM1a_G75.2.2.db
# GM1b_G3_2       /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM1b_G3.2.db
# GM1c_G16_2_2_2  /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM1c_G16.2.2.2.db
# GM1c_maxbin_res_067_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM1c_maxbin_res.067.fasta_sub.db
# GM4a_G33_1_2_2  /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM4a_G33.1.2.2.db
# GM4a_G33_2      /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM4a_G33.2.db
# GM4b_G53_2_1    /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM4b_G53.2.1.db
# GM4b_maxbin_res_110_fasta_sub   /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM4b_maxbin_res.110.fasta_sub.db
# GM4c_maxbin_res_107_fasta       /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/GM4c_maxbin_res.107.fasta.db

# running COG and HMM annotations (takes a while, so may have to restart the interactive session)
for i in `cat list`
do
    anvi-run-ncbi-cogs -c "$i".db -T 8
    anvi-run-hmms -c "$i".db -T 8
done

# storing all genomes together
anvi-gen-genomes-storage -e saccharibacteria-genomes.txt -o saccharibacteria-GENOMES.db
# * CP040003_edited is stored with 930 genes (1 of which were partial)
# * CP040004_1_edited is stored with 775 genes (1 of which were partial)
# * GM1a_G75_2_1_2 is stored with 814 genes (34 of which were partial)
# * GM1a_G75_2_2 is stored with 962 genes (25 of which were partial)
# * GM1b_G3_2 is stored with 996 genes (31 of which were partial)
# * GM1c_G16_2_2_2 is stored with 959 genes (28 of which were partial)
# * GM1c_maxbin_res_067_fasta_sub is stored with 856 genes (56 of which were partial)
# * GM4a_G33_1_2_2 is stored with 911 genes (56 of which were partial)
# * GM4a_G33_2 is stored with 738 genes (34 of which were partial)
# * GM4b_G53_2_1 is stored with 877 genes (60 of which were partial)
# * GM4b_maxbin_res_110_fasta_sub is stored with 833 genes (50 of which were partial)
# * GM4c_maxbin_res_107_fasta is stored with 722 genes (39 of which were partial)

# Running pangenome analysis
anvi-pan-genome -g saccharibacteria-GENOMES.db -n "Saccharibacteria_bins" \
    --output-dir saccharibacteria_pangenome_output --num-threads 24 --minbit 0.5 --min-occurrence 2 --mcl-inflation 10 \
        --exclude-partial-gene-calls --overwrite-output-destinations

# log file: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/saccharibacteria/saccharibacteria_pangenome_output/log.txt 

# created "additional layer data" with file name: saccharibacteria_layer-additional-data.txt
anvi-import-misc-data saccharibacteria_layer-additional-data.txt \
                      -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
                      --target-data-table layers

# saccharibacteria_layer-additional-data.txt
# bin     group   abundance       classification
# CP040003_edited REF     160     Saccharibacteria A0001
# CP040004_1_edited       REF     160     Saccharibacteria BB0001
# GM1a_G75_2_1_2  GM1     152.52  Saccharimonadaceae
# GM1a_G75_2_2    GM1     36.04   Saccharimonadaceae
# GM1b_G3_2       GM1     89.91   Saccharimonadaceae
# GM1c_G16_2_2_2  GM1     157.12  Saccharimonadaceae
# GM1c_maxbin_res_067_fasta_sub   GM1     23.99   Saccharimonadaceae
# GM4a_G33_1_2_2  GM4     58.43   Saccharimonadaceae
# GM4a_G33_2      GM4     15.87   Saccharimonadaceae
# GM4b_G53_2_1    GM4     11.99   Saccharimonadaceae
# GM4b_maxbin_res_110_fasta_sub   GM4     22.27   Saccharimonadaceae
# GM4c_maxbin_res_107_fasta       GM4     18.94   Saccharimonadaceae

# Computing ANI and functional differences
# based on here: https://merenlab.org/data/spiroplasma-pangenome/
anvi-compute-genome-similarity -e saccharibacteria-genomes.txt \
    -o ANI -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db -T 8

# ANI RESULTS
# ===============================================
# * Matrix and clustering of 'alignment coverage' written to output directory
# * Matrix and clustering of 'alignment lengths' written to output directory
# * Matrix and clustering of 'hadamard' written to output directory
# * Matrix and clustering of 'percentage identity' written to output directory
# * Matrix and clustering of 'similarity errors' written to output directory
# * Matrix and clustering of 'full percentage identity' written to output directory

# MISC DATA MAGIC FOR YOUR PAN DB
# ===============================================
# * Additional data and order for ANI alignment coverage are now in pan db
# * Additional data and order for ANI alignment lengths are now in pan db
# * Additional data and order for ANI hadamard are now in pan db
# * Additional data and order for ANI percentage identity are now in pan db
# * Additional data and order for ANI similarity errors are now in pan db
# * Additional data and order for ANI full percentage identity are now in pan db

# ✓ anvi-compute-genome-similarity took 0:02:51.993862

anvi-get-sequences-for-gene-clusters -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
                                     -g saccharibacteria-GENOMES.db \
                                     --min-num-genomes-gene-cluster-occurs 2 \
                                     --max-num-genes-from-each-genome 1 \
                                     --concatenate-gene-clusters \
                                     --output-file saccharibacteria_pangenome_output/saccharibacteria-SCGs.fa

# All gene clusters (1991) ....................................: GC_00001192, GC_00000803, GC_00001180, (... 1988 more (`--debug` will show all))
# Gene clusters that passed the filter (1926) .................: GC_00001192, GC_00000375, GC_00000803, (... 1923 more (`--debug` will show all))
# Genes clusters that failed the filter (65) ..................: GC_00000448, GC_00000153, GC_00000006, (... 62 more (`--debug` will show all))

# INFO
# ===============================================
# Your filters resulted in 1926 gene clusters that contain a total of 23112 genes.
# for downstream analyses. Just so you know.

# Sequence type ...............................................: Amino acid
# Output file for phylogenomics ...............................: saccharibacteria_pangenome_output/saccharibacteria-SCGs.fa

trimal -in saccharibacteria_pangenome_output/saccharibacteria-SCGs.fa \
       -out saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa \
       -gt 0.50

iqtree -s saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa \
       -nt 1 \
       -m WAG \
       -bb 1000

# Analysis results written to:
#   IQ-TREE report:                saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.iqtree
#   Maximum-likelihood tree:       saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.treefile
#   Likelihood distances:          saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.mldist

# Ultrafast bootstrap approximation results written to:
#   Split support values:          saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.splits.nex
#   Consensus tree:                saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.contree
#   Screen log file:               saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.log

# Date and Time: Mon Jan 11 22:54:26 2021

# generate the file
echo -e "item_name\tdata_type\tdata_value" \
         > Saccharibacteria-phylogenomic-layer-order.txt

# add the newick tree as an order
echo -e "SCGs_Bayesian_Tree\tnewick\t`cat saccharibacteria_pangenome_output/saccharibacteria-SCGs-clean.fa.contree`" \
        >> Saccharibacteria-phylogenomic-layer-order.txt

# import the layers order file
anvi-import-misc-data -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
                      -t layer_orders Saccharibacteria-phylogenomic-layer-order.txt


# from here: http://merenlab.org/2016/11/08/pangenomics-v2/#running-a-pangenome-analysis
# additional pathways analyses
anvi-compute-functional-enrichment -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
                                          -g saccharibacteria-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_PATHWAY \
                                          -o saccharibacteria-PAN-enriched-pathways-group.txt \
                                          --functional-occurrence-table-output saccharibacteria-pathways-occurrence-frequency.txt

# additional functional analyses
anvi-compute-functional-enrichment -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
                                          -g saccharibacteria-GENOMES.db \
                                          --category group \
                                          --annotation-source COG20_FUNCTION \
                                          -o saccharibacteria-PAN-enriched-functions-group.txt \
                                          --functional-occurrence-table-output saccharibacteria-functions-occurrence-frequency.txt
# downloading all files to DESKTOP

#############
# Pangenome #
#############
# display pangenome. if this does not work, follow the below Alternate viewing method
# re-open the terminal and login with the following:
ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
srun -p batch -w iris-001 --time=01:00:00 -N 1 -n 1 --pty bash -i     # interactive session (OR) sianvio

# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria
conda activate anvio-7
# run the pangenome interactive and make changes as needed
anvi-display-pan -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db -g saccharibacteria-GENOMES.db --server-only -P 20202
# on DESKTOP in chrome: go to "http://localhost:20202/"
# created bins and "stored the collection" as "default"
### IRIS having issues with SSH-tunneling, so downloaded the "Saccharibacteria" folder to the DESKTOP and ran the pangenome there
# on the desktop - do the following:

# Anvi'o colors
# GM1 == #FED439FF
# GM4 == #709AE1FF
# REF == #7d0b02
```


# Testing ANVI'O KEGG METABOLISM
```
cd /work/projects/nomis/aaron_metaG/IMP3/Prevotella
si      # kofams takes ~22 mins per genome
conda activate anvio-7
anvi-setup-kegg-kofams      # need to do only once - first time

# Below takes ~20 mins per genome, so run with 10 hours at least depending on number of genomes
# running KOfams for contig.db
# https://merenlab.org/software/anvio/help/7/programs/anvi-run-kegg-kofams/
for i in `cat list`
do
    anvi-run-kegg-kofams -c "$i".db -T 28 --just-do-it
done 

# estimating metabolism for multipel genomes
# https://merenlab.org/software/anvio/help/7/programs/anvi-estimate-metabolism/#multi-mode-running-metabolism-estimation-on-multiple-contigs-databases
anvi-estimate-metabolism -e prevotella-genomes.txt --matrix-format

# Num Contigs DBs in file ......................: 9
# Metagenome Mode ..............................: False
# Output matrix for "completeness" .............: kegg-metabolism-completeness-MATRIX.txt
# Output matrix for "presence" .................: kegg-metabolism-presence-MATRIX.txt
# Output matrix for "ko_hits" ..................: kegg-metabolism-ko_hits-MATRIX.txt


## Ran the "anvio metabolism module" using a "BASH" script for "saccharibacteria" as follows
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria
sbatch run_anvi-kofams.sh       # jobID: 2213473

# computing enrichment
conda activate anvio-7
# anvi-estimate-metabolism -e saccharibacteria-genomes.txt

awk '{print $0=$1"\t"$2}' saccharibacteria_layer-additional-data.txt | sed 's/^bin/sample/' > saccharibacteria-groups.txt
anvi-compute-functional-enrichment -M kegg-metabolism_modules.txt \
                               -G saccharibacteria-groups.txt \
                               -o saccharibacteria-functional-enrichment.txt
```

# metaT coverage for "saccharibacteria" for anvi'o
- Recovering coverage values for gene clusters
- exporting gene calls for all the bins' contig dbs
```
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria
srun -p batch -t 4:00:00 -N 1 -n 8 --pty bash -i
conda activate anvio-7 

# add a default collection that includes all gene clusters, so there is
# a collection called 'DEFAULT' with a bin called 'EVERYTHING' that
# describes all gene clusters
anvi-script-add-default-collection -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db

# Summarize the DEFAULT collection
anvi-summarize -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
               -g saccharibacteria-GENOMES.db \
               -C DEFAULT \
               -o saccharibacteria_bins-Pan/SUMMARY
# HTML output: /mnt/irisgpfs/projects/nomis/aaron_metaG/IMP3/saccharibacteria/saccharibacteria_bins-Pan/SUMMARY/index.html

# unzip the summary output for downstream analyses
gzip -d saccharibacteria_bins-Pan/SUMMARY/Saccharibacteria_bins_gene_clusters_summary.txt.gz

# getting gene call ids
for i in $(cat list)
do
    anvi-export-gene-calls -c "$i".db -o "$i"_gene_calls.txt --gene-caller prodigal
done

# Merging "gene_call_ids" and "original" contig IDs
# creating a snakefile to add contig IDs to the anvio gene_call_ids columns
cp /scratch/users/sbusi/scripts/snakefiles/anvio_collate_snakefile.smk .
# created a config file

rule anvio_collate:
    input:
        m1=os.path.join(DATA_DIR, "saccharibacteria_bins-Pan/SUMMARY/Saccharibacteria_bins_gene_clusters_summary.txt"),
        m2=expand(os.path.join(DATA_DIR, "{sample}_gene_calls.txt"), sample=SAMPLES)
    output: os.path.join(DATA_DIR, "metaT_saccharibacteria_gene_cluster_data.txt")
    run:
        # reading the anvio_gene_cluster_summary file
        summary=pd.read_csv(input.m1, sep="\t", header=0)
        summary.set_index(['genome_name', 'gene_callers_id'], inplace=True)
        summary['contig']=""
        
        for bins in input.m2:
            
            print(bins) # sanity check
            # reading the contig_IDs file
            contigs=pd.read_csv(bins, sep="\t", header=0)
            
            # adding filename as column and editing column to match the summary file "genome_name" column
            contigs['genome_name']=os.path.basename(bins)
            contigs['genome_name']=contigs['genome_name'].str.replace('_gene_calls.txt', '').str.replace('.', '_')
            contigs['genome_name']=contigs['genome_name'].astype(str)
            contigs.set_index(['genome_name', 'gene_callers_id'], inplace=True)

            # merging the contigs file with the summary file
            # summary=summary.merge(contigs['contig'], left_index=True, right_index=True)
            # summary.loc[contigs.index, 'contig']=contigs['contig']
            summary.loc[summary.index.intersection(contigs.index), 'contig']=contigs['contig']
        summary.to_csv(output[0], sep='\t', index=True, header=True)

# to run
snakemake -s anvio_collate_snakefile.smk --use-conda --cores 8 -rpn

#########################
# Adding metaT to anvio #
#########################
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria
mkdir bam_files
conda activate anvio-7
# Coverage from metaT bam
for file in $(cat samples)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Assembly/mt*bam bam_files/"$file"_mt.reads.sorted.bam
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Assembly/mt*bai bam_files/"$file"_mt.reads.sorted.bam.bai
done

# generated sample list and respective contigs list as follows:
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/bam_files
for file in *.bai
do 
    x=$(basename -s '_mt.reads.sorted.bam.bai' "$file")
    grep "$x" /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/metaT_saccharibacteria_gene_cluster_data.txt | awk '$14 ~ /contig/ {print}' | awk '{print $14}' > "$x"_contig_list
done

# getting the coverage for contigs of the bins
for file in *.bai
do 
    x=$(basename -s '_mt.reads.sorted.bam.bai' "$file")
    anvi-script-get-coverage-from-bam -b "$x"_mt.reads.sorted.bam -l "$x"_contig_list -m contig -o "$x"_cov.txt
done

# To get the GC and corresponding contig IDs
for file in *.bai
do
    x=$(basename -s '_mt.reads.sorted.bam.bai' "$file")
    awk -F"\t" '$1 ~/'"$x"'/ {print $4"\t"$20}' ../metaT_saccharibacteria_gene_cluster_data.txt > "$x"_GC_contig_list
done

# getting list of only the bins
cp ../list bins_list
# extracting contig headers
for file in $(cat bins_list)
do 
    grep '>' ../"$file".fa | sed 's/>//g' > "$file"_contig_list
done

# extracting the coverage from the bam files
for y in $(cat bins_list)
    do 
        x=$(echo "$y" | cut -d'_' -f1)
        anvi-script-get-coverage-from-bam -b "$x"_mt.reads.sorted.bam -l "$y"_contig_list -m contig -o "$y"_cov.txt
    done


# To get the GC and corresponding contig IDs
for y in $(cat bins_list)
do
    awk -F"\t" '$1 ~/'"$y"'/ {print $4"\t"$20}' ../metaT_saccharibacteria_gene_cluster_data.txt > "$y"_GC_contig_list
done

# creating a new snakefile to get metaT coverage for genomes for anvio input
cp /scratch/users/sbusi/scripts/snakefiles/metaT_coverage_snakefile.smk .
cp /scratch/users/sbusi/scripts/snakefiles/metaT_coverages_for_anvio.R .
cp ../metaT_saccharibacteria_gene_cluster_data.txt .
# edited the above files as shown below

rule metaT_coverage:
    input:
        metaT_cluster_file=os.path.join(DATA_DIR, "metaT_saccharibacteria_gene_cluster_data.txt"),
#        genome_name="{print('imp',{wildcards.sample},'_contigs', sep='')}",
        coverage_file=os.path.join(DATA_DIR, "{sample}_cov.txt")
    output: metaT_coverage=os.path.join(DATA_DIR, "{sample}_metaT_cov.txt")
    conda: "/home/users/sbusi/apps/conda_envs/renv.yaml"
    message: "Get metaT coverages per gene cluster for sample(s): {wildcards.sample}"
    script:
        "metaT_coverages_for_anvio.R"

# metaT_coverages_for_anvio.R file

#!/usr/bin/env R
library("dplyr")

# read the gene clusters summary table which is the output of
# anvi-summarize command run prior:
gene_clusters_df <- read.table(file = snakemake@input[["metaT_cluster_file"]],
                               header = TRUE,
                               sep = "\t",
                               quote = "")
sample=gsub('\\.', '_', sub('\\_cov\\.txt','',basename(snakemake@input[["coverage_file"]]))))
cat(sample)
gene_clusters_df_contigs <- gene_clusters_df[gene_clusters_df$genome_name == gsub('\\.', '_', sub('\\_cov\\.txt','',basename(snakemake@input[["coverage_file"]]))), ]

# then remove all columns but two
gene_clusters_df_contigs <- gene_clusters_df_contigs[, colnames(gene_clusters_df_contigs) %in% c('contig', 'gene_cluster_id', 'gene_callers_id')]
head(gene_clusters_df_contigs)

# learn gene coverages for all  20369 metagenome using
# the summary of the merged profile database for 20369:
gene_coverages_df <- read.table(file=snakemake@input[["coverage_file"]], header=TRUE, sep="\t", quote="")
merged_gc_cov <- left_join(gene_coverages_df, gene_clusters_df_contigs, by = "contig")

mean_coverage_gene_clusters_df <- merged_gc_cov %>%
                                         group_by(gene_cluster_id) %>%
                                         summarize(mean(coverage)) %>% dplyr::rename(., "coverage"="mean(coverage)")
write.table(mean_coverage_gene_clusters_df, file = snakemake@output[["metaT_coverage"]], sep="\t", row.names=FALSE, quote=FALSE)

# merging all the "_metaT_cov.txt" files 
# added the below to the snakefile as a rule

# since no metaT available - manually created the files
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/bam_files
si
conda activate anvio-7
sed -i s'/contig/gene_cluster_id/g' CP040003_edited_cov.txt > CP040003_edited_metaT_cov.txt
sed -i s'/contig/gene_cluster_id/g' CP040004_1_edited_cov.txt > CP040004_1_edited_metaT_cov.txt

# Run the below to merge the files
import os 
import glob 
import pandas as pd
from functools import reduce

mylist = [f for f in glob.glob("*metaT_cov.txt")]
dataframes = [ pd.read_csv( f, sep="\t") for f in mylist ] # add arguments as necessary to the read_csv method
merged = reduce(lambda left,right: pd.merge(left,right,on='gene_cluster_id', how='outer'), dataframes)
names=['gene_cluster_id']+mylist
new_cols=list(map(lambda x: x.replace('.txt',''),names))
merged.columns=new_cols
merged.fillna('', inplace=True)

merged.to_csv(output[0], sep='\t', index=False, header=True)
#merged.to_csv("saccharibacteria_gene_clusters_additional_data.txt", sep='\t', index=False, header=True)

# (OR) run the snakemake file as follows
rm *_gene_clusters_additional_data.txt  # removing existing file
snakemake -s metaT_coverage_snakefile.smk --cores 24 -rpn 

# Importing additional data into the pangenome and finalizing it
# We the newly generated additional data into our pangenome:
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria
cp /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/bam_files/saccharibacteria_gene_clusters_additional_data.txt .

anvi-import-misc-data saccharibacteria_gene_clusters_additional_data.txt \
                      -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
                      --target-data-table items

# And visualized the pangenome again with all the new additional data layers we just imported:
ssh -L 20202:iris-001.iris-cluster.uni.lux:20202 -p 8022 sbusi@access-iris.uni.lu
srun -p batch -w iris-001 --time=01:00:00 -N 1 -n 1 --pty bash -i     # interactive session (OR) sianvio

# go to the working folder
cd /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria
conda activate anvio-7

# run the pangenome interactive and make changes as needed
anvi-display-pan -p saccharibacteria_pangenome_output/Saccharibacteria_bins-PAN.db \
    -g saccharibacteria-GENOMES.db --server-only -P 20202

# Anvi'o colors
# GM1 == #FED439FF
# GM4 == #709AE1FF
# REF == #7d0b02
```

# Date: 2021-01-06 09:39:08
# Assembly SOURMASH
- Running sourmash on assemblies
```
si10        # interactive session
cd /work/projects/nomis/aaron_metaG/IMP3
mkdir sourmash && /work/projects/nomis/aaron_metaG/IMP3/sourmash

conda activate sourmash
# symlinking the assemblies to current directory
for file in $(cat list)
do 
    ln -vs /work/projects/nomis/aaron_metaG/IMP3/"$file"/run1/Assembly/mgmt.assembly.merged.fa \
        "$file"_assembly.fa
done

# calculating signatures
sourmash compute -k 31 *.fa
sourmash compare *.sig -o aaron_assembly_sourmash_comp
sourmash compare *.sig --csv aaron_assembly_sourmash_comp.csv
# saving labels to: aaron_assembly_sourmash_comp.labels.txt
# saving distance matrix to: aaron_assembly_sourmash_comp
sourmash plot aaron_assembly_sourmash_comp --labels
# saving histogram of matrix values => aaron_assembly_sourmash_comp.hist.png
# wrote dendrogram to: aaron_assembly_sourmash_comp.dendro.png
# wrote numpy distance matrix to: aaron_assembly_sourmash_comp.matrix.png
# 0       GM1a_assembly.fa
# 1       GM1b_assembly.fa
# 2       GM1c_assembly.fa
# 3       GM4a_assembly.fa
# 4       GM4b_assembly.fa
# 5       GM4c_assembly.fa
sourmash plot aaron_assembly_sourmash_comp --labels --pdf
# saving histogram of matrix values => aaron_assembly_sourmash_comp.hist.pdf
# wrote dendrogram to: aaron_assembly_sourmash_comp.dendro.pdf
# wrote numpy distance matrix to: aaron_assembly_sourmash_comp.matrix.pdf
```

# File move 
- moving all files to $WORK direcotry to save space on scratch


# Massive *Saccharibacteria* tree 
- Purpose: Building a tree with all *Saccharibacteria* genomes available in NCBI
```
cd /work/projects/nomis/aaron_metaG/IMP3 && mkdir ggtree
cd /work/projects/nomis/aaron_metaG/IMP3/ggtree
conda activate edirect

# getting information about overall files available
# "biosamples" obtained as column from data and metadata which Aaron sent regarding available genomes
cat biosamples | \
join-into-groups-of 500 | \
xargs -n 1 sh -c 'epost -db biosample -id "$0" -format acc | \
elink -target sra |  \
efetch -db sra -format runinfo -mode xml | \
xtract -pattern Row -def "NA" -element Run spots bases spots_with_mates avgLength \
size_MB download_path Experiment LibraryStrategy LibrarySelection LibrarySource \
LibraryLayout InsertSize InsertDev Platform Model SRAStudy BioProject ProjectID \
Sample BioSample SampleType TaxID ScientificName SampleName CenterName \
Submission Consent >> metadata_sra.txt'
# only 138 of the 420 in the list have genomes available so using alternate approach below

# Getting accession IDs for all Saccharibacteria genomes
esearch -db assembly -query '"Saccharibacteria"[Organism] AND latest[filter] AND \
        (all[filter] NOT anomalous[filter] AND all[filter] NOT "derived from \
        surveillance project"[filter])' | esummary | xtract -pattern \
        DocumentSummary -element AssemblyAccession > saccharibacteria_accession.txt

# downloading fasta files using method provided by Mike Lee: https://github.com/AstrobioMike/bioinf_tools
bit-dl-ncbi-assemblies -w saccharibacteria_accession.txt -f fasta -j 10

## Running tree
conda activate gtotree
gunzip *.gz # unzipping all the assembly files

# Getting saccharimonadaceae bins
for file in $(cat  /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/genome_list)
do 
    cp -v  /work/projects/nomis/aaron_metaG/IMP3/saccharibacteria/"$file" .
done

ls *.fa > genome_list
awk '{print $0=$1"\t"$1}' genome_list | sed 's/.fa//2' > mapping_file 

# created a metadat file based on fasta headers
for file in *.fa; do echo "$file"; head -n 1 "$file"; done | paste - - | sed 's/>//g' > saccharibacteria_metadata.txt

# Running gtotree
GToTree -n 8 -f genome_list -m mapping_file \
  -H /scratch/users/sbusi/tools/miniconda3/envs/gtotree/share/gtotree/hmm_sets/Bacteria_and_Archaea.hmm \
      -o saccharibacteria_375_GToTree_output
# Log file written to:
#         saccharibacteria_375_GToTree_output/gtotree-runlog.txt
#     Programs used and their citations have been written to:
#         saccharibacteria_375_GToTree_output/citations.txt

# converting the tree file to distance matrix in R
conda activate renv
R
library(ape)
sac_tree<-read.tree("saccharibacteria_375_GToTree_output/saccharibacteria_375_GToTree_output.tre")
sac_PatristicDistMatrix<-cophenetic(sac_tree)
sac_matrix<-as.data.frame(as.matrix(sac_PatristicDistMatrix))
write.csv(sac_matrix,file = "saccharibacteria_Bsubtilis_tree_distance_matrix.csv", quote = FALSE)

# Running GToTree with "Bacteria.hmm"
GToTree -n 8 -f genome_list -m mapping_file \
  -H /scratch/users/sbusi/tools/miniconda3/envs/gtotree/share/gtotree/hmm_sets/Bacteria.hmm \
      -o saccharibacteria_375_BacteriaHMM_GToTree_output
# Log file written to:
#         saccharibacteria_375_BacteriaHMM_GToTree_output/gtotree-runlog.txt
#     Programs used and their citations have been written to:
#         saccharibacteria_375_BacteriaHMM_GToTree_output/citations.txt

# converting the tree file to distance matrix in R
conda activate renv
R
library(ape)
sac_bac_tree<-read.tree("saccharibacteria_375_BacteriaHMM_GToTree_output/saccharibacteria_375_BacteriaHMM_GToTree_output.tre")
sac_bac_PatristicDistMatrix<-cophenetic(sac_bac_tree)
sac_bac_matrix<-as.data.frame(as.matrix(sac_bac_PatristicDistMatrix))
write.csv(sac_bac_matrix,file = "saccharibacteria_BacteriaHMM_distance_matrix.csv", quote = FALSE)
```