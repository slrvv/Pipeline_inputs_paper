################################################################################
#                                                                              #
# cut & tag pipeline R-loop project                                            #
#                                                                              #
# all modules together                                                         #
# wetlab: Serkan Meydaner & Celeste Franconi                                   #
# purpose: This script puts all module scripts together (one script per step)  #
# for the analysis of the Cut&tag data. Paired-end sequencing and no Spike-In  #
################################################################################


#--------------------------Project Paths---------------------------------------#
#project folder
PROJECTROOT=/project/ChromGroup_Seq_data/Serkan/2024_09
#rootfolder to the raw experimental data
RAWROOT=/project/avitidata/pipelined/20240917_AV234501_A-PE75-Ad-FS-HO/Samples/V
#path to your experimental data
PIPELINE=$PROJECTROOT/pipeline
#csv file with all of the experiments and a short id name
EXPSUMMARY=$PROJECTROOT/experiment_summary.csv
#csv file with all of the experiments but replicates are given in columns
#more suitable for the alignment step
EXPSUMMARYAL=$PROJECTROOT/experiment_summary_alignment.csv
EXPSUMMARYPEAKS=$PROJECTROOT/experiment_summary_peaks.csv
DUPREMOVE=true #set to true if you want to have the duplicate removal files converted
IGGNEED=true #set to true if you want to remove IgG from bw files



#-------------------------Module Paths-----------------------------------------#
#bash file that does the first step QC
QC=$PIPELINE/1_QualityControl/1_QC_Preprocessing.sh
#bash file for alignment
ALIGN=$PIPELINE/2_Alignment/2_Alignment.sh
#bash file for spike in calibration
SPIKEIN=$PIPELINE/2_Alignment/2bis_SpikeInAlignment.sh
#makes a summary of seq depth
SUMMARYAL=$PIPELINE/3_AssessAlignment/3_MappingSummary.R
#assess duplicates
DUP=$PIPELINE/3_AssessAlignment/3_DuplicateAssess.sh
#Fragment assessment
FRAG=$PIPELINE/3_AssessAlignment/3_FragAssess.sh
#summary of fragment and duplicates assessment
DUPSUM=$PIPELINE/3_AssessAlignment/3_DuplicateAssessSumary.R
FRAGSUM=$PIPELINE/3_AssessAlignment/3_FragAssessSumary.R
SPIKEINSUM=$PIPELINE/3_AssessAlignment/3_SpikeinSummary.R
#Filterandconvert
FILTERCONV=$PIPELINE/4_FilteringAndConversion/4_FilterAndConvert.sh
#Replicate reproducibility assessment
REPREPRO=$PIPELINE/4_FilteringAndConversion/4_DeeptoolsHeatmap.sh
SORTINDEX=$PIPELINE/4_FilteringAndConversion/4_SortAndIndexBAM.sh
#Substract Igg 
IGGSUB=$PIPELINE/5_SubstractionAndScaling/5_IgGSubstract.sh
IGGSUBR=$PIPELINE/5_SubstractionAndScaling/5_IgGSubstract.R
#Peak calling modules
PEAKS=$PIPELINE/6_PeakCalling/6_PeakCalling.sh
PEAKSUMM=$PIPELINE/6_PeakCalling/6_PeakCallingSummary.R
PEAKSUMMFILT=$PIPELINE/6_PeakCalling/6_PeakCallingSummaryFiltered.R
PEAKSFRIP=$PIPELINE/6_PeakCalling/6_PeakCallingFrips.R
MERGEPEAKS=$PIPELINE/6_PeakCalling/6_MergingReplicates.sh
RMBLACKLIST=$PIPELINE/6_PeakCalling/6_RemoveBlacklist.sh
#-------------------------1. Quality Control-----------------------------------#

# Quality control each experiment. EXPSUMMARY is a table containing the file names
# for each experiment and a summary name. The FASTQC results are saved under
# the FastQC folder with subfolder name after the short experiment summary name
# split[0] is summary name split[1] is file name
echo "Quality Control with FASTQC"
echo " "
mkdir -p $PROJECTROOT/FastQCResults/
while read line ; do
   set $line
   IFS=$','; split=($line); unset IFS;
   echo "Name of experiment ${split[0]}"
   echo "Name of file ${split[1]}"
   bash ${QC} $PROJECTROOT/FastQCResults/${split[0]} $RAWROOT/${split[1]}
   echo " "
done < <(tail -n +2 $EXPSUMMARY)

#---------------------------2. Alignment---------------------------------------#

# Use bowtie2 : https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml #end-to-end-alignment-example

#Alignment for each experiment, all experiments are paired so we have 2 files
#per experiment. EXPSUMMARYAL has one row per experiment and columns per file. split[0] is the name
#of the experiment split[1] is R1 and split[2] is R2.

cores=8 # Feel free to change this variable

# This is not only the path. You need to also state what name you use for
# your files. Example genome.1.bt2  genome.2.bt2 you should say "genome"
ref=/project/genomes/Homo_sapiens/UCSC/hg38/Sequence/Bowtie2Index_Large/genome #you can also change this variable
echo "Alignment to hg38"
echo " "
mkdir -p $PROJECTROOT/alignment/sam/bowtie2_summary
mkdir -p $PROJECTROOT/alignment/bam
mkdir -p $PROJECTROOT/alignment/bed
mkdir -p $PROJECTROOT/alignment/bedgraph

while read line ; do
    set $line
    IFS=$','; split=($line); unset IFS;
    echo "Name of the sample ${split[0]}"
    echo "Name of R1 ${split[1]}"
    echo "Name of R2 ${split[2]}"
    echo $RAWROOT/${split[1]}
    bash $ALIGN $RAWROOT/${split[1]} $RAWROOT/${split[2]} $PROJECTROOT ${split[0]} $ref
    echo " "
done < <(tail -n +2 $EXPSUMMARYAL)

#-------------------3. Alignment Summary and assessment------------------------#
#
# #Produce a table summarizing the sequencing depth of all of the alignments
echo "Make Alignment Summary"
Rscript $SUMMARYAL $PROJECTROOT $EXPSUMMARYAL
echo " "

#Create summary plots for the alignments using the 3_MappingPlots.R script

#Assess the number of duplicates

echo "Assess Duplicates"
while read line ; do
   set $line
   IFS=$','; split=($line); unset IFS;
   echo "Name of the sample ${split[0]}"
   bash $DUP $PROJECTROOT ${split[0]}
   echo " "
done < <(tail -n +2 $EXPSUMMARYAL)

echo " "
#Assess Fragment size

echo "Assess Fragment Size"
while read line ; do
    set $line
    IFS=$','; split=($line); unset IFS;
    echo "Name of the sample ${split[0]}"
    bash $FRAG $PROJECTROOT ${split[0]}
    echo " "
done < <(tail -n +2 $EXPSUMMARYAL)

#Generate summary tables for fragnment and duplicates statistics
echo "Summary Tables"
Rscript $DUPSUM $PROJECTROOT $EXPSUMMARYAL
Rscript $FRAGSUM $PROJECTROOT $EXPSUMMARYAL

#If you want to make plots to visualize fragment and duplicate statistics
#3_PlotsFragandDup.R

#------------------4. Filter and convert---------------------------------------#
#minquality score to be filtered
MINQUAL=2 ## Feel free to change this variable

#Filter and convert & reproducibility assessment

# Explanation of all of these formats: https://genome.ucsc.edu/FAQ/FAQformat.html
echo "Filter and convert"
while read line ; do
    set $line
    IFS=$','; split=($line); unset IFS;
    echo "Name of the sample ${split[0]}"
    bash $FILTERCONV $MINQUAL $PROJECTROOT ${split[0]} $DUPREMOVE
    echo " "
done < <(tail -n +2 $EXPSUMMARYAL)

#-------------------5. Normalization Igg and Spike in--------------------------#

Spike-In alignment
cores=8

refspike=/project/genomes/Escherichia_coli/K12_DH10B/NCBI/2008-03-17/Sequence/Bowtie2Index/genome
chromSize=$PIPELINE/hg38.chrom.sizes
echo " "
while read line ; do
    set $line
    IFS=$','; split=($line); unset IFS;
    echo "Name of the sample ${split[0]}"
    echo "Name of R1 ${split[1]}"
    echo "Name of R2 ${split[2]}"
    bash $SPIKEIN  $PROJECTROOT $RAWROOT/${split[1]} \
    $RAWROOT/${split[2]} ${split[0]} $refspike $chromSize $DUPREMOVE
    echo " "
done < <(tail -n +2 $EXPSUMMARYAL)


#create a table summarizing the spike in alignments
# echo "Spike-in summary"
Rscript $SPIKEINSUM $PROJECTROOT $EXPSUMMARYAL

echo "Convert normalized to bigwig"


##Igg substraction need to transform to bw files
#echo "Convert normalized to bigwig"

while read line ; do
  set $line
  IFS=$','; split=($line); unset IFS;
  bedGraphToBigWig $PROJECTROOT/alignment/bedgraph/${split[0]}_bowtie2.fragments.normalized.bedgraph \
  $chromSize $PROJECTROOT/alignment/bigwig/${split[0]}_bowtie2.fragments.normalized.bw
done < <(tail -n +2 $EXPSUMMARYAL)

# BW normalized, w/o Igg subs, with dedup
if [ "$DUPREMOVE" = true ]; then
 echo "Convert normalized and deduplicated to bigwig"
 while read line ; do
  set $line
  IFS=$','; split=($line); unset IFS;
  bedGraphToBigWig $PROJECTROOT/alignment/bedgraph/${split[0]}_bowtie2.rmDup.fragments.normalized.bedgraph \
  $chromSize $PROJECTROOT/alignment/bigwig/${split[0]}_bowtie2.rmDup.fragments.normalized.bw
 done < <(tail -n +2 $EXPSUMMARYAL)
fi

if [ "$IGGNEED" = true ]; then
 echo "Igg substraction"
 while read line ; do
      set $line
      IFS=$','; split=($line); unset IFS;
      bash $IGGSUB $PROJECTROOT ${split[0]}  \
      ${split[1]} $DUPREMOVE
 done < <(tail -n +2 $EXPSUMMARYPEAKS)

 # Set negative values to 0. You can choose to not do this part if you dont
 # have negative values.

 while read line ; do
      set $line
      IFS=$','; split=($line); unset IFS;
      Rscript $IGGSUBR $PROJECTROOT ${split[0]} $DUPREMOVE
 done < <(tail -n +2 $EXPSUMMARYPEAKS)
fi


#------------------6. Peak Calling with SEACR----------------------------------#

#For the first round many of the experiments didn't work. We keep only the
#following:
#1. H3K27ac_1_bowtie2.fragments.bw
#2. H3K4me1_1_bowtie2.fragments.bw
#3. H3K4me3_1_bowtie2.fragments.bw
#4. H3K4me3_2_bowtie2.fragments.bw
#5. Flag_1_bowtie2.fragments.bw

#These are listed in file $EXPSUMMARYPEAKS

while read line ; do
    set $line
    IFS=$','; split=($line); unset IFS;
    echo "${split[0]}"
    bash $PEAKS $PROJECTROOT ${split[1]} ${split[0]} $DUPREMOVE
done < <(tail -n +2 $EXPSUMMARYPEAKS)


#Create summary statistics on the peaks called
Rscript $PEAKSUMM $PROJECTROOT $EXPSUMMARYPEAKS

#Rscript $PEAKSFRIP $PROJECTROOT $EXPSUMMARYPEAKS

for sample in H3K4me1 H3K4me3 H3K27ac Flag.mo Flag.rab Cntsi.Flag.m RNAseH1si.fl \
 Topo1si.fl Cntsi.RPA.m RNAH1si.RPA Topo1si.RPA ; do

 bash $MERGEPEAKS $PROJECTROOT $sample
done

bash $PIPELINE/6_PeakCalling/FilterChrom.sh

Rscript $PEAKSUMMFILT $PROJECTROOT $EXPSUMMARYPEAKS


for sample in H3K4me1 H3K4me3 H3K27ac Flag.mo Flag.rab \
Cntsi.Flag.m RNAseH1si.fl Topo1si.fl Cntsi.RPA.m RNAH1si.RPA Topo1si.RPA; do

 bash $RMBLACKLIST $PROJECTROOT $sample
done


bwSuffix=bowtie2.fragments.normalized.filtered.bw
bwPath=$PROJECTROOT/alignment/bigwig

for sample in  RNAseH1si.fl Topo1si.fl Cntsi.RPA.m RNAH1si.RPA Topo1si.RPA ; do
      prun python bigwigCompare -b1 $bwPath/${sample}_1_${bwSuffix} -b2 $bwPath/${sample}_2_${bwSuffix} \
      --operation mean -o $bwPath/${sample}_${bwSuffix}
done


prun python bigwigCompare -b1 $bwPath/IgG.mouse_1_${bwSuffix} -b2 $bwPath/IgG.rabbit_2_${bwSuffix} \
  --operation mean -o $bwPath/IgG_${bwSuffix}



