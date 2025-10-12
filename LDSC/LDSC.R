######create the extension file
.libPaths("/data/slurm/wanghc/R")
library(data.table)
library(dplyr)
library(ieugwasr)
library(plinkbinr)
library(foreach)


exts = c(10000,15000) # try extend for 1k and 10k

for(i in 1:22){
  qtl = fread(paste0("/data/slurm/wanghc/microbiome_QTL/LDscore/Transverse_microbiome_expo_bed/new/Transverse_microbiome_expo_bed/Transverse.chr",i,".signif.hg19.bed"),sep = "\t", header = FALSE)
  for(ext in exts){
    qtl$left = qtl$V3 - ext
    qtl$right = qtl$V3 + ext
    write.table(qtl[,c('V1','left','right')],paste0("/data/slurm/wanghc/microbiome_QTL/LDscore/Transverse_microbiome_expo_bed/new/Transverse_microbiome_expo_bed/Transverse.chr",i,'.signif.hg19.ext',ext,'.bed'),quote=F,sep="\t",col.names=F,row.names=F)
  }
}
######produce the annotation file
for s in $(seq 1 22)
do
/data/slurm/wanghc/ldsc/make_annot.py --bed-file /data/slurm/wanghc/microbiome_QTL/LDscore/Transverse_microbiome_expo_bed/new/Transverse_microbiome_expo_bed/Transverse.chr$s.signif.hg19.ext15000.bed --bimfile /data/slurm/xiongxs/PublicData/LDSC/1000G_EUR_Phase3_plink/1000G.EUR.QC.$s.bim  --annot-file /data/slurm/wanghc/microbiome_QTL/LDscore/annotation_MR_diseases/new/Transverse.signif.hg19.ext15000.chr$s.annot.gz   1>Transverse.$s.out 2>Transverse.$s.err & 
  done
######l2
for a in Transverse Ileum Sigmoid
do

for s  in $(seq 1 22)
        do
    python    /data/slurm/wanghc/ldsc/ldsc.py   --l2 --bfile /data/slurm/xiongxs/PublicData/LDSC/1000G_EUR_Phase3_plink/1000G.EUR.QC.$s  --ld-wind-cm 1 --annot ../annotation_MR_diseases/new/$a.signif.hg19.ext15000.chr$s.annot.gz --thin-annot --out    ../annotation_MR_diseases/new/$a.signif.hg19.ext15000.chr$s  --print-snps /data/slurm/xiongxs/PublicData/LDSC/listHM3.txt 1>$a.$s.2.out 2>$a.$s.2.err &
done
wait
done
######LDSC
cat /data/slurm/wanghc/microbiome_QTL/LDscore/cleaned_filenames.txt   | sed -n  '1,104p' |while read a

do
        for s in Transverse Ileum Sigmoid
        do
                 python    /data/slurm/wanghc/ldsc/ldsc.py   --h2 /data/slurm/wanghc/microbiome_QTL/LDscore/diseases/$a.sumstats  --ref-ld-chr ../annotation_MR_diseases/new/$s.signif.hg19.ext15000.chr,/data/slurm/xiongxs/PublicData/LDSC/1000G_Phase3_baselineLD_v2.2_ldscores/baselineLD. --w-ld-chr /data/slurm/xiongxs/PublicData/LDSC/weights_hm3_no_hla/weights. --overlap-annot --frqfile-chr /data/slurm/xiongxs/PublicData/LDSC/1000G_Phase3_frq/1000G.EUR.QC. --out /data/slurm/wanghc/microbiome_QTL/LDscore/LDSC_out_MR_diseases_ext15k/$s/$s.$a.baseline_v2.2.coeff --print-coefficients 1>../LDSC_out_MR_diseases_ext15k/$s.$a.out 2>../LDSC_out_MR_diseases_ext15k/$s.$a.err &
        done
        wait
done
