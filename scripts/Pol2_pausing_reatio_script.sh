

analyzeRNA.pl rna mm10 -d ../../SMRT_pol2_chipseq/tagdir/SMRT_ctrl_uns_R2_pol2_dedup/ ../../SMRT_pol2_chipseq/tagdir/SMRT_ctrl_CpG_6h_R2_pol2_dedup/ ../../SMRT_pol2_chipseq/tagdir/SMRT_KD_uns_R2_pol2_dedup/ ../../SMRT_pol2_chipseq/tagdir/SMRT_KD_CpG_6h_R2_pol2_dedup/ -count genes -pausing 200 > SMRT_pol2_pausing_ratio.tsv

analyzeRNA.pl rna mm10 -d ../../NCOR1_pol2_chipseq/tagdir/polII_0hr_ctrl/ ../../NCOR1_pol2_chipseq/tagdir/polII_0hr_KD/ ../../NCOR1_pol2_chipseq/tagdir/polII_2hr_ctrl/ ../../NCOR1_pol2_chipseq/tagdir/polII_2hr_KD/ ../../NCOR1_pol2_chipseq/tagdir/polII_6hr_ctrl/ ../../NCOR1_pol2_chipseq/tagdir/polII_6hr_KD/ -count genes -pausing 200 > NCOR1_pol2_pausing_ratio.tsv
