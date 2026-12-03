FFPEv3 (run 261119, NextSeq 1000): one section, one GEM well, puck PRE-LOADED with adapter 2
==========================================================================================

  section (sample_id)  FFPEv3
  adapter 1 (RNA)      A-F07 = ACGGTACGAC   -> GEX library SI-TS-F10,  FASTQs FFPEv3_GEX_S1_L001_*
  adapter 2 (puck)     A-E07 = TCGTTCCATA   -> spatial library SI-TT-A1, FASTQs FFPEv3_spatial_S2_L001_*
  puck                 260806_SL-EXR_0347_B23Y2Y5LT4 / D703D504 / core (484,779 beads)

The FASTQs are not named after the 10x index (SI-TS-.., SI-TT-..) but FFPEv3_GEX / FFPEv3_spatial,
so these names go in the sheet: Sample = FFPEv3_GEX (Cell Ranger), sb_index = FFPEv3_spatial
(Slide-tags). Both are just "the start of the FASTQ file names".

1. Copy the data into the workspace bucket (once; Terra terminal or any machine with gcloud)
-------------------------------------------------------------------------------------------
B=gs://fc-secure-d99fbd65-eb27-4989-95b4-4cf559aa7d36
gcloud storage cp "gs://macosko_data/arios/fastqs/261119_VL00181_182_AAJKLHMM5/FFPEv3_*" \
    $B/fastqs/261119_VL00181_182_AAJKLHMM5/
gcloud storage cp gs://macosko_data/arios/processed_results/2026-11_FFPEv3_GK/puck/Puck.csv \
    $B/recon/260806_SL-EXR_0347_B23Y2Y5LT4/D703D504/core/Puck.csv
gcloud storage cp FFPEv3_261119-* $B/flex/cumulus_cellranger_inputs/FFPEv3_261119/

(Reading straight from gs://macosko_data also works if that bucket gives read access to your
Terra proxy group: then put those paths in the sample sheet instead.)

2. Run
------
Terra > cellranger_workflow > upload FFPEv3_261119-terra_inputs.json > Save > Launch. Wait.
Terra > slidetags_flex      > upload the same JSON                    > Save > Launch.
Results: $B/flex/outputs/FFPEv3_261119/flex_slidetag_out/summary/FFPEv3/

3. Compare with the collaborator's results (lab R pipeline, cmes = 10, 19,591 of 40,588 placed)
--------------------------------------------------------------------------------------------
L=gs://macosko_data/arios/processed_results/2026-11_FFPEv3_GK
python3 tools/compare_with_lab.py \
    $B/flex/outputs/FFPEv3_261119/flex_slidetag_out/summary/FFPEv3/coords.csv \
    $L/spatial/coords.csv --lab-coords2 $L/spatial/coords2.csv \
    --lab-whitelist $L/spatial/cb_whitelist.txt --out FFPEv3_vs_lab.pdf
It prints who is placed by whom and how far apart the two positions are, and writes a PDF.
Also compare the number of nuclei Cell Ranger called (our PDF page 1 vs their 40,588).
