# Generating lineage-specific SNV collections (signatures)
## lineage-specific SNV extraction: vcf2signature.pl

If you have a VCF file, from Snippy for instance, you can use the vcf2signature.pl script 
to extract lineage-specific SNVs. Supply a vcf, output file prefix and a list of genomes.
```
perl -w vcf2signature.pl core.vcf canc_L12 afity afivz afiwq afhqh
```

That will generate the following file with 161 lineage-specific positions (canc_L12_161_sites_sig.csv):
```
$ head canc_L12_161_sites_sig.csv
site,CHR,POS,ref_allele,clade_variant_allele
site_956,NZ_AP019723.1,21574,c,t
site_1116,NZ_AP019723.1,25048,g,a
site_1204,NZ_AP019723.1,26798,a,g
site_1263,NZ_AP019723.1,27591,c,a
...
```

### Output file format
The signature files contain the positions of SNVs that are unique to the lineage or clade what was specified:

Columns:
* Site = is a text label, just needs to be unique
* CHR = Chromosome or scaffold name
* POS = 1-based coordinate of SNV
* ref_allele = allele at POS in the reference
* clade_variant_allele = alt allele at POS

### Helper scripts
Some helper scripts are provided to help manage lineage-specific SNPs

* check_sigsnp.pl - compares one or more signature files to a reference genome to make sure coordinates and reference alleles match
* sigdiff.pl - compares two signature files and reports the jaccard index of their shared positions

### Test data
We have provided some test data for troubleshooting in the test_data directory.

* core.vcf.bz2 - snippy calls on n=82 C. acnes ST1 cluster representatives (decompress before use)
* GCF_006739385.1_ASM673938v1_genomic.fna.bz2 - C. acnes NBRC 107605 reference (decompress before use)
* cacn_ST1A_161_sites_sig.csv - ST1A signature SNVs file
* cacn_ST1B_164_sites_sig.csv - ST1B signature SNVs file

# Calling lineage-specific SNV alleles from metagenomes: detect_clade_barcode.py
## Quickstart

1. Align metagenomic reads to the same reference that the signature files were generated from (e.g., GCF_006739385.1_ASM673938v1_genomic.fna).
2. Sort and index the resulting alignment. It is important the that resulting file has the ".sorted.bam" extension: ```samtools view --threads 8 -b myaln.sam | samtools sort --threads 8 > myaln.sorted.bam;samtools index --threads 8 myaln.sorted.bam```
3. Run the detection code against a directory of sorted bam files from Step 2 and a single SNV collection:

```
python3 detect_clade_barcode.py --barcode cacn_ST1A_161_sites_sig.csv --bam-dir alignment_dir --outdir output
```

This script will output two files:
* ...per_sample_summary.tsv - sample level summary
* ...per_site_calls.tsv - allele frequencies by SNV site

The site-level calls were used to generate the allele frequency plots in the manuscript.
