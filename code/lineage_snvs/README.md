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
site_2232,NZ_AP019723.1,44512,g,a
site_2488,NZ_AP019723.1,48712,c,t
site_2489,NZ_AP019723.1,48850,g,a
site_2675,NZ_AP019723.1,52471,a,g
site_3145,NZ_AP019723.1,61405,c,t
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
