use strict;
use Data::Dumper;
use FindBin;                # where was script installed?
use lib $FindBin::Bin;      # use that dir for libs, too
use list_util;

#read a vcf file and a collection of members
#output SNPs that are only found in all cluster members (fixed and private)

if (scalar(@ARGV)==0){die "FATAL: please supply VCF prefix member1 member2..."};
my ($vcf,$clustername,@members)=@ARGV;
my %info;
$info{'lineage_label'}=$clustername;

#To match Regina's format we need to include the number of signature
#SNPs which is only available at the end. Write to tmp file and rename.
my $tmpf="tmpsig_".$$."_".int(rand(100)).".txt";
$info{'tmpf'}=$tmpf;
open(OUT,">$tmpf") or die "can't open $tmpf\n";
print OUT "site,CHR,POS,ref_allele,clade_variant_allele\n";

#parse vcf and write any signature SNPs we find:
open(INF,"<$vcf") or die "can't open $vcf\n";
my @header;
while (my $newlin=<INF>)
  {
    #ignore vcf info rows
    if ($newlin=~/^\#\#/){next};

    chomp($newlin);
    if ($newlin=~/^\#CHROM/)
      {
        #column names
        $newlin=~s/^\#//;
        @header=split(/\t/,$newlin);
        next;
      }
    my @val=split(/\t/,$newlin,-1);
    if (scalar(@header) != scalar(@val)){die "FATAL: parsing error (1)\n"};
    $info{'n_record'}++;
    my $CHROM =$val[0];
    my $POS   =$val[1];
    my $ID    =$val[2];
    my $REF   =$val[3];
    my $ALT   =$val[4];
    my @alts=split(/\,/,$ALT); #in case multiple alt alleles
    $info{"n_alt_allele-".scalar(@alts)}++;
    my $QUAL  =$val[5];
    my $FILTER=$val[6];
    my $INFO  =$val[7];
    my $FORMAT=$val[8];
    
    #convert record to hash for easy lookup
    my %record;
    for (my $i=0;$i<scalar(@header);$i++){$record{$header[$i]}=$val[$i]};

    #alt allele should be same across all cluster members
    my %tmp;              #hold allele counts
    my $lineage_allele="NA";   #if fixed, set to allele
    my $is_lineage_fixed=0;
    foreach my $l (@members){$tmp{$record{$l}}++;$lineage_allele=$record{$l}};
    if (scalar(keys(%tmp))==1)
      {
        $is_lineage_fixed=1;
        $info{'lineage_fixed'}++;
      }
    else {$lineage_allele="NA";next};
   
    #alt allele should be private to the cluster (not in others)
    my $is_private=1;
    for (my $i=9;$i<scalar(@header);$i++)
      {
        if (list_util::is_on_list($header[$i],\@members)){next}; #skip cluster/lineage members
        if ($record{$header[$i]} == $lineage_allele){$is_private=0};
      }
    if ($is_private==1 && $is_lineage_fixed==1)
      {
        $info{'lineage_fixed_and_private'}++;
        #site,CHR,POS,ref_allele,clade_variant_allele
        #site_1089,NZ_AP019723.1,21574,c,t

        if ($ALT ne $alts[$lineage_allele-1]){print STDERR "WARN: double check multiallele position $POS\n"};
        print OUT join(",","site_".$info{'n_record'},$CHROM,$POS,lc($REF),lc($alts[$lineage_allele-1]))."\n";
      }

  }
close(INF);
close(OUT);
my $outf=$clustername."_".$info{'lineage_fixed_and_private'}."_sites_sig.csv";
$info{'outf'}=$outf;
system("mv $tmpf $outf");
print Dumper(\%info);
