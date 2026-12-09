use strict;
use Data::Dumper;
use FindBin;                # where was script installed?
use lib $FindBin::Bin;      # use that dir for libs, too
use list_util;

#read two signature/lineage SNP files and report how similar they
#are using jaccard of positions 

#site,CHR,POS,ref_allele,clade_variant_allele
#site_956,NZ_AP019723.1,21574,c,t
#site_1116,NZ_AP019723.1,25048,g,a

#get positions in each signature file
if (scalar(@ARGV)!=2){die "FATAL: please supply two signature files\n"};
my ($sigf1,$sigf2)=@ARGV;

my @l1=load_sig($sigf1);
my @l2=load_sig($sigf2);

my $intersect=list_util::intersection(\@l1,\@l2);
my $union=list_util::union(\@l1,\@l2);
my $jac=sprintf("%.2f",(scalar(@{$intersect})/scalar(@{$union})));

print join("\t","sig_file1","sig_file2","l1","l2","jaccard")."\n";
print join("\t",$sigf1,$sigf2,scalar(@l1),scalar(@l2),$jac)."\n";

#print Dumper(\@l1);
#print Dumper(\@l2);

##########
# SUB

sub load_sig
  {
    my $s=$_[0];
    my @ret;
    open(INF,"<$s") or die "can't open $s\n";
    my $head=<INF>;chomp($head);
    if ($head ne "site,CHR,POS,ref_allele,clade_variant_allele"){print STDERR "WARN: bad header? $head\n"};
    while (my $newlin=<INF>)
      {
        chomp($newlin);
        my ($lab,$chr,$pos,$ref,$alt)=split(/\,/,$newlin);
        #push(@ret,$chr.";".$pos); #uncomment if we are dealing with multi fasta
        push(@ret,$pos);
      }
    close(INF);
    return(@ret);
  }
