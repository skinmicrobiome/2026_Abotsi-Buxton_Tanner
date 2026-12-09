use strict;
use Bio::SeqIO;

if (scalar(@ARGV<0)){die "FATAL: please supply a reference fasta and one or more signature files\n"};

my $genome=shift(@ARGV);
my $seqio_object = Bio::SeqIO->new(-file => $genome); 
my $seq_object = $seqio_object->next_seq;
my $s=$seq_object->seq();

print STDERR "$genome loaded, ".length($s)." nt\n";

my @sig=@ARGV;

print join("\t","genome","sigsnps","ref_match")."\n";
foreach my $f (@sig)
  {
    open(INF,"<$f") or die "can't open signature file\n";
    my $head=<INF>;
    my $match=0;
    my $n=0;
    while (my $newlin=<INF>)
      {
        $n++;
        chomp($newlin);
        my ($label,$chr,$pos,$ref,$alt)=split(/\,/,$newlin);
        if (lc($ref) eq lc(substr($s,$pos-1,1))){$match++};
      }
    close(INF);
    print join("\t",$genome,$f,$match."/".$n)."\n";
  }
