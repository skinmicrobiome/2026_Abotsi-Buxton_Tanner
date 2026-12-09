use strict;
package list_util;
use Data::Dumper;

# functions to deal with lists of items.
# lists are usually passed as arrayrefs
  
sub union
  {
    #return the union of two array references
    my ($l1,$l2)=@_;
    my %union;
    foreach my $i (@{$l1}){$union{$i}=1};
    foreach my $i (@{$l2}){$union{$i}=1};
    my @union=keys(%union);
    return(\@union);
  }

sub intersection
  {
    #return the intersection of two array references
    my ($l1,$l2)=@_;
    my %intersection;
    my $union=union($l1,$l2);
    my $h1=arrayref2hashref($l1);
    my $h2=arrayref2hashref($l2);
    foreach my $i (@{$union})
      {
	if (exists($h1->{$i}) && exists($h2->{$i})){$intersection{$i}=1};
      }
    my @intersection=keys(%intersection);
    if (! scalar(@intersection)){return(0)};
    return(\@intersection);
  }

#TODO add Complement (A not in B)

sub is_on_list
    {
      #is the item on the list
      my ($item,$l)=@_;
      my $h=arrayref2hashref($l);
      if (exists($h->{$item})){return(1)} else {return(0)};
    }

sub sample
  {
    #return a random sample of an array reference
    my ($l,$n)=@_;
    fisher_yates_shuffle($l);
    $n--;
    my @sample=@{$l}[0,$n];
    return(\@sample);
  }

######################################

sub fisher_yates_shuffle {
  #shuffle an array reference in place
  my $array = shift;
  my $i;
  for ($i = @$array; --$i; ) {
    my $j = int rand ($i+1);
    next if $i == $j;
    @$array[$i,$j] = @$array[$j,$i];
  }
}

sub arrayref2hashref
  {
    #convert an array reference into a hash reference
    my %hash;
    #print Dumper($_[0]);
    my @arr=@{$_[0]};
    @hash{@arr}=();
    return(\%hash);
  }

sub file2arrayref
{
    my @dat;
    my $file=$_[0];
    open(INF,"<$file") or die "can not open $file for input\n";
    while (my $newlin=<INF>)
    {
	chomp($newlin);
	$newlin=~s/\s.+$//g;
	if ($newlin=~/^$/ || $newlin=~/^\#/){next};
	push(@dat,$newlin);
    }
    close(INF);
    return(\@dat);
}

1;
