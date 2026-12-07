#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;

my $vcf = shift;
my $qual_th = shift;
my $only_snp_shortindel = shift;

if(! $vcf || ! -e $vcf){
	goto END;
}
if(! $qual_th){
	$qual_th = 30;
}
if(! $only_snp_shortindel){
	$only_snp_shortindel = "y";
}

print "! sorting [$vcf]...\n";
my $fh;
if($vcf =~ /\.gz/){
	open($fh, "gzip -dc $vcf |") or goto END;
}
else{
	open($fh, "<", $vcf) or goto END;
}
my $header = "";
my $hash = {};
my @SID;
my $ichr = 0;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line){
		next;
	}
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	if($numA < 9){
		$header .= $line."\n";
	}
	elsif($line =~ /\#CHROM/){
		$header .= $line."\n";
	}
	elsif($A[5] && $A[5] >= $qual_th){
		if($only_snp_shortindel =~ /y/i){
			my $lenR = length($A[3]);
			my $lenA = length($A[4]);
			if(abs($lenR - $lenA) > 5){
				next;
			}
			elsif($lenR > 5 || $lenA > 5){
				next;
			}
		}
		
		if(! defined $hash->{$A[0]}{n}){
			$hash->{$A[0]}{n} = $ichr;
			push(@SID, $A[0]);
			$ichr++;
		}
		if($A[1] =~ /\d/ && $A[1] !~ /\D/){
			$hash->{$A[0]}{data}{$A[1]} .= $line."\n";
		}
	}
}

my $r = $header;
foreach my $sid (@SID){
	my $htmp = $hash->{$sid}{data};
	my @Pos = keys(%{$htmp});
	@Pos = sort {$a <=> $b} @Pos;
	foreach my $p (@Pos){
		$r .= $htmp->{$p};
	}
}

if($r){
	my $rfile = $vcf;
	$rfile =~ s/\.vcf\.gz//;
	$rfile =~ s/\.vcf//;
	$rfile .= "_sorted.vcf";
	open(my $rfh, ">", $rfile);
	print $rfh $r;
	close $rfh;
	
	system("mv $vcf $vcf.backup");
	$vcf =~ s/\.gz//;
	system("mv $rfile $vcf");
}


END:{
	my $end = 1;
}
