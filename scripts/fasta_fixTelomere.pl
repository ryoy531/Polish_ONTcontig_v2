#!/usr/bin/perl -w
use strict;
use warnings;
use threads;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "fasta_fixTelomere.pl version 1.01\n";
$version .= "last update: [2025\/10\/28]\n";

#print "$version";

#-------------------------------------------------------------------------------

my $file = shift;
my $telomereseq = shift;
my $q = shift;
my $rfile = shift;

my $region_edge = 200 * 1000;
my $offset = 10000;					# not use
my $thblockspan = 1000;
my $th_telolen = 2000;				# least telomere length
my $core = 1;

unless($file){
	$file = File_select(".fa", "fasta");
}

unless($telomereseq){
	RETURN1:{
		my $ret = 1;
	}
	
	print "\nEnter telomere seq (default 'CCCTAAA'): ";
	$telomereseq = <STDIN>;
	$telomereseq =~ s/\n//;
	$telomereseq =~ s/\r//;
	unless($telomereseq){
		$telomereseq = "CCCTAAA";
	}
	my $tester = $telomereseq;
	$tester =~ s/,//g;
	if(! $tester){
		print "! error: no input\n";
		goto RETURN1;
	}
	print "! [$telomereseq]\n";
}

unless($offset){
	print "\nEnter offset bp to extend removal (default 10000): ";
	$offset = <STDIN>;
	$offset =~ s/\n//;
	$offset =~ s/\r//;
	unless($offset){
		$offset = 10000;
	}
	unless($offset =~ /[0-9]/){
		if($offset =~ /[a-z]/i){
			$offset = 10000;
		}
	}
	print "! [$offset] bp\n";
}

unless($core){
	RETURN2:{
		my $RETURN2;
	}
	
	print "\nEnter CPU threads used for analysis (default 24): ";
	$core = <STDIN>;
	$core =~ s/\n//;
	$core =~ s/\r//;
	unless($core){
		$core = 24;
	}
	unless($core =~ /[0-9]/){
		if($core =~ /[a-z]/i){
			print "! error: not numerous input [$core]\n";
			goto RETURN2;
		}
	}
	print "! [$core]\n";
}

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	unless($q){
		$q = "y";
	}
}

if($q =~ /y/i || $q =~ /pipe/i){
	my $qstr = $file;
	$qstr =~ s/\/qstr/\/blast/;
	$qstr =~ s/\.fasta//;
	$qstr =~ s/\.ffa//;
	$qstr =~ s/\.fa//;
	$qstr =~ s/\.\/blast_result\///;
	
	if(! $rfile){
		$rfile = $qstr."_fixTelom".".fasta";
	}
	my $sfile = $qstr."_telomere_stats.tsv";
	if($q =~ /pipe/i){
		$sfile = "telomere_stats.tsv";
	}
	
	my $nfasta = "";
	my $rstat = "seqID\toriginal length (bp)\t5'-telomere pos0\t5'-telomere pos1\t3'-telomere pos0\t3'-telomere pos1\tfixed length (bp)\n";
	my $orilen = 0;
	my $modlen = 0;
	
	if($q =~ /pipe/i){
		if($rfile ne 'null' && -e $rfile){
			system("rm $rfile");
		}
		if(-e $sfile){
			system("rm $sfile");
		}
	}
	
	unless(-e $sfile){
		print "! reading [$file] ...\n";
		open(my $fh, "<", $file) or die;
		my $hash = {};
		my @IDs;
		my $ID;
		my $seq;
		my $cnt = 0;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if($line =~ />/){
				unless($cnt == 0){
					$seq =~ tr/acgtn/ACGTN/;
					$hash->{$ID}{seq} = $seq;
					$hash->{$ID}{len} = length($seq);
					push(@IDs, $ID);
				}
				
				$cnt++;
				$ID = $line;
				$ID =~ s/\>//;
				$seq = "";
			}
			else{
				$line =~ s/\.//;
				if($line){
					$seq .= $line;
				}
			}
		}
		close $fh;
		
		if($seq){
			$seq =~ tr/acgtn/ACGTN/;
			$hash->{$ID}{seq} = $seq;
			$hash->{$ID}{len} = length($seq);
			push(@IDs, $ID);
		}
		print "! [$cnt] entries\n";
		
		if($rfile ne 'null'){
			print "! search and fix telomeric sequences...\n";
		}
		else{
			print "! search for telomeric sequences... (not fix)\n";
		}
		my $numID = @IDs;
		my $d = int($numID / $core) + 1;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core;
			my $p1 = ($i + 1) * $core;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($IDs[$j]){
					my $thr = threads->new(\&Remove_telomeric, $IDs[$j], $hash->{$IDs[$j]}{seq}, $hash->{$IDs[$j]}{len}, $telomereseq, $region_edge, $thblockspan, $th_telolen, $j, $q);
					push(@{$thrs}, $thr);
				}
			}
			if(@{$thrs}){
				foreach my $thr (@{$thrs}){
					my $rh = $thr->join();
					$nfasta .= $rh->{nfasta};
					$rstat .= $rh->{rec};
					$orilen += $rh->{orilen};
					$modlen += $rh->{modlen};
				}
			}
		}
		
		if($rfile ne 'null'){
			print "! sum length | $orilen -> $modlen bp\n";
			SAVE($rfile, $nfasta);
		}
		SAVE($sfile, $rstat);
	}
	else{
		print "\n! [$sfile] and/or [$rfile] already exists.\n";
		print "! skipping...";
	}
}

if($q !~ /pipe/i){
	print "\n! End of script.\n";
}


################################################################################
#-------------------------------------------------------------------------------
sub Remove_telomeric{
my ($sid, $seq, $len, $telomereseq, $region_edge, $thblockspan, $th_telolen, $j, $q) = @_;

my $AoP = [];
for(my $m = 10; $m > 5; $m--){
	my $tlmfw = "";
	for(my $i = 0; $i < $m; $i++){
		$tlmfw .= $telomereseq;
	}
	
	my $tlmrv = $tlmfw;
	$tlmrv =~ tr/acgt/ACGT/;
	$tlmrv =~ tr/ACGT/TGCA/;
	$tlmrv = reverse($tlmrv);
	
	my $tlmlen = length($tlmfw);
	
	my $nfasta = "";
	my $pos = 0;
	while (($pos = index($seq, $tlmfw, $pos)) != -1) {
		my @tmp;
		push(@tmp, $pos);
		push(@tmp, ($pos + length($tlmfw)) );
		push(@{$AoP}, \@tmp);
		$pos += length($tlmfw);
	}
	
	$pos = 0;
	while (($pos = index($seq, $tlmrv, $pos)) != -1) {
		my @tmp;
		push(@tmp, $pos);
		push(@tmp, ($pos + length($tlmrv)) );
		push(@{$AoP}, \@tmp);
		$pos += length($tlmrv);
	}
}

@{$AoP} = sort {$a->[0] <=> $b->[0]} @{$AoP};
my $num_AoP = @{$AoP};

if($q !~ /pipe/){
	print "! [$sid] | [$num_AoP] possible telomeric positions\n";
}

my @pos5;
my @pos3;
my $edgetelom5 = "false";
my $edgetelom3 = "false";
foreach my $hit (@{$AoP}){
	if($hit->[0] < $region_edge){
		$edgetelom5 = "true";
		push(@pos5, $hit->[0]);
		push(@pos5, $hit->[1]);
	}
	elsif($hit->[0] > ($len - $region_edge) ){
		$edgetelom3 = "true";
		push(@pos3, $hit->[0]);
		push(@pos3, $hit->[1]);
	}
}

my $n5 = 0;
my $p5start = 0;
my $p5end = 0;
my $n3 = 0;
my $p3start = $len;
my $p3end = $len;
my $nfasta = "";

if($edgetelom5 eq 'true'){
	@pos5 = sort {$a <=> $b} @pos5;
	my $np = @pos5;
	my $prev0 = $pos5[0];
	
	my $BLP = [];
	for(my $i = 0; $i < $np; $i++){
		my $j = $i + 1;
		if(defined $pos5[$j]){
			my $dist = abs($pos5[$j] - $pos5[$i]);
			
			if($dist > $thblockspan){
				if($pos5[$i] - $prev0 > $th_telolen){
					my @tmp;
					push(@tmp, $prev0);
					push(@tmp, $pos5[$i]);
					push(@tmp, $dist);
					push(@{$BLP}, \@tmp);
				}
				$prev0 = $pos5[$j];
			}
		}
		else{
			my $dist = abs($prev0 - $pos5[$i]);
			
			if($pos5[$i] - $prev0 > $th_telolen){
				my @tmp;
				push(@tmp, $prev0);
				push(@tmp, $pos5[$i]);
				push(@tmp, $dist);
				push(@{$BLP}, \@tmp);
			}
		}
	}
	
	my $num_BLP = @{$BLP};
	if($num_BLP == 1){
		if($q !~ /pipe/){
			print " - [$num_BLP] telomeric blocks at 5'-end -> [$BLP->[0][0]] - [$BLP->[0][1]] ($BLP->[0][2] bp)\n";
		}
		if(defined $BLP->[0][0]){
			$p5start = $BLP->[0][0];
		}
		if(defined $BLP->[0][1]){
			$p5end = $BLP->[0][1];
		}
	}
	else{
		if($q !~ /pipe/){
			print " - [$num_BLP] telomeric blocks at 5'-end\n";
			foreach my $blp (@{$BLP}){
				print "  -> [$blp->[0]] - [$blp->[1]] ($blp->[1] bp)\n";
			}
		}
		if(defined $BLP->[0][0]){
			$p5start = $BLP->[0][0];
		}
		if(defined $BLP->[$num_BLP - 1][1]){
			$p5end = $BLP->[$num_BLP - 1][1];
		}
	}
}
if($edgetelom3 eq 'true'){
	@pos3 = sort {$b <=> $a} @pos3;
	my $np = @pos3;
	my $prev0 = $pos3[0];
	
	my $BLP = [];
	for(my $i = 0; $i < $np; $i++){
		my $j = $i + 1;
		if(defined $pos3[$j]){
			my $dist = abs($pos3[$j] - $pos3[$i]);
			
			if($dist > $thblockspan){
				if($prev0 - $pos3[$i] > $th_telolen){
					my @tmp;
					push(@tmp, $pos3[$i]);
					push(@tmp, $prev0);
					push(@tmp, $dist);
					push(@{$BLP}, \@tmp);
				}
				$prev0 = $pos3[$j];
			}
		}
		else{
			my $dist = abs($prev0 - $pos3[$i]);
			
			if($prev0 - $pos3[$i] > $th_telolen){
				my @tmp;
				push(@tmp, $pos3[$i]);
				push(@tmp, $prev0);
				push(@tmp, $dist);
				push(@{$BLP}, \@tmp);
			}
		}
	}
	
	my $num_BLP = @{$BLP};
	if($num_BLP == 1){
		if($q !~ /pipe/){
			print " - [$num_BLP] telomeric blocks at 3'-end -> [$BLP->[0][0]] - [$BLP->[0][1]] ($BLP->[0][2] bp)\n";
		}
		if(defined $BLP->[0][0]){
			$p3start = $BLP->[0][0];
		}
		if(defined $BLP->[0][1]){
			$p3end = $BLP->[0][1];
		}
	}
	else{
		if($q !~ /pipe/){
			print " - [$num_BLP] telomeric blocks at 3'-end\n";
			foreach my $blp (@{$BLP}){
				print "  -> [$blp->[0]] - [$blp->[1]] ($blp->[1] bp)\n";
			}
		}
		if(defined $BLP->[0][0]){
			$p3start = $BLP->[0][0];
		}
		if(defined $BLP->[$num_BLP - 1][1]){
			$p3end = $BLP->[$num_BLP - 1][1];
		}
	}
}

my $rec = "";
my $modlen = $len;
if($edgetelom5 eq 'true' && $edgetelom3 eq 'true'){
	if($p5start < 100){
		$p5start = 0;
	}
	if( ($len - $p3end) < 100){
		$p3end = $len - 1;
	}
	$modlen = $p3end - $p5start + 1;
	my $bp5start = $p5start + 1;
	my $bp5end = $p5end + 1;
	my $bp3start = $p3start + 1;
	my $bp3end = $p3end + 1;
	$rec = $sid."\t".$len."\t".$bp5start."\t".$bp5end."\t".$bp3start."\t".$bp3end."\t".$modlen."\n";
	$nfasta .= ">".$sid."_fixTelom\n".substr($seq, $p5start, $modlen)."\n";
	if($len != $modlen){
		print " - [$sid] | $len -> $modlen bp\n";
	}
}
elsif($edgetelom5 eq 'true'){
	if($p5start < 100){
		$p5start = 0;
	}
	$modlen = $len - $p5start;
	my $bp5start = $p5start + 1;
	my $bp5end = $p5end + 1;
	$rec = $sid."\t".$len."\t".$bp5start."\t".$bp5end."\t-\t-\t".$modlen."\n";
	$nfasta .= ">".$sid."_fixTelom\n".substr($seq, $p5start, $modlen)."\n";
	if($len != $modlen){
		print " - [$sid] | $len -> $modlen bp\n";
	}
}
elsif($edgetelom3 eq 'true'){
	if( ($len - $p3end) < 100){
		$p3end = $len - 1;
	}
	$modlen = $p3end + 1;
	my $bp3start = $p3start + 1;
	my $bp3end = $p3end + 1;
	$rec = $sid."\t".$len."\t"."-\t-\t".$bp3start."\t".$bp3end."\t".$modlen."\n";
	$nfasta .= ">".$sid."_fixTelom\n".substr($seq, 0, $modlen)."\n";
	if($len != $modlen){
		print " - [$sid] | $len -> $modlen bp\n";
	}
}
else{
	$nfasta .= ">".$sid."\n".$seq."\n";
	$rec = $sid."\t".$len."\t"."-\t-\t-\t-\t-\n";
#	print " - [$sid] | $len -> $modlen bp\n";
}

my $rh = {};
$rh->{nfasta} = $nfasta;
$rh->{rec} = $rec;
$rh->{rec} = $rec;
$rh->{orilen} = $len;
$rh->{modlen} = $modlen;

return $rh;
}


#---------------------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	print "! output [$file]\n";
}

}


#----------------------------------------------------------
sub File_select{
my $keyword = shift;
my $str = shift;

my @files2;
my $q1;

unless($keyword){
	print "\nEnter keyword for file search: ";
	$keyword = <STDIN>;
	$keyword =~ s/\n//;
	$keyword =~ s/\r//;
}

my @files = glob("*");

foreach my $file (@files){
	if($file =~ /$keyword/){
		unless($file =~ /\.fai/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.fasta\.n../ || $file =~ /\.fasta\.p../ || $file =~ /\.ffa\.n../ || $file =~ /_BLK/){
			push(@files2, $file);
		}
	}
}

print "\n---------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "---------------------------------------------------------------------\n";

unless($q1){
	print "Select $str: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}

if($files2[$q1] && -e $files2[$q1]){
	print "[$files2[$q1]]\n";
}

return $files2[$q1];
}


