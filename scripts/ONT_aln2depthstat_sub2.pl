#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use Getopt::Long;
use Sys::Hostname;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "ONT_aln2depthstat_sub2.pl, version 1.02\n";
$version .= "last update: [2025\/10\/31]\n";

#print "$version";

#-------------------------------------------------------------------------------

my $bam = shift;
my $sid = shift;
my $rdir = shift;
my $rfqgz = shift;
my $seqlen = shift;
my $rf0 = shift;
my $rf1 = shift;
my $rf2 = shift;
my $rf3 = shift;
my $j = shift;
my $winsize = shift;
my $mqth = shift;
my $s1s2_th = shift;
my $default_exceptional_endlen = shift;

my $telomere_stats = "telomere_stats.tsv";

my $err = 0;
if(! $bam || ! -e $bam){
	print "! missing sam...\n";
	$err++;
}
if(! $sid){
	print "! missing sid...\n";
	$err++;
}
if(! $rdir){
	print "! missing rdir...\n";
	$err++;
}
if(! $rfqgz){
	print "! missing rfqgz...\n";
	$err++;
}
if(! $seqlen){
	print "! missing seqlen...\n";
	$err++;
}
if(! $rf0){
	print "! missing rf0...\n";
	$err++;
}
if(! $rf1){
	print "! missing rf1...\n";
	$err++;
}
if(! $rf2){
	print "! missing rf2...\n";
	$err++;
}
if(! defined $j){
	print "! missing j...\n";
	$err++;
}
if(! $winsize){
	print "! missing winsize...\n";
	$err++;
}

if($err > 0){
	goto END;
}

if(! $mqth){
	$mqth = "-";
}
if(! defined $s1s2_th){
	$s1s2_th = "n";
}
if(! $default_exceptional_endlen){
	$default_exceptional_endlen = 20000;
}

my $rs = "seqID\ttpos0\ttpos1\tcpos0\tcpos1\tseqlen\tsumdepth\twith_depth\twithout_depth\tmeandepth\tcovdp\twodp\n";
my $kbstat = "seqID\ttpos0\ttpos1\tcpos0\tcpos1\tspan0\tspan1\tsum_depth\n";
my $dstat = "seqID\ttpos0\ttpos1\tcpos0\tcpos1\tspan_pos0\tspan_pos1\tnum\tsum_depth\taverage_depth\tmax_depth\tmin_depth\n";
my $wdstat = $dstat;
my $nsave = 0;
my $unitMb = 1000 * 1000;		#Mb
my $npart = int($seqlen / $unitMb) + 1;
my $overlap = 25 * 1000;

print " - thread [$j] : mq=[$mqth] reading bam for [$sid] [$seqlen] bp...\n";

for(my $p = 0; $p < $npart; $p++){
	my $cpos0 = $unitMb * $p;
	my $cpos1 = $unitMb * ($p + 1);
	if($cpos0 < 1){
		$cpos0 = 1;
	}
	if($cpos1 > $seqlen){
		$cpos1 = $seqlen;
	}
	
	my $tpos0 = $cpos0 - int($winsize / 2);
	my $tpos1 = $cpos1 + int($winsize / 2);
	if($tpos0 < 1){
		$tpos0 = 1;
	}
	if($tpos1 > $seqlen){
		$tpos1 = $seqlen;
	}
	my $region_str = $sid.":".$tpos0."-".$tpos1;
	
	my $hash = {};
	my $hspan = {};
	my $halnend = {};
	my $hfq = {};
	my $hnr = {};
	my $sumdepth = 0;
	my $cnt_rmmulti = 0;
	my $cnt_rmdup = 0;

	if(-e $rfqgz){
		system("rm $rfqgz");
	}

	if(-e $bam){
		open(my $fh, "samtools view $bam $region_str |") or die;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line){
				next;
			}
			my @A = split(/\t/, $line);
			my $nA = @A;
			if($nA < 10){
				next;
			}
			elsif($A[5] eq '*'){
				next;
			}
			elsif($A[2] ne $sid){
				next;
			}
			
			my ($rid, $pos0, $cigar) = ($A[0], $A[3], $A[5]);
			if($pos0 > $tpos1){
				next;
			}
			
			if($s1s2_th ne 'n'){
				my $s1val = 0;
				my $s2val = 0;
				for(my $t = $nA; $t > 12; $t--){
					if($A[$t] && $A[$t] =~ /s1:i:\d{1,10}/){
						$s1val = $A[$t];
						$s1val =~ s/s1//;
						$s1val =~ s/\D//g;
					}
					elsif($A[$t] && $A[$t] =~ /s2:i:\d{1,10}/){
						$s2val = $A[$t];
						$s2val =~ s/s2//;
						$s2val =~ s/\D//g;
					}
					if($s1val && $s2val){
						last;
					}
				}
				if(! $s1val){
					next;
				}
				elsif($s1val - $s2val < $s1s2_th){
					$cnt_rmmulti++;
					next;
				}
			}
			
	#		my $pos1 = $A[3] + length($A[9]);		# not work
			my $pos1 = $A[3];
			while ($cigar =~ /(\d+)([MIDNSHP=X])/g) {
				my ($len, $op) = ($1, $2);
				if ($op =~ /[MDN=X]/) {
					$pos1 += $len;
				}
			}
			
	#		if($hnr->{$pos0}{$pos1}){		# skip counting dup reads
	#			$cnt_rmdup++;
	#			next;
	#		}
	#		$hnr->{$pos0}{$pos1} = 1;
			
			for(my $i = $pos0; $i <= $pos1; $i++){
				$hash->{$i} += 1;
				$halnend->{$i}{start} .= $pos0."\n";
				$halnend->{$i}{end} .= $pos1."\n";
				my $kbr = int($i / $winsize);
				
				if($cpos0 <= $i && $i <= $cpos1){
					$hspan->{$kbr}{n} += 1;
					$sumdepth++;
				}
			}
		}
		close $fh;
	}

	my $dpos0 = 0;
	my $dpos1 = 0;
	my $spandp = 0;
	my $spann = 0;
	my $maxdp = 0;
	my $mindp = 10000000000000;
	my $withdepth = 0;
	my $nodepth = 0;

	my $wpos0 = 0;
	my $wpos1 = 0;
	my $wspandp = 0;
	my $wspann = 0;
	my $th_endpos = 100;
	my $th_span_across = 0.1;

	my $htelom = Read_telomstat($telomere_stats);
	my $exceptional_5end = $default_exceptional_endlen;
	my $exceptional_3end = $default_exceptional_endlen;

	if($htelom->{$sid}){
		if($htelom->{$sid}{telom5pos0} =~ /\d/ && $htelom->{$sid}{telom5pos1} =~ /\d/ && $htelom->{$sid}{telom5pos0} !~ /\D/ && $htelom->{$sid}{telom5pos1} !~ /\D/ ){
			$exceptional_5end = abs($htelom->{$sid}{telom5pos0} - $htelom->{$sid}{telom5pos1}) + int($default_exceptional_endlen / 2);
		}
		if($htelom->{$sid}{telom3pos0} =~ /\d/ && $htelom->{$sid}{telom3pos1} =~ /\d/ && $htelom->{$sid}{telom3pos0} !~ /\D/ && $htelom->{$sid}{telom3pos1} !~ /\D/ ){
			$exceptional_3end = abs($htelom->{$sid}{telom3pos0} - $htelom->{$sid}{telom3pos1}) + int($default_exceptional_endlen / 2);
		}
	}
	
	my $seqlen_sub = $cpos1 - $cpos0 + 1;
	if($cpos0 < $exceptional_5end){
		$seqlen_sub -= $exceptional_5end;
	}
	elsif($cpos1 > ($seqlen - $exceptional_3end) ){
		$seqlen_sub -= $exceptional_3end;
	}
	
	for(my $i = $tpos0; $i <= $tpos1; $i++){
		if(defined $hash->{$i}){
			my @Alnp0 = split(/\n/, $halnend->{$i}{start});
			my @Alnp1 = split(/\n/, $halnend->{$i}{end});
			my $num_alnread = @Alnp0;
			my $nread_across = 0;
			
			# spanning-across reads
			#
			#                           |< $i >|
			#    ============================================================ reference seq
			#                |-------------------------->|						# spanning-across (count)
			#                    |<---------------------------|					# spanning-across (count)
			#                  |--------------------------->|					# spanning-across (count)
			#                            |------------------------->|			# not across
			#                             |<------------------|					# not across
			#          |------------------>|									# not across
			
			for(my $j = 0; $j < $num_alnread; $j++){
				my $d2end0 = abs($Alnp0[$j] - $i);
				my $d2end1 = abs($Alnp1[$j] - $i);
				if($d2end0 < $d2end1){
					if($d2end0 > $th_endpos){
						$nread_across++;
					}
				}
				elsif($d2end0 > $d2end1){
					if($d2end1 > $th_endpos){
						$nread_across++;
					}
				}
			}
			my $ratio_span_across = $nread_across / $num_alnread;
	#		if($i >= 10000 && $ratio_span_across < $th_span_across){
	#			print " - $i | $hash->{$i} | $ratio_span_across = $nread_across / $num_alnread\n";
	#			sleep(1);
	#		}
			
			if($i <= $exceptional_5end || ($seqlen - $i) <= $exceptional_3end || $ratio_span_across > $th_span_across){		# $i < 10000 || ($seqlen - $i) < 10000 : not consider spanning-across reads at seq end
				if($wspann > 0){
					my $wspanavr = $wspandp / $wspann;
					$wdstat .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$wpos0."\t".$wpos1."\t".$wspann."\t".$wspandp."\t".$wspanavr."\t-\t-\n";
				}
				$wpos0 = 0;
				$wpos1 = 0;
				$wspandp = 0;
				$wspann = 0;
				
				if(! $dpos0){
					$dpos0 = $i;
				}
				$dpos1 = $i;
				
				if($cpos0 <= $i && $i <= $cpos1){
					$spandp += $hash->{$i};
					$spann++;
					$withdepth++;
				}
				
				if($exceptional_5end <= $i && $i <= ($seqlen - $exceptional_3end) ){
					if($maxdp < $hash->{$i}){
						$maxdp = $hash->{$i};
					}
					if($mindp > $hash->{$i}){
						$mindp = $hash->{$i};
					}
				}
			}
			else{
				if($spann > 0){
					my $spanavr = $spandp / $spann;
					$dstat .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$dpos0."\t".$dpos1."\t".$spann."\t".$spandp."\t".$spanavr."\t".$maxdp."\t".$mindp."\n";
				}
				
				$dpos0 = 0;
				$dpos1 = 0;
				$spandp = 0;
				$spann = 0;
				$maxdp = 0;
				$mindp = 10000000000000;
				
				if(! $wpos0){
					$wpos0 = $i;
				}
				$wpos1 = $i;
				
				if($cpos0 <= $i && $i <= $cpos1){
					$nodepth++;
					$wspann++;
				}
			}
		}
		else{
			if($spann > 0){
				my $spanavr = $spandp / $spann;
				$dstat .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$dpos0."\t".$dpos1."\t".$spann."\t".$spandp."\t".$spanavr."\t".$maxdp."\t".$mindp."\n";
			}
			
			$dpos0 = 0;
			$dpos1 = 0;
			$spandp = 0;
			$spann = 0;
			$maxdp = 0;
			$mindp = 10000000000000;
			
			if(! $wpos0){
				$wpos0 = $i;
			}
			$wpos1 = $i;
			
			if($cpos0 <= $i && $i <= $cpos1){
				$nodepth++;
				$wspann++;
			}
		}
	}
	if($spann > 0){
		my $spanavr = $spandp / $spann;
		$dstat .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$dpos0."\t".$dpos1."\t".$spann."\t".$spandp."\t".$spanavr."\t".$maxdp."\t".$mindp."\n";
	}
	if($wspann > 0){
		my $wspanavr = $wspandp / $wspann;
		$wdstat .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$wpos0."\t".$wpos1."\t".$wspann."\t".$wspandp."\t".$wspanavr."\t-\t-\n";
	}

	my $total_kbr = int($seqlen / $winsize);
	for(my $i = 0; $i <= $total_kbr; $i++){
		my $kbpos0 = $i * $winsize;
		my $kbpos1 = ($i + 1) * $winsize;
		
		if($kbpos0 < $cpos0 && $kbpos1 < $cpos1){
			next;
		}
		elsif($kbpos0 > $cpos0 && $kbpos1 > $cpos1){
			last;
		}
		
		if($hspan->{$i}{n}){
			$kbstat .=$sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$kbpos0."\t".$kbpos1."\t".$hspan->{$i}{n}."\n";
		}
		else{
			$kbstat .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$kbpos0."\t".$kbpos1."\t0\n";
		}
	}

	my $meandepth = 0;
	my $covdp = 0;
	my $wodp = 0;
	if($seqlen_sub){
		$meandepth = sprintf("%.2f", $sumdepth / $seqlen_sub);
		$covdp = sprintf("%.1f", $withdepth / $seqlen_sub * 100);
		$wodp = sprintf("%.1f", $nodepth / $seqlen_sub * 100);
	}
	my $cpos0d = int($cpos0 / 1000000);
	my $cpos1d = int($cpos1 / 1000000);
	my $disp_span = $cpos0d."-".$cpos1d." Mb";
	
	if($covdp > 100){
		$covdp = 100;
	}
	if($cpos1 < 1000000){
		$cpos0d = int($cpos0 / 1000);
		$cpos1d = int($cpos1 / 1000);
		$disp_span = $cpos0d."-".$cpos1d." kb";
	}
	
#	if($s1s2_th ne 'n'){
#		print " - thread [$j] : mq=[$mqth] $sid $disp_span | [$covdp \%] covered, removed [$cnt_rmdup] dups & [$cnt_rmmulti] multimaps...\n";
#	}
#	else{
#		print " - thread [$j] : mq=[$mqth] $sid $disp_span | [$covdp \%] covered, removed [$cnt_rmdup] dups...\n";
#	}
	if($covdp > 0){
		if($s1s2_th ne 'n'){
			print " - thread [$j] : mq=[$mqth] $sid $disp_span | [$covdp \%] covered, [$cnt_rmmulti] multimaps...\n";
		}
		else{
			print " - thread [$j] : mq=[$mqth] $sid $disp_span | [$covdp \%] covered...\n";
		}
	}
	$rs .= $sid."\t".$tpos0."\t".$tpos1."\t".$cpos0."\t".$cpos1."\t".$seqlen_sub."\t".$sumdepth."\t".$withdepth."\t".$nodepth."\t".$meandepth."\t".$covdp."\t".$wodp."\n";
	
	if($nsave == 0){
		if($dstat){
			open(my $rfh, ">", $rf0);
			print $rfh $dstat;
			close $rfh;
		}
		if($wdstat){
			open(my $rfh, ">", $rf1);
			print $rfh $wdstat;
			close $rfh;
		}
		if($kbstat){
			open(my $rfh, ">", $rf2);
			print $rfh $kbstat;
			close $rfh;
		}
		if($rs){
			open(my $rfh, ">", $rf3);
			print $rfh $rs;
			close $rfh;
		}
	}
	else{
		if($dstat){
			open(my $rfh, ">>", $rf0);
			print $rfh $dstat;
			close $rfh;
		}
		if($wdstat){
			open(my $rfh, ">>", $rf1);
			print $rfh $wdstat;
			close $rfh;
		}
		if($kbstat){
			open(my $rfh, ">>", $rf2);
			print $rfh $kbstat;
			close $rfh;
		}
		if($rs){
			open(my $rfh, ">>", $rf3);
			print $rfh $rs;
			close $rfh;
		}
	}
	
	$nsave++;
	$dstat = "";
	$wdstat = "";
	$kbstat = "";
	$rs = "";
}

END:{
	my $end = 1;
}


###########################################################
#----------------------------------------------------------
sub Read_telomstat{
my $file = shift;

my $hash = {};
if(-e $file){
	my $fh;
	if($file =~ /\.gz/){
		open($fh, "gzip -dc $file |") or die;
	}
	else{
		open($fh, "<", $file) or die;
	}
	
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /-telomere/){
			next;
		}
		
		# seqID   original length (bp)    5'-telomere pos0        5'-telomere pos1        3'-telomere pos0        3'-telomere pos1        fixed length (bp)
		my @A = split(/\t/, $line);
		$hash->{$A[0]}{seqlen} = $A[1];
		$hash->{$A[0]}{telom5pos0} = $A[2];
		$hash->{$A[0]}{telom5pos1} = $A[3];
		$hash->{$A[0]}{telom3pos0} = $A[4];
		$hash->{$A[0]}{telom3pos1} = $A[5];
	}
	close $fh;
}

return $hash;
}



