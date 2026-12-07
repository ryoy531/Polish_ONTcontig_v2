#!/usr/bin/perl -w
use strict;
use warnings;
use Cwd;
use FindBin;
use lib "$FindBin::Bin";
use Personal_settings;
use File::HomeDir;
use Sys::Hostname;

my $wdir = shift;
my $lowdp_th = shift;
my $sid = shift;
my $bam = shift;
my $rbam = shift;
my $each_candr = shift;
my $seqlen = shift;
my $s1s2_th = shift;

my $HOME = File::HomeDir->my_home;
my $host = hostname();
my $wpath = getcwd();
my $user = getpwuid($>);

#---------------------------------------------------------//
print "\n! checking PATH of required programs...\n";
my $hbinpath = {};
$hbinpath = Personal_settings::Search_local_app($hbinpath, "", "samtools", $wpath, $host, $HOME, $user);

if($hbinpath->{err}){
	print "! abort script due to missing program(s) or version inconsistency...\n";
	goto END;
}
print "! All programs found (looks good)\n";

#---------------------------------------------------------//
my $softclip_th = "null";
my $readlen_th = 0;
my $each_core = 8;
my $bin_samtools = $hbinpath->{samtools};

my $err = 0;
if(! $wdir || ! -e $wdir){
	print "! missing wdir...\n";
	$err++;
}
if(! $lowdp_th || ! $sid || ! $seqlen){
	print "! missing lowdp_th or sid or seqlen...\n";
	$err++;
}
if(! $bam || ! -e $bam){
	print "! missing bam...\n";
	$err++;
}
if(! $rbam || ! $each_candr){
	print "! missing rbam or each_candr...\n";
	$err++;
}

if(! defined $s1s2_th){
	print "! missing s1/s2 threshold, will not consider it...\n";
	$s1s2_th = "-";
}
if($err > 0){
	print "\n! usage : BAMpurge_MQ.pl [bam] [MQ]\n\n";
	exit(0);
}

my $tester = $lowdp_th;
$tester =~ s/\.//;
if($tester && $tester =~ /\d/ && $tester !~ /\D/){
	$lowdp_th = int($lowdp_th);
}

chdir $wdir;

my @D = split(/\//, $rbam);
my $nD = @D;

$rbam = $D[$nD - 1];
my $rsam = $rbam;
$rsam =~ s/\.bam/\.sam/;
my $sample = $rbam;
$sample =~ s/\.bam//;

my $LDPR = Find_lowDPregion($bam, $lowdp_th, 500 * 1000, $each_candr, $sid, $seqlen, $s1s2_th);

system("$bin_samtools view -H ../$bam > $rsam");
my $cnt_total = 0;
my $cnt_multi = 0;

foreach my $cand (@{$LDPR}){
	my @R = split(/\t/, $cand);
	my $offset = 200 * 1000;
	$R[0] -= $offset;
	if($R[0] < 1){
		$R[0] = 1;
	}
	$R[1] += $offset;
	if($R[1] > $seqlen){
		$R[1] = $seqlen;
	}
	my $region = $sid.":".$R[0]."-".$R[1];
	
	open(my $fh, "$bin_samtools view ../$bam $region |") or die;
	my $cnt = 0;
	my $seg = 100;
	my $add = $seg;
	my $seqlen = 0;
	my $r = "";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		my @A = split(/\t/, $line);
		my $nA = @A;
		if($nA < 10){
			$r .= $line."\n";
			next;
		}
		elsif($A[1] eq '4'){
			next;
		}
		
		if($A[1] eq '0' || $A[1] eq '16'){
			my $cigar = $A[5];
			my $readlen = length($A[9]);
			my $aligned = 0;
			while ($cigar =~ /(\d+)([MIDNSHP=X])/g) {
				my ($n, $op) = ($1, $2);
				if ($op eq 'M' or $op eq '=' or $op eq 'X') {
					$aligned += $n;
				}
			}
			my $ratio = $aligned / $readlen;
			
			$cigar = $A[5]."0";
			$cigar =~ s/[a-z]/X/gi;
			my @C = split(/X/, $cigar);
			my $n = @C;
			my $soft_clip_5 = $C[0];
			my $soft_clip_3 = $C[$n - 2];
			
			my $lcg = length($A[5]);
			my $l5 = length($soft_clip_5);
			my $c5 = substr($A[5], $l5, 1);
			my $c3 = substr($A[5], $lcg - 1, 1);
			
			unless($c5 =~ /s/i){
				$soft_clip_5 = 0;
			}
			unless($c3 =~ /s/i){
				$soft_clip_3 = 0;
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
					$cnt_multi++;
					next;
				}
			}
			
			my $judge0 = "false";
			if($softclip_th ne 'null'){
				if($soft_clip_5 < $softclip_th && $soft_clip_3 < $softclip_th && $readlen >= $readlen_th){
					$judge0 = "true";
				}
			}
			else{
				if($readlen >= $readlen_th){
					$judge0 = "true";
				}
			}
			
			if($judge0 eq 'false'){
				next;
			}
			
			$r .= $line."\n";
			$cnt++;
			
			if($cnt == $seg){
				open(my $rfh, ">>", $rsam);
				print $rfh $r;
				close $rfh;
				
				$seg += $add;
				$r = "";
			}
		}
	}
	close $fh;
	
	if($r){
		open(my $rfh, ">>", $rsam);
		print $rfh $r;
		close $rfh;
	}
	
	$cnt_total += $cnt;
}

if($s1s2_th ne 'n'){
	print "! total [$cnt_total] lines, removed [$cnt_multi] (s1 < s2)\n";
}
else{
	print "! total [$cnt_total] lines\n";
}

if($cnt_total > 0){
	unless(-e $rbam){
		system("$bin_samtools view -bS $sample.sam > $sample.bam -@ $each_core");
		system("$bin_samtools sort -T $sample -@ $each_core -o $sample.bam $sample.bam >> sam2bam.$sample.log 2>&1");
		system("$bin_samtools index $sample.bam");
	}
	if(-e $rbam && -e $rsam){
		system("rm $rsam");
	}
}
else{
	print "! no alignmen in bam\n";
}

###########################################################
#----------------------------------------------------------
sub Find_lowDPregion{
my $bam = shift;
my $lowdp_th = shift;
my $break_th = shift;
my $each_candr = shift;
my $sid = shift;
my $seqlen = shift;
my $s1s2_th = shift;

my @Large;
if(-e "../$each_candr"){
	open(my $fh, "<", "../$each_candr") or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		push(@Large, $line);
	}
	close $fh;
}

print "! searching for low DP region...\n";
my @Cpos;
my $r = "";
my $hdepth = {};
foreach my $region (@Large){
	my @A = split(/\t/, $region);
	my $region_str = $sid.":".$A[0]."-".$A[1];
	
	open(my $fh, "samtools view ../$bam $region_str |") or die;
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
			$hdepth->{$i} += 1;
		}
	}
	close $fh;
	
	my $pos0;
	my $pos1;
	for(my $p = $A[0]; $p <= $A[1]; $p++){
		if($hdepth->{$p} && $hdepth->{$p} < $lowdp_th){
			if(! $pos0){
				$pos0 = $p;
				$pos1 = $p;
			}
			else{
				if($p - $pos1 > $break_th){
					push(@Cpos, "$pos0\t$pos1");
					print " - logDP region : [$pos0 - $pos1]\n";
					$r .= "$pos0\t$pos1\n";
					$pos0 = $p;
					$pos1 = $p;
				}
				else{
					$pos1 = $p;
				}
			}
		}
	}
	
	if(defined $pos0 && defined $pos1){
		push(@Cpos, "$pos0\t$pos1");
		print " - logDP region : [$pos0 - $pos1]\n";
		$r .= "$pos0\t$pos1\n";
	}
}

if($r){
	open(my $rfh, ">", "../$each_candr");
	print $rfh $r;
	close $rfh;
}

\@Cpos;
}

