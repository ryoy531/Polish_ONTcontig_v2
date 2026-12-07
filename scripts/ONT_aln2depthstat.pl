#!/usr/bin/perl -w
use strict;
use warnings;
use threads;
use Cwd;
use FindBin;
use Getopt::Long;
use lib "$FindBin::Bin";
use Personal_settings;
use File::HomeDir;
use Sys::Hostname;

#-------------------------------------------------------------------------------
my $version = "\n";
$version .= "ONT_aln2depthstat.pl, version 1.02\n";
$version .= "last update: [2025\/10\/31]\n";

print "$version";

#-------------------------------------------------------------------------------

my $dbfasta = shift;
my $fastq = shift;
my $alnmode = shift;
my $mapq_th = shift;
my $mapqsam =  shift;
my $s1s2_th = shift;
my $redostat = shift;
my $stop_after_bam = shift;
my $try_medaka_cns = shift;
my $target_allctg = shift;
my $rdir = shift;
my $core = shift;
my $q = shift;
my $nohup = shift;
my $eaddr = shift;
my $out = shift;
my $timestamp = shift;

my $winsize = 100 * 1000;			# 100kb
my $thmargin = int($winsize / 2);
my $softclip_th = "null";
my $readlen_th = 5000;
my $thfold = 5;
my $e2eth = 0.99;
my $default_exceptional_endlen = 20000;

$mapq_th = 1;						# initial threshold

#directory setting--------------------------------------------------------------//
my $script_path = $FindBin::Bin;
my $status;
my $HOME = File::HomeDir->my_home;
my $xp_wrapper = 0;
my $host = hostname();
my $wpath = getcwd();
my $user = getpwuid($>);

#---------------------------------------------------------//
print "\n";
my $hbin = {};
$hbin->{Medaka_Lnx}[0] = "Medaka_Lnx.pl";
$hbin->{ONT_aln2depthstat}[0] = "ONT_aln2depthstat.pl";
$hbin->{ONT_aln2depthstat_bampurge}[0] = "ONT_aln2depthstat_bampurge.pl";
$hbin->{ONT_aln2depthstat_sub2}[0] = "ONT_aln2depthstat_sub2.pl";
$hbin->{ONT_aln2depthstat_sub3}[0] = "ONT_aln2depthstat_sub3.pl";
$hbin->{Medaka_Lnx}[0] = "Medaka_Lnx.pl";
$hbin->{fasta_fixTelomere}[0] = "fasta_fixTelomere.pl";

my $hbinpath = Personal_settings::Search_app2($hbin, $script_path, $HOME, 0, $user);
if($hbinpath->{err}){
	print "! abort script due to missing program(s) or version inconsistency...\n";
	goto END;
}
else{
	$hbinpath = Personal_settings::Search_local_app($hbinpath, "", "minimap2", $wpath, $host, $HOME, $user);
	$hbinpath = Personal_settings::Search_local_app($hbinpath, "", "samtools", $wpath, $host, $HOME, $user);
	$hbinpath = Personal_settings::Search_local_app($hbinpath, "", "bcftools", $wpath, $host, $HOME, $user);
	$hbinpath = Personal_settings::Search_local_app($hbinpath, "", "bgzip", $wpath, $host, $HOME, $user);
	$hbinpath = Personal_settings::Search_local_app($hbinpath, "", "medaka", $wpath, $host, $HOME, $user);
	
	if($hbinpath->{err}){
		print "! abort script due to missing program(s) or version inconsistency...\n";
		goto END;
	}
	print "! All programs found (looks good)\n";
}

#---------------------------------------------------------//
my $src_fixtelom = $hbinpath->{fasta_fixTelomere};
my $src_statdepth2 = $hbinpath->{ONT_aln2depthstat_sub2};
my $src_bampurge = $hbinpath->{ONT_aln2depthstat_bampurge};
my $sub3script = $hbinpath->{ONT_aln2depthstat_sub3};
my $bin_bcftools = $hbinpath->{bcftools};
my $bin_bgzip = $hbinpath->{bgzip};
my $bin_samtools = $hbinpath->{samtools};
my $bin_medaka = $hbinpath->{medaka};

my $telomereseq = "CCCTAAA";
#directory setting--------------------------------------------------------------//

unless($nohup){
	print "\n";
	unless($dbfasta){
		$dbfasta = File_select(".fasta", "reference fasta");
	}
	
	print "\n";
	if(! $fastq || ! -e $fastq){
		$fastq = File_select(".fastq.gz", "fastq file");
	}
	
	REDOaln:{
		my $redoaln = 1;
	}
	
	unless(defined $alnmode){
		# minimap2 K must be <= 28
		
		print "\n----------------------------------------------------------------------\n";
		print "minimap2 mode : [0] -a -uf -k14 -A 2 -B 4 -O 4,24 -E 2,1\n";
		print "                [1] -a -uf -k17 -A 2 -B 4 -O 4,24 -E 2,1\n";
		print "                [2] -a -uf -k19 -A 2 -B 4 -O 4,24 -E 2,1\n";
		print "                [3] -a -uf -k21 -A 2 -B 4 -O 4,24 -E 2,1 (default)\n";
		print "                [4] -a -uf -k23 -A 2 -B 4 -O 4,24 -E 2,1\n";
		print "                [5] -a -uf -k25 -A 2 -B 4 -O 4,24 -E 2,1\n";
		print "                [6] -a -uf -k27 -A 2 -B 4 -O 4,24 -E 2,1\n";
		print "                [7] -ax map-ont\n";
		print "----------------------------------------------------------------------\n";
		print "select option (default 3): ";
		$alnmode = <STDIN>;
		$alnmode =~ s/\n//;
		$alnmode =~ s/\r//;
		my $tester = $alnmode."t";
		if($tester eq 't'){
			$alnmode = 3;
#			goto REDOaln;
		}
		unless($alnmode =~ /[0-9]/){
			if($alnmode =~ /[a-z]/i){
				print "! error: not numerous input [$alnmode]\n";
				goto REDOaln;
			}
		}
		print "! [$alnmode]\n";
	}
	
	unless($mapq_th){
		print "\nEnter mapQ threshold (default 0): ";
		$mapq_th = <STDIN>;
		$mapq_th =~ s/\n//;
		$mapq_th =~ s/\r//;
		unless($mapq_th){
			$mapq_th = 0;
		}
		unless($mapq_th =~ /[0-9]/){
			if($mapq_th =~ /[a-z]/i){
				print "! error: not numerous input [$mapq_th]\n";
				goto RE;
			}
		}
		print "! [$mapq_th]\n";
	}
	
	unless($mapqsam){
		print "\nEnter mapQ thresholds for depth stats (default 1): ";
		$mapqsam = <STDIN>;
		$mapqsam =~ s/\n//;
		$mapqsam =~ s/\r//;
		unless($mapqsam){
			$mapqsam = 1;
		}
		unless($mapqsam =~ /[0-9]/){
			if($mapqsam =~ /[a-z]/i){
				print "! error: not numerous input [$mapqsam]\n";
				goto RE;
			}
		}
		print "! [$mapqsam]\n";
	}
	
	unless($s1s2_th){
		print "\nEnter thresholds for s1 - s2 difference to remove multimap (default 0, n=disable): ";
		$s1s2_th = <STDIN>;
		$s1s2_th =~ s/\n//;
		$s1s2_th =~ s/\r//;
		my $tester = "t".$s1s2_th;
		if($tester eq 't'){
			$s1s2_th = 0;
		}
		if($s1s2_th =~ /n/i){
			$s1s2_th = "n";
		}
		elsif($s1s2_th !~ /\d/){
			$s1s2_th = 0;
		}
		print "! [$s1s2_th]\n";
	}
	
	unless($redostat){
		print "\nRedo stat? (y/N): ";
		$redostat = <STDIN>;
		$redostat =~ s/\n//;
		$redostat =~ s/\r//;
		unless($redostat){
			$redostat = "n";
		}
		unless($redostat =~ /y/i || $redostat =~ /n/i){
			print "! error: [$redostat]\n";
			goto ICHECK;
		}
		print "! [$redostat]\n";
	}
	
	unless($stop_after_bam){
		print "\nStop after bam conversion? (y/N): ";
		$stop_after_bam = <STDIN>;
		$stop_after_bam =~ s/\n//;
		$stop_after_bam =~ s/\r//;
		unless($stop_after_bam){
			$stop_after_bam = "n";
		}
		unless($stop_after_bam =~ /y/i || $stop_after_bam =~ /n/i){
			print "! error: [$stop_after_bam]\n";
			goto ICHECK;
		}
		print "! [$stop_after_bam]\n";
	}
	
	if($mapqsam == 1){
		unless($try_medaka_cns){
			print "\nTry local polishing with medaka of low DP region? (Y/n): ";
			$try_medaka_cns = <STDIN>;
			$try_medaka_cns =~ s/\n//;
			$try_medaka_cns =~ s/\r//;
			unless($try_medaka_cns){
				$try_medaka_cns = "y";
			}
			unless($try_medaka_cns =~ /y/i || $try_medaka_cns =~ /n/i){
				print "! error: [$try_medaka_cns]\n";
				goto ICHECK;
			}
			print "! [$try_medaka_cns]\n";
		}
	}
	else{
		$try_medaka_cns = "n";
	}
	
	unless($target_allctg){
		print "\nTarget all contigs? (Y/n): ";
		$target_allctg = <STDIN>;
		$target_allctg =~ s/\n//;
		$target_allctg =~ s/\r//;
		unless($target_allctg){
			$target_allctg = "y";
		}
		unless($target_allctg =~ /y/i || $target_allctg =~ /n/i){
			print "! error: [$target_allctg]\n";
			goto ICHECK;
		}
		print "! [$target_allctg]\n";
	}
	
	unless($core){
		print "\nEnter CPU threads used for analysis (default 32): ";
		$core = <STDIN>;
		$core =~ s/\n//;
		$core =~ s/\r//;
		unless($core){
			$core = 32;
		}
		unless($core =~ /[0-9]/){
			if($core =~ /[a-z]/i){
				print "! error: not numerous input [$core]\n";
				goto RE;
			}
		}
		print "! [$core]\n";
	}
}

#my $mapqsam = "1,30,60,60e2e";		# split threshold
#my $mapqsam = "0,2,10";
#my $mapqsam = "1,2,5,10";
#my $mapqsam = "1,5";
#my $mapqsam = "5";
my $mapqsam_prefix = $mapqsam;
$mapqsam_prefix =~ s/,/_/g;
my @MAPQ = split(/,/, $mapqsam);
my $num_mapq = @MAPQ;

#my $core_stat = $core;
my ($mem_gb, $swap_gb) =  Get_raminfo();
#if($swap_gb == 0){
#	$core_stat = int(0.011 * $mem_gb - 0.38);
#}
#else{
#	$core_stat = int(0.011 * ($mem_gb + int($swap_gb / 3) ) - 0.38);
#}
#if($core_stat < 1){
#	$core_stat = 1;
#}
#if($core != $core_stat){
#	print "\n! CPU threads for depth stat : [$core] -> [$core_stat]\n";
#	print " - RAM size  = [$mem_gb] GB\n";
#	print " - Swap size = [$swap_gb] GB\n";
#}

my $kstr = "null";
if($alnmode eq '0'){
	$kstr = 14;
}
elsif($alnmode eq '1'){
	$kstr = 17;
}
elsif($alnmode eq '2'){
	$kstr = 19;
}
elsif($alnmode eq '3'){
	$kstr = 21;
}
elsif($alnmode eq '4'){
	$kstr = 23;
}
elsif($alnmode eq '5'){
	$kstr = 25;
}
elsif($alnmode eq '6'){
	$kstr = 27;
}

my $num_qfasta = 1;

if(! $rdir){
	if($kstr ne 'null'){
		$rdir = "aln2depthstat_k".$kstr."_".$dbfasta;
	}
	else{
		$rdir = "aln2depthstat_".$dbfasta;
	}
	
	$rdir =~ s/\.fasta//;
	$rdir =~ s/\.fa//;
	$rdir =~ s/Gmax_Enrei_pseudomol_v3\.31/Enrei331/;
	$rdir .= "_".$fastq;
	$rdir =~ s/\.fastq\.gz//;
	$rdir =~ s/\.fastq//;
	$rdir =~ s/Enrei\.duplex\.native_above100kb_combined/n100kb/;
	$rdir =~ s/Enrei\.duplex_native_above100kb_combined/n100kb/;
	$rdir =~ s/Enrei\.duplex_native_above300kb_combined/n300kb/;
	$rdir =~ s/Enrei\.duplex_filtered_above100kb_/f100kb/;
	$rdir .= "_th-".$mapq_th;
}

my $log;
$log .= "\n--------------------------------------------------------------------------\n";
$log .= "query fasta\n";
$log .= "  $dbfasta\n";
$log .= "fastq             = [$fastq]\n";
$log .= "aln mode          = [$alnmode], kmer=[$kstr]\n";
$log .= "init mapq th      = [$mapq_th]\n";
$log .= "mapq th for stats = [$mapqsam]\n";
$log .= "s1 - s2 threshold = [$s1s2_th]\n";
$log .= "save previous     = [$redostat]\n";
$log .= "stop after bam    = [$stop_after_bam]\n";
$log .= "try medaka polish = [$try_medaka_cns]\n";
$log .= "target all contig = [$target_allctg]\n";
$log .= "CPU threads       = [$core]\n";
$log .= "nohup             = [$nohup]\n";
$log .= "e-mail address    = [$eaddr]\n";
$log .= "\n--------------------------------------------------------------------------\n";

print $log;

print "\n! cmd=[ONT_aln2depthstat.pl $dbfasta $fastq $alnmode $mapq_th $mapqsam $s1s2_th $redostat $stop_after_bam $try_medaka_cns $target_allctg $rdir $core y n n]\n";

unless($q){
	print "\nOK? (Y/n): ";
	$q = <STDIN>;
	$q =~ s/\n//;
	$q =~ s/\r//;
	unless($q){
		$q = "y";
	}
}

if($q =~ /y/i){
	unless($timestamp){
		my ($sec, $min, $hour, $mday, $mon, $year, $wday, $yday, $isdst) = localtime;
		$year += 1900;
		$mon = Num2Month($mon);
		if($hour < 10){
			$hour = "0".$hour;
		}
		if($min < 10){
			$min = "0".$min;
		}
		if($sec < 10){
			$sec = "0".$sec;
		}
		unless($timestamp){
			$timestamp = $year.$mon.$mday."-".$hour.$min.$sec;
		}
	}
	
	#-----------------------------------------------------------------
	my $fai = $dbfasta.".fai";
	unless($fai && -e $fai){
		$hbinpath->{samtools} =~ s/,/ /g;
		print "\n! cmd=[$hbinpath->{samtools} faidx $dbfasta]\n";
		system("$hbinpath->{samtools} faidx $dbfasta");
	}
	my ($AoSeq, $hseqlen) = Read_fai($fai);
	my $nseq = @{$AoSeq};
	
	my @SID;
	foreach my $A (@{$AoSeq}){
		my $sid = $A->[0];
		push(@SID, $sid);
	}
	
	my @SID2;
	foreach my $sid (@SID){
		if($sid =~ /chr/i){
			push(@SID2, $sid);
		}
	}
	foreach my $sid (@SID){
		if($sid !~ /chr/i){
			push(@SID2, $sid);
		}
	}
	
	my $s1s2_tmpth = $s1s2_th;
	
	Restart:{
		my $Restart = 1;
	}
	
	if(! -d $rdir){
		system("mkdir $rdir");
	}
	chdir $rdir;
	
	if(! -e $dbfasta){
		system("cp ../$dbfasta ./");
	}
	if(! -e $fastq){
		system("ln -s ../$fastq ./");
	}
	
	print "\n#-------------------------------------------------\n";
	print "! dir   = [$rdir]\n";
	print "! fasta = [$dbfasta]\n";
	print "! fastq = [$fastq]\n";
	
	my $rfile1 = $fastq;
	$rfile1 =~ s/\.fastq\.gz//;
	$rfile1 =~ s/\.fastq//;
	$rfile1 .= "_rmhighdups.fastq";
	
	my $rfile1gz = $rfile1.".gz";
	if(-e $rfile1gz){
		system("rm $rfile1gz");
	}
	
	my $unfile = "unmapped.fastq";
	my $unfilegz = "unmapped.fastq.gz";
	my $rf0 = "region_abnormally_high_depth.tsv";
	my $sam = "align.sam.gz";
	my $native_samgz = "align.sam.native.gz";
	my $native_sam = "align.sam.native";
	
	if(-e $native_samgz){
		print "! [$native_samgz] already exists, skip alignment...\n";
		$native_sam = $native_samgz;
	}
	elsif(-e $native_sam){
		print "! [$native_sam] already exists, skip alignment...\n";
	}
	else{
		print "! mapping reads [$fastq] to [$dbfasta]...\n";
		$hbinpath->{minimap2} =~ s/,/ /g;
		my $cmd1 = "";
		if($kstr ne 'null'){
#				$cmd1 = "$hbinpath->{minimap2} -a -uf -k".$kstr." -A 2 -B 4 -O 4,24 -E 2,1 --MD -p 1 -t $core $dbfasta $fastq | gzip -c > $native_sam";
			$cmd1 = "$hbinpath->{minimap2} -a -uf -k".$kstr." -A 2 -B 4 -O 4,24 -E 2,1 --MD -p 1 -t $core $dbfasta $fastq > $native_sam 2> log_minimap2.txt";
		}
		else{
			$cmd1 = "$hbinpath->{minimap2} -ax map-ont --MD -p 1 -t $core $dbfasta $fastq > $native_sam 2> log_minimap2.txt";
		}
		print "! cmd=[$cmd1]\n";
		if(system($cmd1) != 0){
			print "! failed.\n";
			die;
		}
		else{
			print "! done.\n";
		}
	}
	
	my $rsamdir = "split_sam";
	if(! -d $rsamdir){
		system("mkdir $rsamdir");
	}
	
	my $prejudge_sam = 0;
	my $prejudge_bam = 0;
	my $cnt_chrsam = 0;
	foreach my $sid (@SID2){
		if($target_allctg =~ /y/i){
			foreach my $mqth (@MAPQ){
				if($mqth !~ /e2e/){
					my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
					if(-e $rf0){
						$prejudge_sam++;
					}
					$rf0 = "./$rsamdir/align_".$mqth."_".$sid.".bam";
					if(-e $rf0){
						$prejudge_bam++;
					}
				}
				else{
					$mqth =~ s/e2e//;
					my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
					if(-e $rf0){
						$prejudge_sam++;
					}
					$rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam";
					if(-e $rf0){
						$prejudge_bam++;
					}
				}
				$cnt_chrsam++;
			}
		}
		else{
			if($sid =~ /chr/i || $sid =~ /CP1264/ || $sid =~ /Gm\d{1,2}/ || $sid =~ /JAGXCU010000/){
				foreach my $mqth (@MAPQ){
					if($mqth !~ /e2e/){
						my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
						if(-e $rf0){
							$prejudge_sam++;
						}
						$rf0 = "./$rsamdir/align_".$mqth."_".$sid.".bam";
						if(-e $rf0){
							$prejudge_bam++;
						}
					}
					else{
						$mqth =~ s/e2e//;
						my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
						if(-e $rf0){
							$prejudge_sam++;
						}
						$rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam";
						if(-e $rf0){
							$prejudge_bam++;
						}
					}
					$cnt_chrsam++;
				}
			}
		}
	}
	
	my $d = int($nseq / $core) + 1;
	if($prejudge_bam == $cnt_chrsam || $prejudge_sam == $cnt_chrsam){
		print "! skip split SAM as the process of all chr seq has been completed... | $prejudge_bam = $cnt_chrsam || $prejudge_sam = $cnt_chrsam\n";
	}
	else{
		print "! split sam by MQ for [$cnt_chrsam] seq...\n";
		
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core;
			my $p1 = ($i + 1) * $core;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($SID2[$j]){
					my $sid = $SID2[$j];
					my $num_each = 0;
					my $num_sam = 0;
					foreach my $mqth (@MAPQ){
						if($mqth !~ /e2e/){
							my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
							if(-e $rf0){
								$num_sam++;
							}
							$num_each++;
						}
						else{
							$mqth =~ s/e2e//;
							my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
							if(-e $rf0){
								$num_sam++;
							}
							$num_each++;
						}
					}
					
					if($num_sam > 0 && $num_each == $num_sam){
						print " - thread [$j] : split SAM already done for [$sid]...\n";
					}
					else{
						foreach my $mqth (@MAPQ){
							if($mqth !~ /e2e/){
								my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
								if(-e $rf0){
									next;
								}
							}
							else{
								$mqth =~ s/e2e//;
								my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
								if(-e $rf0){
									next;
								}
							}
							
							my @tmpv;
							push(@tmpv, $mqth);
							my $thr = threads->new(\&SplitSAM, $dbfasta, $native_sam, $softclip_th, $mapq_th, $readlen_th, $sid, $rsamdir, \@tmpv, $j, $e2eth);
							push(@{$thrs}, $thr);
						}
					}
				}
			}
			if(@{$thrs}){
				foreach my $thr (@{$thrs}){
					$thr->join();
				}
			}
		}
	}
	
	if($prejudge_bam != $cnt_chrsam){
		print "! bam conversion for [$cnt_chrsam] seq...\n";
		my $header_sam = "./$rsamdir/sam_header.sam";
		my $header_samgz = $header_sam.".gz";
		if(! -e $header_samgz){
			Get_SAMheader($native_sam, $rsamdir, $header_sam);
		}
		if(! -e $header_samgz){
			print "! error: missing [$header_sam]...\n";
			goto JUMP;
		}
		
		my $err = 0;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core;
			my $p1 = ($i + 1) * $core;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($SID2[$j]){
					my $sid = $SID2[$j];
					my $num_each = 0;
					my $num_bam = 0;
					foreach my $mqth (@MAPQ){
						if($mqth !~ /e2e/){
							my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".bam";
							if(-e $rf0){
								$num_bam++;
							}
							$num_each++;
						}
						else{
							$mqth =~ s/e2e//;
							my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam";
							if(-e $rf0){
								$num_bam++;
							}
							$num_each++;
						}
					}
					
					if($num_bam > 0 && $num_each == $num_bam){
						print " - thread [$j] : SAM2BAM already done for [$sid]...\n";
					}
					else{
						my @SAM;
						my @BAM;
						foreach my $mqth (@MAPQ){
							if($mqth !~ /e2e/){
								my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".bam";
								my $rf1 = "./$rsamdir/align_".$mqth."_".$sid.".bam.bai";
								push(@BAM, $rf0);
								
								if(-e $rf0 && -e $rf1){
									next;
								}
								else{
									if(-e $rf0){
										system("rm $rf0");
									}
									if(-e $rf1){
										system("rm $rf1");
									}
								}
								
								my $sam = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
								if(-e $sam){
									push(@SAM, $sam);
								}
							}
							else{
								$mqth =~ s/e2e//;
								my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam";
								my $rf1 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam.bai";
								push(@BAM, $rf0);
								
								if(-e $rf0 && -e $rf1){
									next;
								}
								else{
									if(-e $rf0){
										system("rm $rf0");
									}
									if(-e $rf1){
										system("rm $rf1");
									}
								}
								
								my $sam = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
								if(-e $sam){
									push(@SAM, $sam);
								}
							}
						}
						
						if(@SAM){
							my $thr = threads->new(\&SAM2BAM_batch, $rsamdir, \@SAM, \@BAM, $j, $sid, "samtools", $header_samgz, $mapqsam_prefix);
							push(@{$thrs}, $thr);
						}
					}
				}
			}
			if(@{$thrs}){
				foreach my $thr (@{$thrs}){
					$err += $thr->join();
				}
			}
		}
		if($err > 0){
			goto JUMP;
		}
	}
	else{
		print "! skip sam2bam conversion as the process of all chr seq has been completed...\n";
	}
	
	print "! sweep gabbages...\n";
	foreach my $sid (@SID2){
		foreach my $mqth (@MAPQ){
			my $rf0 = "";
			my $rf1 = "";
			my $rf2 = "";
			if($mqth !~ /e2e/){
				$rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
				$rf1 = "./$rsamdir/align_".$mqth."_".$sid.".bam";
				$rf2 = "./$rsamdir/align_".$mqth."_".$sid.".bam.bai";
			}
			else{
				$mqth =~ s/e2e//;
				$rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
				$rf1 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam";
				$rf2 = "./$rsamdir/end2end_".$mqth."_".$sid.".bam.bai";
			}
			if($rf0 && $rf1 && $rf2 && -e $rf0 && -e $rf1 && -e $rf2){
				system("rm $rf0");
			}
		}
	}
	
	my $telomere_stats = "telomere_stats.tsv";
	if(-e $src_fixtelom){
		if(! -e $telomere_stats){
			my $cmdfix = "perl $src_fixtelom $dbfasta $telomereseq pipe null";
			print "! cmd = [$cmdfix]\n";
			if(system($cmdfix) != 0){
				print "! telomere analysis failed.\n";
				chdir $wpath;
				next;
			}
		}
		else{
			print "! [$telomere_stats] already present, skip telomere fix...\n";
		}
	}
	
	if($stop_after_bam && $stop_after_bam =~ /y/i){
		chdir $wpath;
		next;
	}
	
	print "\n! start stat depth...\n";
	my $dir_prev = "previous_0";
	my $mode_atonce = "false";
	if($core >= $cnt_chrsam){
		print " -> atonce mode = [true]\n";
		$mode_atonce = "true";
	}
	else{
		print " -> atonce mode = [false]\n";
	}
	
	my $thrall = [];
	my $err_stat = 0;
	foreach my $mqth (@MAPQ){
		my $rfqdir = "aligned";
#		if(! -d $rfqdir){
#			system("mkdir $rfqdir");
#		}
		
		my $statdir = "stat_each_mq-".$mqth;
		if($s1s2_tmpth ne 'n'){
			$statdir = "stat_each_mq-".$mqth."_s1s2-".$s1s2_tmpth;
		}
		if(! -d $statdir){
			system("mkdir $statdir");
		}
		
		print "! MQ threshold =[$mqth] ...\n";
#		my $core_stat = Adjust_CPUthread($core, $mqth, $rsamdir, $mem_gb, $swap_gb);
		my $core_stat = $core;
		
		my $winsize_kb = $winsize / 1000;
		my $asfile = "summary_depth_stat_mq-".$mqth."_k".$kstr.".tsv";
		my $ifile = "integrated_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $ifile2 = "integrated_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $dfile2 = "alignment_covered_stat_mq-".$mqth."_k".$kstr.".tsv";
		
		if($s1s2_tmpth ne 'n'){
			$asfile = "summary_depth_stat_mq-".$mqth."_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$ifile = "integrated_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$ifile2 = "integrated_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$dfile2 = "alignment_covered_stat_mq-".$mqth."_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
		}
		
		if($redostat =~ /y/i){
			if(-e $asfile || -e $ifile || -e $ifile2 || -e $dfile2){
				my $itmp = 0;
				$dir_prev = "previous_$itmp";
				while(-d $dir_prev){
					$itmp++;
					$dir_prev = "previous_$itmp";
				}
				system("mkdir $dir_prev");
			}
			
			if(-e $asfile){
				system("mv $asfile ./$dir_prev/");
			}
			if(-e $ifile){
				system("mv $ifile ./$dir_prev/");
			}
			if(-e $ifile2){
				system("mv $ifile2 ./$dir_prev/");
			}
			if(-e $dfile2){
				system("mv $dfile2 ./$dir_prev/");
			}
		}
		
#		my $summary = "seqID\tseqlen\tsumdepth\twith_depth\twithout_depth\tmeandepth\tcovdp\twodp\n";
#		SAVE($asfile, $summary, "null");
		$d = int($nseq / $core_stat) + 1;
		for(my $i = 0; $i < $d; $i++){
			my $p0 = $i * $core_stat;
			my $p1 = ($i + 1) * $core_stat;
			
			my $thrs = [];
			for(my $j = $p0; $j < $p1; $j++){
				if($AoSeq->[$j]){
					my $sid = $AoSeq->[$j][0];
					my $rf0 = "./$statdir/depth_".$sid."_".$mqth.".tsv";
					my $rf1 = "./$statdir/nodepth_".$sid."_".$mqth.".tsv";
					my $rf2 = "./$statdir/span_".$sid."_".$mqth.".tsv";
					my $rf3 = "./$statdir/each_summary_".$sid."_".$mqth.".tsv";
					my $rfqgz = "./$rfqdir/".$sid."_".$mqth.".fastq.gz";
					my $sh = "_batch_stat_".$sid."_".$mqth.".sh";
					
					if($s1s2_tmpth ne 'n'){
						$rfqgz = "./$rfqdir/".$sid."_".$mqth."_s1s2-".$s1s2_tmpth.".fastq.gz";
						$sh = "_batch_stat_".$sid."_".$mqth."_s1s2-".$s1s2_tmpth.".sh";
					}
					
					my $eachsam = "";
					my $eachbam = "";
					my $eachbai = "";
					if($mqth !~ /e2e/){
						$eachsam = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
						$eachbam = "./$rsamdir/align_".$mqth."_".$sid.".bam";
						$eachbai = "./$rsamdir/align_".$mqth."_".$sid.".bam.bai";
					}
					else{
						$mqth =~ s/e2e//;
						$eachsam = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
						$eachbam = "./$rsamdir/end2end_".$mqth."_".$sid.".bam";
						$eachbai = "./$rsamdir/end2end_".$mqth."_".$sid.".bam.bai";
					}
					
					if($redostat =~ /y/i){
						if(-e $rf0){
							system("mv $rf0 ./$dir_prev/");
						}
						if(-e $rf1){
							system("mv $rf1 ./$dir_prev/");
						}
						if(-e $rf2){
							system("mv $rf2 ./$dir_prev/");
						}
						if(-e $rf3){
							system("mv $rf3 ./$dir_prev/");
						}
					}
					
					if(-e $rf0 && -e $rf1 && -e $rf2){
						print " - thread [$j] : depth already analyzed for [$sid]...\n";
					}
	#				elsif(! -e $eachsam){
	#					next;
	#				}
					elsif(! -e $eachbam || ! -e $eachbai){
						next;
					}
					else{
	#					my $thr = threads->new(\&SAM2depth_batch, $src_statdepth, $eachsam, $sid, $rdir, $rfqgz, $hseqlen->{$sid}, $rf0, $rf1, $rf2, $asfile, $j, $winsize, $sh);
						my $thr = threads->new(\&SAM2depth_batch2, $src_statdepth2, $eachbam, $sid, $rdir, $rfqgz, $hseqlen->{$sid}, $rf0, $rf1, $rf2, $rf3, $j, $winsize, $sh, $mqth, $s1s2_tmpth, $default_exceptional_endlen);
						
						if($mode_atonce eq 'true'){
							push(@{$thrall}, $thr);
						}
						elsif($mode_atonce eq 'false'){
							push(@{$thrs}, $thr);
						}
					}
				}
			}
			if($mode_atonce eq 'false'){
				if(@{$thrs}){
					foreach my $thr (@{$thrs}){
						$err_stat += $thr->join();
					}
				}
				if($err_stat > 0){
					print "! abort script due to errors...\n";
					goto JUMP;
				}
			}
		}
	}
	if($mode_atonce eq 'true'){
		if(@{$thrall}){
			foreach my $thr (@{$thrall}){
				$err_stat += $thr->join();
			}
		}
		if($err_stat > 0){
			print "! abort script due to errors...\n";
			chdir $wpath;
			next;
		}
	}
	
	my $htelom = {};
	if(-e $telomere_stats){
		$htelom = Read_telomstat($telomere_stats);
	}
	
	foreach my $mqth (@MAPQ){
		my $rfqdir = "aligned";
		my $statdir = "stat_each_mq-".$mqth;
		if($s1s2_tmpth ne 'n'){
			$statdir = "stat_each_mq-".$mqth."_s1s2-".$s1s2_tmpth;
		}
		my $winsize_kb = $winsize / 1000;
		
		my $old_asfile = "summary_depth_stat_mq-".$mqth.".tsv";
		my $old_ifile = "integrated_depth_stat_mq-".$mqth."_".$winsize_kb."kb.tsv";
		my $old_ifile2 = "integrated_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb.tsv";
		my $old_dfile2 = "alignment_covered_stat_mq-".$mqth.".tsv";
		Rm($old_asfile);
		Rm($old_ifile);
		Rm($old_ifile2);
		Rm($old_dfile2);
		
		my $asfile = "summary_depth_stat_mq-".$mqth."_k".$kstr.".tsv";
		my $ifile = "integrated_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $ifile2 = "integrated_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $vfile = "relative_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $vfile2 = "relative_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $lfile = "log2_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $lfile2 = "log2_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $dfile2 = "alignment_covered_stat_mq-".$mqth."_k".$kstr.".tsv";
		my $jfile = "breakpoints_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		my $jfile2 = "breakpoints_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr.".tsv";
		
		if($s1s2_tmpth ne 'n'){
			$asfile = "summary_depth_stat_mq-".$mqth."_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$ifile = "integrated_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$ifile2 = "integrated_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$vfile = "relative_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$vfile2 = "relative_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$lfile = "log2_depth_stat_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$lfile2 = "log2_depth_stat_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$dfile2 = "alignment_covered_stat_mq-".$mqth."_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$jfile = "breakpoints_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
			$jfile2 = "breakpoints_cumpos_mq-".$mqth."_".$winsize_kb."kb_k".$kstr."_s1s2-".$s1s2_tmpth.".tsv";
		}
		
		print "\n! integrating depth table (MQ threshold =[$mqth])...\n";
		
		my $dstat2 = "seqID\tseqlen\tdp_span_pos0\tdp_span_pos1\taln_covered_bp\tsum_depth\taverage_depth\tmax_depth\tmin_depth\tpcnt_alncov_ratio\t5'-telomere pos0\t5'-telomere pos1\t3'-telomere pos0\t3'-telomere pos1\tspan_pos0 within 5'-telomere\taln covered 5'-telomere\tspan_pos1 within 3'-telomere\taln covered 3'-telomere\n";
		foreach my $sid (@SID2){
			my $rf0 = "./$statdir/depth_".$sid."_".$mqth.".tsv";
			$dstat2 .= Read_covinfo($rf0, $htelom, $sid, $hseqlen->{$sid}, $default_exceptional_endlen);
		}
		SAVE($dfile2, $dstat2);
		my $hjunction = DPstat2junction($dstat2, $winsize);
		
		my ($avrDPchr, $lowdp_th) = Set_lowDPthreshold($dstat2, 5);
		if($lowdp_th < 10){
			$lowdp_th = 10;
		}
		print " - average DP (chr) = [$avrDPchr]\n";
		
		my $hspanall = {};
		foreach my $sid (@SID2){
			my $rf2 = "./$statdir/span_".$sid."_".$mqth.".tsv";
			$hspanall = Collect_spanDP($hspanall, $rf2, $sid);
		}
		
		my @KP = keys(%{$hspanall});
		@KP = sort {$a <=> $b} @KP;
		
		my $hexception = {};
		my $integtbl = "span0\tspan1\t".join("\t", @SID2)."\n";
		my $integtbl_relative = $integtbl;
		my $integtbl_log2val = $integtbl;
		my $integtbl_breakpoints = $integtbl;		# depth fall
		my $sum_juncs = 0;
		
		foreach my $kbp (@KP){
			my $htmp = $hspanall->{$kbp};
			my $kbp1 = $hspanall->{$kbp}{pos1};
			my @vals;
			my @rvals;
			my @log2vals;
			my @juncs;
			foreach my $sid (@SID2){
				if($hjunction->{$sid}{$kbp}){
					push(@juncs, $hjunction->{$sid}{$kbp});
					$sum_juncs++;
				}
				else{
					push(@juncs, "");
				}
				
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
				
				$hexception->{$sid}{telom5end} = $exceptional_5end;
				$hexception->{$sid}{telom3end} = $exceptional_3end;
				
				if($hseqlen->{$sid}){
					if($kbp <= $hseqlen->{$sid}){
						if(defined $htmp->{$sid}{data}){
							my $mod_winsize = $winsize;
							if($kbp <= $exceptional_5end){
								$mod_winsize = $winsize - $exceptional_5end;
							}
							elsif($kbp >= $hseqlen->{$sid} - $exceptional_3end){
								$mod_winsize = $winsize - $exceptional_3end;
							}
							
		#					if($mod_winsize > 0){
							if($mod_winsize == $winsize){
								if($hjunction->{$sid}{$kbp}){		# if DP break point presents
									push(@vals, 0);
									push(@log2vals, -5);
								}
								else{
									my $avrdp_span = $htmp->{$sid}{data} / $mod_winsize;
									push(@vals, $avrdp_span);
									$avrdp_span = $htmp->{$sid}{data} / $mod_winsize / $avrDPchr;
									push(@rvals, $avrdp_span);
									
									if($avrdp_span > 0){
										$avrdp_span = log($htmp->{$sid}{data} / $mod_winsize / $avrDPchr) / log(2);
										if($avrdp_span > 4){
											$avrdp_span = 4;
										}
										elsif($avrdp_span < -4){
											$avrdp_span = -4;
										}
										push(@log2vals, $avrdp_span);
									}
								}
							}
							else{
								push(@vals, "");
								push(@rvals, "");
								push(@log2vals, "");
							}
						}
						else{
							if($kbp <= $exceptional_5end){
								push(@vals, "");
								push(@rvals, "");
								push(@log2vals, "");
							}
							elsif( ($kbp + $winsize) >= $hseqlen->{$sid} - $exceptional_3end){
								push(@vals, "");
								push(@rvals, "");
								push(@log2vals, "");
							}
							else{
								push(@vals, 0);
								push(@rvals, 0);
								push(@log2vals, -4);
							}
						}
					}
					else{
						push(@vals, "");
						push(@rvals, "");
						push(@log2vals, "");
					}
				}
				else{
					print "! error: missing seqlen for [$sid]...\n";
					die;
				}
			}
			$integtbl .= $kbp."\t".$kbp1."\t".join("\t", @vals)."\n";
			$integtbl_relative .= $kbp."\t".$kbp1."\t".join("\t", @rvals)."\n";
			$integtbl_log2val .= $kbp."\t".$kbp1."\t".join("\t", @log2vals)."\n";
			$integtbl_breakpoints .= $kbp."\t".$kbp1."\t".join("\t", @juncs)."\n";
		}
		SAVE($ifile, $integtbl);
		SAVE($vfile, $integtbl_relative);
		SAVE($lfile, $integtbl_log2val);
#		if($sum_juncs > 0){
#			SAVE($jfile, $integtbl_breakpoints);
#		}
		
		my $hcumlen = {};
		my $cumlen = 0;
		foreach my $sid (@SID2){
			if($hseqlen->{$sid}){
				$hcumlen->{bp}{$sid} = $cumlen;
				$cumlen += int($hseqlen->{$sid} / $winsize) * $winsize + $winsize;
				$hcumlen->{endbp}{$sid} = $cumlen;
	#			print " - $sid = $hcumlen->{bp}{$sid} - $hcumlen->{endbp}{$sid}\n";
			}
			else{
				$hcumlen->{nulldata} = 1;
			}
		}
		$hjunction = DPstat2junction_cumpos($dstat2, $winsize, $hcumlen->{bp});
		
		if(! $hcumlen->{nulldata}){
			my $hspanall_cumpos = {};
			foreach my $sid (@SID2){
				my $rf2 = "./$statdir/span_".$sid."_".$mqth.".tsv";
				$hspanall_cumpos = Collect_spanDP_cumpos($hspanall_cumpos, $rf2, $sid, $hcumlen->{bp}{$sid});
			}
			
			@KP = keys(%{$hspanall_cumpos});
			@KP = sort {$a <=> $b} @KP;
			
			$integtbl = "span0\tspan1\t".join("\t", @SID2)."\tDPbreak_mark\n";
			$integtbl_relative = $integtbl;
			$integtbl_log2val = $integtbl;
			$integtbl_breakpoints = $integtbl;		# depth fall
			$sum_juncs = 0;
			my $nbrk = 0;
			
			foreach my $kbp (@KP){
				my $htmp = $hspanall_cumpos->{$kbp};
				my $kbp1 = $hspanall_cumpos->{$kbp}{pos1};
				my @vals;
				my @rvals;
				my @log2vals;
				my @juncs;
				my $mark_dpbreak = "";
				my $mark_dpbreak_log2 = "";
				foreach my $sid (@SID2){
					if($hjunction->{$sid}{$kbp}){
						push(@juncs, $hjunction->{$sid}{$kbp});
						$sum_juncs++;
						$mark_dpbreak = 0;
						if($nbrk % 3 == 0){
							$mark_dpbreak_log2 = -5;
						}
						elsif($nbrk % 3 == 1){
							$mark_dpbreak_log2 = -5.2;
						}
						else{
							$mark_dpbreak_log2 = -5.4;
						}
						$nbrk++;
					}
					else{
						push(@juncs, "");
					}
					
					my $exceptional_5end = $hexception->{$sid}{telom5end};
					my $exceptional_3end = $hexception->{$sid}{telom3end};
					
					if($hcumlen->{bp}{$sid} <= $kbp && $kbp < $hcumlen->{endbp}{$sid}){
						if(defined $htmp->{$sid}{data}){
							my $mod_winsize = $winsize;
							if( ($kbp - $hcumlen->{bp}{$sid}) <= $exceptional_5end){
								$mod_winsize = $winsize - $exceptional_5end;
							}
							elsif( ($kbp - $hcumlen->{bp}{$sid}) >= $hseqlen->{$sid} - $exceptional_3end){
								$mod_winsize = $winsize - $exceptional_3end;
							}
							
		#					if($mod_winsize > 0){
							if($mod_winsize == $winsize){
								my $avrdp_span = $htmp->{$sid}{data} / $mod_winsize;
								push(@vals, $avrdp_span);
								$avrdp_span = $htmp->{$sid}{data} / $mod_winsize / $avrDPchr;
								push(@rvals, $avrdp_span);
								
								if($avrdp_span > 0){
									$avrdp_span = log($htmp->{$sid}{data} / $mod_winsize / $avrDPchr) / log(2);
									if($avrdp_span > 4){
										$avrdp_span = 4;
									}
									elsif($avrdp_span < -4){
										$avrdp_span = -4;
									}
									push(@log2vals, $avrdp_span);
								}
							}
							else{
								push(@vals, "");
								push(@rvals, "");
								push(@log2vals, "");
							}
						}
						else{
							push(@vals, 0);
							push(@rvals, 0);
							push(@log2vals, -4);
						}
					}
					else{
						push(@vals, "");
						push(@rvals, "");
						push(@log2vals, "");
					}
				}
				$integtbl .= $kbp."\t".$kbp1."\t".join("\t", @vals)."\t".$mark_dpbreak."\n";
				$integtbl_relative .= $kbp."\t".$kbp1."\t".join("\t", @rvals)."\t".$mark_dpbreak."\n";
				$integtbl_log2val .= $kbp."\t".$kbp1."\t".join("\t", @log2vals)."\t".$mark_dpbreak_log2."\n";
				$integtbl_breakpoints .= $kbp."\t".$kbp1."\t".join("\t", @juncs)."\n";
			}
			SAVE($ifile2, $integtbl);
			SAVE($vfile2, $integtbl_relative);
			SAVE($lfile2, $integtbl_log2val);
#			if($sum_juncs > 0){
#				SAVE($jfile2, $integtbl_breakpoints);
#			}
		}
		
		if($try_medaka_cns =~ /y/i){
			print "\n! searching for seq with low DP region...\n";
			print " - low DP threshold = [$lowdp_th]\n";
			
			if($lowdp_th != 0){
				my $hlowDPr = {};
				foreach my $sid (@SID2){
					my $rf1 = "./$statdir/depth_".$sid."_".$mqth.".tsv";
					$hlowDPr = Find_lowDPasm($hlowDPr, $rf1, $lowdp_th);
				}
				my @SIDlowDP = keys(%{$hlowDPr});
				@SIDlowDP = sort {$a cmp $b} @SIDlowDP;
				my $num_lowDPseq = @SIDlowDP;
				
				if($num_lowDPseq > 0){
					print "! try polishing of local low-DP regions...\n";
					my $medakadir = "medaka_".$mqth;
					if($s1s2_tmpth ne 'n'){
						$medakadir = "medaka_".$mqth."_s1s2-".$s1s2_tmpth;
					}
					if(! -d $medakadir){
						system("mkdir $medakadir");
					}
					my $spdir = "split_dbfasta";
					if(! -d $spdir){
						system("mkdir $spdir");
					}
					my $num_spfasta = 0;
					foreach my $sid (@SIDlowDP){
						my $each_fasta = "./$spdir/".$sid.".fasta";
						if(-e $each_fasta){
							$num_spfasta++;
						}
					}
					if($num_spfasta != $num_lowDPseq){
						SPLIT_byseq($dbfasta, $spdir);
					}
					
					my $d = int($num_lowDPseq / $core) + 1;
					if($num_lowDPseq % $core == 0){
						$d = int($num_lowDPseq / $core);
					}
					for(my $i = 0; $i < $d; $i++){
						my $p0 = $i * $core;
						my $p1 = ($i + 1) * $core;
						
						my $thrs = [];
						for(my $j = $p0; $j < $p1; $j++){
							if($SIDlowDP[$j]){
								my $sid = $SIDlowDP[$j];
								my $each_bam = "./$rsamdir/align_".$mqth."_".$sid.".bam";
								my $each_rbam = "./$medakadir/filtered_".$mqth."_".$sid.".bam";
								my $each_fasta = "./$spdir/".$sid.".fasta";
								my $each_hdf = "./$medakadir/medaka_".$mqth."_".$sid.".hdf";
								my $each_vcf = "./$medakadir/medaka_".$mqth."_".$sid.".vcf";
								my $each_vgz = "./$medakadir/medaka_".$mqth."_".$sid.".vcf.gz";
								my $each_sh = "./$medakadir/cmd_".$mqth."_".$sid.".sh";
								my $each_log = "./$medakadir/log_".$mqth."_".$sid.".txt";
								my $each_polished = "./$medakadir/".$sid."_corrected.fasta";
								my $each_candr = "./$medakadir/lowDPcand_".$mqth."_".$sid.".tsv";
								SAVE($each_candr, $hlowDPr->{$sid}, "null");
								
								my $thr = threads->new(\&Medaka_inference, $src_bampurge, $bin_medaka, $bin_bgzip, $bin_bcftools, $sub3script, $medakadir, $s1s2_tmpth, $lowdp_th, $each_fasta, $each_bam, $each_rbam, $each_candr, $each_hdf, $each_vcf, $each_vgz, $each_sh, $each_log, $each_polished, $sid, $hseqlen->{$sid}, $j);
								push(@{$thrs}, $thr);
							}
						}
						if(@{$thrs}){
							foreach my $thr (@{$thrs}){
								$thr->join();
							}
						}
					}
					
					print "! collecting sequences...\n";
					my $corr_fasta = "";
					foreach my $sid (@SID2){
						my $each_fasta = "";
						if($hlowDPr->{$sid}){
							$each_fasta = "./$medakadir/".$sid."_corrected.fasta";
							
							if(! -e $each_fasta){
								$each_fasta = "./$spdir/".$sid.".fasta";
							}
						}
						else{
							$each_fasta = "./$spdir/".$sid.".fasta";
						}
						if(! -e $each_fasta){
							print " - unable to find [$each_fasta]...\n";
						}
						my $each_seq = Read_eachfasta($each_fasta);
						if(! $each_seq){
							print "! missing seq for [$sid] [$each_fasta]...\n";
							die;
						}
						my $mod_seq = Formatfasta($each_seq, 80);
						$corr_fasta .= ">".$sid."\n".$mod_seq."\n";
					}
					
					my $cr_dbfasta = $dbfasta;
					$cr_dbfasta =~ s/\.fasta//;
					$cr_dbfasta =~ s/\.fa//;
					$cr_dbfasta = "corrected_".$cr_dbfasta.".fasta";
					SAVE($cr_dbfasta, $corr_fasta);
				}
				else{
					print "! no low DP region found, skip correction...\n";
				}
			}
			else{
				print "! no low DP region found, skip correction...\n";
			}
		}
	}
	
	system("rm _batch* > /dev/null 2>&1");
	
	chdir $wpath;
	
#		if($num_qfasta == 1){
#			if($s1s2_tmpth ne 'n'){		# reset and redo
#				$s1s2_tmpth = "n";
#				goto Restart;
#			}
#		}
	
	JUMP:{
		my $jump = 1;
	}
	#-----------------------------------------------------------------
}

END:
{
	print "\nEnd of script.\n\n";
}

END2:
{
	my $END2 = 1;
}


###########################################################
#----------------------------------------------------------
sub DPstat2junction_cumpos{
my $lines = shift;
my $winsize = shift;
my $hcumlenbp = shift;

my @L = split(/\n/, $lines);
my $prev_sid;
my $prev_pos0;
my $prev_pos1;
my $hash = {};

foreach my $line (@L){
	if($line =~ /seqID\tseqlen\t/){
		next;
	}
#	seqID	seqlen	dp_span_pos0	dp_span_pos1	aln_covered_bp	sum_depth	average_depth	max_depth	min_depth	pcnt_alncov_ratio	5'-telomere pos0	5'-telomere pos1	3'-telomere pos0	3'-telomere pos1	span_pos0 within 5'-telomere	aln covered 5'-telomere	span_pos1 within 3'-telomere	aln covered 3'-telomere
	
	my @A = split(/\t/, $line);
	if($A[0] !~ /chloro/i && $A[0] !~ /mitoch/i){
		if(! defined $prev_sid){
			$prev_sid = $A[0];
			$prev_pos0 = $A[2];
			$prev_pos1 = $A[3];
		}
		else{
			if($prev_sid ne $A[0]){
				$prev_sid = $A[0];
				$prev_pos0 = $A[2];
				$prev_pos1 = $A[3];
			}
			else{
				my $kbpj0 = int($prev_pos1 / $winsize) * $winsize + $hcumlenbp->{$A[0]};
				my $kbpj1 = int($A[2] / $winsize) * $winsize + $hcumlenbp->{$A[0]};
	#			for(my $i = 0; $i <= ($kbpj1 - $kbpj0); $i += 1000){
	#				$hash->{$A[0]}{$kbpj0} += 1000;
	#			}
				$hash->{$A[0]}{$kbpj0} = 1000;
				
				$prev_pos0 = $A[2];
				$prev_pos1 = $A[3];
			}
		}
	}
}

return $hash;
}


#----------------------------------------------------------
sub DPstat2junction{
my $lines = shift;
my $winsize = shift;

my @L = split(/\n/, $lines);
my $prev_sid;
my $prev_pos0;
my $prev_pos1;
my $hash = {};

foreach my $line (@L){
	if($line =~ /seqID\tseqlen\t/){
		next;
	}
#	seqID	seqlen	dp_span_pos0	dp_span_pos1	aln_covered_bp	sum_depth	average_depth	max_depth	min_depth	pcnt_alncov_ratio	5'-telomere pos0	5'-telomere pos1	3'-telomere pos0	3'-telomere pos1	span_pos0 within 5'-telomere	aln covered 5'-telomere	span_pos1 within 3'-telomere	aln covered 3'-telomere
	
	my @A = split(/\t/, $line);
	if($A[0] !~ /chloro/i && $A[0] !~ /mitoch/i){
		if(! defined $prev_sid){
			$prev_sid = $A[0];
			$prev_pos0 = $A[2];
			$prev_pos1 = $A[3];
		}
		else{
			if($prev_sid ne $A[0]){
				$prev_sid = $A[0];
				$prev_pos0 = $A[2];
				$prev_pos1 = $A[3];
			}
			else{
				my $kbpj0 = int($prev_pos1 / $winsize) * $winsize;
				my $kbpj1 = int($A[2] / $winsize) * $winsize;
	#			for(my $i = 0; $i <= ($kbpj1 - $kbpj0); $i += 1000){
	#				$hash->{$A[0]}{$kbpj0} += 1000;
	#			}
				$hash->{$A[0]}{$kbpj0} = 1000;
			}
		}
	}
}

return $hash;
}


#----------------------------------------------------------
sub Set_lowDPthreshold{
my $lines = shift;
my $factor = shift;

my @L = split(/\n/, $lines);
my $sum = 0;
my $alncov = 0;
my $n = 0;
foreach my $line (@L){
	if($line =~ /seqID\tseqlen\t/){
		next;
	}
#	seqID	seqlen	dp_span_pos0	dp_span_pos1	aln_covered_bp	sum_depth	average_depth	max_depth	min_depth	pcnt_alncov_ratio	5'-telomere pos0	5'-telomere pos1	3'-telomere pos0	3'-telomere pos1	span_pos0 within 5'-telomere	aln covered 5'-telomere	span_pos1 within 3'-telomere	aln covered 3'-telomere
	
	my @A = split(/\t/, $line);
	if($A[0] !~ /chloro/i && $A[0] !~ /mitoch/i && defined $A[5] && $A[5] ne '0' && $A[5] ne '-' && $A[5] =~ /\d/ && defined $A[4] && $A[4] ne '0' && $A[4] ne '-' && $A[4] =~ /\d/){
		$sum += $A[5];
		$alncov += $A[4];
		$n++;
	}
}

my $avrDP = 0;
my $lowDPth = 0;
if($sum > 0 && $n > 0){
	$avrDP = sprintf("%.0f", $sum / $alncov);
	$lowDPth = sprintf("%.0f", $avrDP / $factor);			# If average DP = 56, factor = 5, then lowDPth = 12
}

return ($avrDP, $lowDPth);
}


#----------------------------------------------------------
sub Read_eachfasta{
my $file = shift;

open(my $fh, "<", $file) or die;
my $seq;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	my @A = split(/\t/, $line);
	if($line =~ /\>/){
		next;
	}
	else{
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

return $seq;
}


#----------------------------------------------------------
sub Formatfasta{
my $seq = shift;
my $by = shift;

my $len = length($seq);
my $d = $len / $by;

my $modseq = "";
for(my $i = 0; $i < $d; $i++){
	my $p0 = $i * $by;
	if(($p0 + $by) < $len){
		$modseq .= substr($seq, $p0, $by)."\n";
	}
	else{
		$modseq .= substr($seq, $p0)."\n";
	}
}

return $modseq;
}


#----------------------------------------------------------
sub Medaka_inference{
my ($src_bampurge, $bin_medaka, $bin_bgzip, $bin_bcftools, $sub3script, $medakadir, $s1s2_tmpth, $lowdp_th, $each_fasta, $each_bam, $each_rbam, $each_candr, $each_hdf, $each_vcf, $each_vgz, $each_sh, $each_log, $each_polished, $sid, $seqlen, $j) = @_;

my $cmd =<<"EOS";
if [ ! -e $each_rbam ]; then
	$src_bampurge $medakadir $lowdp_th $sid $each_bam $each_rbam $each_candr $seqlen $s1s2_tmpth
fi
if [ -e $each_rbam ]; then
	if [ ! -e $each_hdf ]; then
		$bin_medaka inference --model r1041_e82_400bps_sup_v5.0.0 $each_rbam $each_hdf
	fi
	if [ ! -e $each_vcf ]; then
		$bin_medaka vcf $each_hdf $each_fasta $each_vcf
	fi
	if [ ! -e $each_polished ]; then
		perl $sub3script $each_vcf 10
		$bin_bgzip $each_vcf
		$bin_bcftools index $each_vgz
		$bin_bcftools consensus -f $each_fasta $each_vgz > $each_polished
	fi
fi
EOS

my $err = 0;
if(! -e $each_polished){
	open(my $rfh, ">", $each_sh);
	print $rfh $cmd;
	close $rfh;
	
	print " - thread [$j] | [$sid] medaka polish...\n";
	if(system("bash $each_sh > $each_log 2>&1") != 0){
		$err++;
	}
	else{
		if(-e $each_vgz){
			my $fh;
			if($each_vgz =~ /\.gz/){
				open($fh, "gzip -dc $each_vgz |") or return;
			}
			else{
				open($fh, "<", $each_vgz) or return;
			}
			
			my $cnt_snp = 0;
			my $cnt_sub = 0;
			my $cnt_indel = 0;
			my $cnt_sv100 = 0;
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				if(! $line){
					next;
				}
				
				my @A = split(/\t/, $line);
				my $numA = @A;
				if($numA < 9){
					next;
				}
				elsif($line =~ /\#CHROM/){
					next;
				}
				else{
					my $lenR = length($A[3]);
					my $lenA = length($A[4]);
					if($lenR == $lenA){
						if($lenR == 1){
							$cnt_snp++;
						}
						else{
							$cnt_sub++;
						}
					}
					elsif(abs($lenR - $lenA) > 100){
						$cnt_sv100++;
					}
					else{
						$cnt_indel++;
					}
				}
			}
			close $fh;
			
			print "! thread [$j] | [$sid] completed, SNP/sub/Indel/SV = $cnt_snp / $cnt_sub / $cnt_indel / $cnt_sv100\n";
		}
		else{
			print "! thread [$j] | [$sid] completed.\n";
		}
	}
}
else{
	if(-e $each_vgz){
		my $fh;
		if($each_vgz =~ /\.gz/){
			open($fh, "gzip -dc $each_vgz |") or return;
		}
		else{
			open($fh, "<", $each_vgz) or return;
		}
		
		my $cnt_snp = 0;
		my $cnt_sub = 0;
		my $cnt_indel = 0;
		my $cnt_sv100 = 0;
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line){
				next;
			}
			
			my @A = split(/\t/, $line);
			my $numA = @A;
			if($numA < 9){
				next;
			}
			elsif($line =~ /\#CHROM/){
				next;
			}
			else{
				my $lenR = length($A[3]);
				my $lenA = length($A[4]);
				if($lenR == $lenA){
					if($lenR == 1){
						$cnt_snp++;
					}
					else{
						$cnt_sub++;
					}
				}
				elsif(abs($lenR - $lenA) > 100){
					$cnt_sv100++;
				}
				else{
					$cnt_indel++;
				}
			}
		}
		close $fh;
		
		print "! thread [$j] | [$sid] already done, SNP/sub/Indel/SV = $cnt_snp / $cnt_sub / $cnt_indel / $cnt_sv100\n";
	}
	else{
		print "! thread [$j] | [$sid] already done, skip...\n";
	}
}

return $err;
}


#----------------------------------------------------------
sub Find_lowDPasm{
my ($hlowDPr, $file, $lowdp_th) = @_;

if(-e $file && $file !~ /chloro/i && $file !~ /mitoch/i){
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /seqID\ttpos0\ttpos1/){
			next;
		}
		my @A = split(/\t/, $line);
		if($A[11] && $A[11] =~ /\d/ && $A[11] !~ /\D/ && $A[11] < $lowdp_th){
			$hlowDPr->{$A[0]} .= "$A[3]\t$A[4]\n";
			print " - [$A[0]] [$A[3] - $A[4]] bp | minDP=[$A[11]] < $lowdp_th\n";
		}
	}
}

return $hlowDPr;
}


#----------------------------------------------------------
sub SPLIT_byseq{
my ($file, $rdir) = @_;

print " split [$file]...\n";
my $ID = "";
my $seq = "";
my $fh;
my $nprefix = $file;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
	$nprefix =~ s/\.gz//;
}
else{
	open($fh, "<", $file) or die;
}

$nprefix =~ s/\.fasta//;
$nprefix =~ s/\.fa//;

my @SID;
my $cnt = 0;
my $by = 80;
my $nrpref = {};
my $csvlist = "";
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if($line =~ />/){
		unless($cnt == 0){
			my $rfile = $file;
			if($rfile =~ /\.fasta/){
				$rfile =~ s/\.fasta//;
			}
			elsif($rfile =~ /\.fa/){
				$rfile =~ s/\.fa//;
			}
			
			if($ID =~ /\s/){
				my @tmp = split(/\s/, $ID);
				$ID = $tmp[0];
			}
			if($ID =~ /_/){
				my @tmp = split(/_/, $ID);
				$nrpref->{$tmp[0]} = 1;
			}
			
			$rfile = "./$rdir/".$ID.".fasta";
			
			my $len = length($seq);
			my $d = $len / $by;
			my $nseq = "";
			for(my $i = 0; $i < $d; $i++){
				my $p0 = $i * $by;
				if(($p0 + $by) < $len){
					$nseq .= substr($seq, $p0, $by)."\n";
				}
				else{
					$nseq .= substr($seq, $p0)."\n";
				}
			}
			
			my $each_fasta = ">".$ID."\n".$nseq;
			open(my $rfh, ">", $rfile) or die;
			print $rfh $each_fasta;
			close $rfh;
			push(@SID, $ID);
		}
		
		$seq = "";
		$ID = $line;
		$ID =~ s/\>//;
		$cnt++;
	}
	else{
		if($line){
			$seq .= $line;
		}
	}
}
close $fh;

unless($cnt == 0){
	my $rfile = $file;
	if($rfile =~ /\.fasta/){
		$rfile =~ s/\.fasta//;
	}
	elsif($rfile =~ /\.fa/){
		$rfile =~ s/\.fa//;
	}
	
	if($ID =~ /\s/){
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
	}
	if($ID =~ /_/){
		my @tmp = split(/_/, $ID);
		$nrpref->{$tmp[0]} = 1;
	}
	
	$rfile = "./$rdir/".$ID.".fasta";
	
	my $len = length($seq);
	my $d = $len / $by;
	my $nseq = "";
	for(my $i = 0; $i < $d; $i++){
		my $p0 = $i * $by;
		if(($p0 + $by) < $len){
			$nseq .= substr($seq, $p0, $by)."\n";
		}
		else{
			$nseq .= substr($seq, $p0)."\n";
		}
	}
	
	my $each_fasta = ">".$ID."\n".$nseq;
	open(my $rfh, ">", $rfile) or die;
	print $rfh $each_fasta;
	close $rfh;
	push(@SID, $ID);
}

return \@SID;
}


#----------------------------------------------------------
sub Rm{
my $file = shift;

if($file && -e $file){
	system("rm $file");
}

}


#----------------------------------------------------------
sub Get_SAMheader{
my ($sam, $rsamdir, $rfile) = @_;

my $file = "_tmp_sam_header_";
if($sam =~ /\.gz/){
	system("zcat $sam | head -1000 > $file 2> /dev/null");
}
else{
	system("cat $sam | head -1000 > $file 2> /dev/null");
}

if(-e $file){
	open(my $fh, "<", $file) or die;
	my $header = "";
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line){
			next;
		}
		
		$header .= $line."\n";
		
		if($line =~ /\@PG/ || $line =~ /CL\:/){
			last;
		}
	}
	close $fh;
	
	system("rm $file");
	
	if($header){
		open(my $rfh, ">", $rfile);
		print $rfh $header;
		close $rfh;
		
		system("gzip $rfile");
		my $rgz = $rfile.".gz";
		return $rgz;
	}
}

return 'null';
}


#----------------------------------------------------------
sub SAM2BAM_batch{
my ($rsamdir, $SAM, $BAM, $j, $sid, $bin_samtools, $header_sam, $mapqsam_prefix) = @_;

my $numf = @{$SAM};
$header_sam =~ s/\.\/$rsamdir\///;
print " - thread [$j] : [$sid] with [$numf] sam files...\n";

my $cmd = "cd $rsamdir\n";
for(my $i = 0; $i < $numf; $i++){
	my $sam = $SAM->[$i];
	my $bam = $BAM->[$i];
	$sam =~ s/\.\/$rsamdir\///;
	$bam =~ s/\.\/$rsamdir\///;
	
	my $sample = $sam;
	$sample =~ s/\.sam\.gz//;
	$sample =~ s/\.sam//;
	my $each_core = 1;
	
	$cmd .= "zcat $header_sam $sam | $bin_samtools view -bS > $bam -@ $each_core\n";
	$cmd .= "$bin_samtools sort -T $sample -@ $each_core -o $bam $bam\n";
	$cmd .= "$bin_samtools index $bam\n";
}

my $sh = "./$rsamdir/_sam2bam_".$sid."_".$mapqsam_prefix.".sh";
open(my $rfh, ">", $sh);
print $rfh $cmd;
close $rfh;

my $err = 0;
if(system("bash $sh > /dev/null 2>&1") != 0){
	print "! thread [$j] : sam2bam failed for [$sid]...\n";
	$err++;
}
else{
	system("rm $sh");
}

return $err;
}


#----------------------------------------------------------
sub Read_covinfo{
my $file = shift;
my $hash = shift;
my $sid = shift;
my $seqlen = shift;
my $default_exceptional_endlen = shift;

my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or return "";
}
else{
	open($fh, "<", $file) or return "";
}

my $r = "";
my $nrwl = {};
my $numbp = 0;
my $sum_depth = 0;
my $max_depth = 0;
my $min_depth = 10000000000;
my $prev_span0;
my $prev_span1;
my $rl = "";

while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line || $line =~ /span_pos0\tspan_pos1/){
		next;
	}
	
	#	seqID	tpos0	tpos1	cpos0	cpos1	span_pos0	span_pos1	num	sum_depth	average_depth	max_depth	min_depth
	#	Enrei400T2T_chr01	1	1050000	1	1000000	6	1050000	999995	87303009	87.30344552	136	1
	#	Enrei400T2T_chr01	950000	2050000	1000000	2000000	950000	2050000	1000001	87292469	87.29238171	104	68
	#	Enrei400T2T_chr01	1950000	3050000	2000000	3000000	1950000	3050000	1000001	84455281	84.45519654	105	57
	
	my @A = split(/\t/, $line);
	if($A[0] ne $sid){
		next;
	}
	
#	$numbp += $A[7];
	$numbp += $A[6] - $A[5] + 1;
	$sum_depth += $A[8];
	if($max_depth < $A[10]){
		$max_depth = $A[10];
	}
	if($min_depth > $A[11]){
		$min_depth = $A[11];
	}
	
	if($A[5] < $A[3]){
		$A[5] = $A[3];
	}
	if($A[6] > $A[4]){
		$A[6] = $A[4];
	}
	my $each_span0 = $A[5];
	my $each_span1 = $A[6];
	
	if(! $prev_span0){
		$prev_span0 = $each_span0;
	}
	if($prev_span1){
		if($each_span0 == $prev_span1){
			$prev_span1 = $each_span1;
			next;
		}
		else{
			my $avr_depth = "-";
			my $cov_span = "-";
			if($prev_span1 - $prev_span0 > 0){
				$cov_span = $prev_span1 - $prev_span0 + 1;
				$avr_depth = $sum_depth / $cov_span;
			}
			if(! $max_depth){
				$max_depth = "-";
			}
			if($min_depth == 10000000000){
				$min_depth = "-";
			}
			$rl .= $prev_span0."\t".$prev_span1."\t".$cov_span."\t".$sum_depth."\t".$avr_depth."\t".$max_depth."\t".$min_depth."\n";
			
			$numbp = 0;
			$sum_depth = 0;
			$max_depth = 0;
			$min_depth = 10000000000;
			$prev_span0 = $each_span0;
			$prev_span1 = $each_span1;
		}
	}
	else{
		$prev_span1 = $each_span1;
	}
}
close $fh;

if($prev_span1 && $prev_span1){
	my $avr_depth = "-";
	my $cov_span = "-";
	if($prev_span1 - $prev_span0 > 0){
		$cov_span = $prev_span1 - $prev_span0 + 1;
		$avr_depth = $sum_depth / $cov_span;
	}
	if(! $max_depth){
		$max_depth = "-";
	}
	if($min_depth == 10000000000){
		$min_depth = "-";
	}
	$rl .= $prev_span0."\t".$prev_span1."\t".$cov_span."\t".$sum_depth."\t".$avr_depth."\t".$max_depth."\t".$min_depth."\n";
}

my @modL = split(/\n/, $rl);

foreach my $line (@modL){
	my @A = split(/\t/, $line);
	
	my @ADDs;
	my $alncov_ratio = 0;
	my $judge_5telom = "-";
	my $judge_3telom = "-";
	my $remain_5telom = "-";
	my $remain_3telom = "-";
	
	my $exceptional_5end = $default_exceptional_endlen;
	my $exceptional_3end = $default_exceptional_endlen;
	
	if($hash->{$sid}){
		if($hash->{$sid}{telom5pos0} =~ /\d/ && $hash->{$sid}{telom5pos1} =~ /\d/ && $hash->{$sid}{telom5pos0} !~ /\D/ && $hash->{$sid}{telom5pos1} !~ /\D/ ){
			$exceptional_5end = abs($hash->{$sid}{telom5pos0} - $hash->{$sid}{telom5pos1}) + int($default_exceptional_endlen / 2);
		}
		if($hash->{$sid}{telom3pos0} =~ /\d/ && $hash->{$sid}{telom3pos1} =~ /\d/ && $hash->{$sid}{telom3pos0} !~ /\D/ && $hash->{$sid}{telom3pos1} !~ /\D/ ){
			$exceptional_3end = abs($hash->{$sid}{telom3pos0} - $hash->{$sid}{telom3pos1}) + int($default_exceptional_endlen / 2);
		}
	}
	my $mod_endpos = $seqlen - $exceptional_3end;
	
	if($hash->{$sid} && $A[2] !~ /\D/ && $A[2] !~ /\d/){
		push(@ADDs, $hash->{$sid}{telom5pos0});
		push(@ADDs, $hash->{$sid}{telom5pos1});
		push(@ADDs, $hash->{$sid}{telom3pos0});
		push(@ADDs, $hash->{$sid}{telom3pos1});
		
		my $mod_seqlen = $seqlen;
		if($A[0] <= $exceptional_5end){
			$mod_seqlen -= $exceptional_5end;
		}
		if($A[1] >= ($seqlen - $exceptional_3end) ){
			$mod_seqlen -= $exceptional_3end;
		}
#		$alncov_ratio = $A[2] / $mod_seqlen * 100;
		$alncov_ratio = $A[2] / $seqlen * 100;
		
		if($alncov_ratio > 100){
			$alncov_ratio = 100;
		}
		
		if($hash->{$sid}{telom5pos0} ne '-' && $hash->{$sid}{telom5pos1} ne '-' && $hash->{$sid}{telom5pos0} <= $A[0] && $A[0] <= $hash->{$sid}{telom5pos1}){
			$judge_5telom = "yes";
			$remain_5telom = $hash->{$sid}{telom5pos1} - $A[0] + 1;
		}
		if($hash->{$sid}{telom3pos0} ne '-' && $hash->{$sid}{telom3pos1} ne '-' && $hash->{$sid}{telom3pos0} <= $A[1] && $A[1] <= $hash->{$sid}{telom3pos1}){
			$judge_3telom = "yes";
			$remain_3telom = $A[1] - $hash->{$sid}{telom3pos0} + 1;
		}
		push(@ADDs, $judge_5telom);
		push(@ADDs, $remain_5telom);
		push(@ADDs, $judge_3telom);
		push(@ADDs, $remain_3telom);
	}
	else{
		push(@ADDs, "-");
		push(@ADDs, "-");
		push(@ADDs, "-");
		push(@ADDs, "-");
		push(@ADDs, "-");
		push(@ADDs, "-");
		push(@ADDs, "-");
		push(@ADDs, "-");
	}
	
	if(! $nrwl->{$sid}){
		$r .= $sid."\t".$seqlen."\t".$line."\t".$alncov_ratio."\t".join("\t", @ADDs)."\n";
	}
	else{
		$r .= $sid."\t-\t".$line."\t".$alncov_ratio."\t".join("\t", @ADDs)."\n";
	}
}

return $r;
}


#----------------------------------------------------------
sub Read_telomstat{
my $file = shift;

my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $hash = {};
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

return $hash;
}


#----------------------------------------------------------
sub Collect_spanDP_cumpos{
my ($hash, $file, $sid, $cumlen) = @_;

if(-e $file){
	#print " - reading [$sid]...\n";
	my $fh;
	if($file =~ /\.gz/){
		open($fh, "gzip -dc $file |") or return $hash;
	}
	else{
		open($fh, "<", $file) or return $hash;
	}

	#	seqID	tpos0	tpos1	cpos0	cpos1	span0	span1	sum_depth
	#	Enrei400T2T_chr01	1	1050000	1	1000000	100000	200000	10150092
	#	Enrei400T2T_chr01	1	1050000	1	1000000	200000	300000	9653230
	#	Enrei400T2T_chr01	1	1050000	1	1000000	300000	400000	9003750

	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /span0\tspan1/){
			next;
		}
		my @A = split(/\t/, $line);
#		print " $A[0] $A[5] $A[6] $A[7]\n";
#		sleep(1);
		my $cumbp = $A[5] + $cumlen;
		$hash->{$cumbp}{pos1} = $A[6] + $cumlen;
		$hash->{$cumbp}{$sid}{data} += $A[7];
	}
	close $fh;
}

return $hash;
}


#----------------------------------------------------------
sub Collect_spanDP{
my ($hash, $file, $sid) = @_;

if(-e $file){
#	print " - reading [$file]...\n";
	my $fh;
	if($file =~ /\.gz/){
		open($fh, "gzip -dc $file |") or return $hash;
	}
	else{
		open($fh, "<", $file) or return $hash;
	}

	#	seqID	tpos0	tpos1	cpos0	cpos1	span0	span1	sum_depth
	#	Enrei400T2T_chr01	1	1050000	1	1000000	100000	200000	10150092
	#	Enrei400T2T_chr01	1	1050000	1	1000000	200000	300000	9653230
	#	Enrei400T2T_chr01	1	1050000	1	1000000	300000	400000	9003750

	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /span0\tspan1/){
			next;
		}
		my @A = split(/\t/, $line);
#		print " $A[0] $A[5] $A[6] $A[7]\n";
#		sleep(1);
		$hash->{$A[5]}{pos1} = $A[6];
		$hash->{$A[5]}{$sid}{data} += $A[7];
	}
	close $fh;
}

return $hash;
}


#----------------------------------------------------------
sub SplitSAM{
my ($dbfasta, $sam, $softclip_th, $mapq_th, $readlen_th, $sid, $rsamdir, $MAPQ, $j, $e2eth) = @_;

my $fh;
if($sam =~ /\.gz/){
	open($fh, " gzip -dc $sam |") or die;
}
else{
	open($fh, "<", $sam) or die;
}

foreach my $mqth (@{$MAPQ}){
	print " - thread [$j] : [$sid] [$mqth] ...\n";
}

my $hash = {};
my $cnt = 0;
my $seg = 100;
my $add = $seg;
my $seqlen = 0;
my $cnt_read = 0;
my $cnt_mapped = 0;
my $cnt_unmapped = 0;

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
	elsif($A[2] ne $sid){
		next;
	}
	elsif($A[1] eq '4'){
		next;
	}
	
	if($A[1] eq '0' || $A[1] eq '16'){
		$cnt_read++;
		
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
		
		my $judge0 = "false";
		if($softclip_th ne 'null'){
			if($A[4] >= $mapq_th && $soft_clip_5 < $softclip_th && $soft_clip_3 < $softclip_th && $readlen >= $readlen_th){
				$judge0 = "true";
				$seqlen += length($A[9]); 
			}
		}
		else{
			if($A[4] >= $mapq_th && $readlen >= $readlen_th){
				$judge0 = "true";
				$seqlen += length($A[9]); 
			}
		}
		
		if($judge0 eq 'false'){
			$cnt_unmapped++;
			next;
		}
		$cnt_mapped++;
		
		my $judge = "end2end";
		if($ratio < $e2eth){
			$judge = "no";
		}
		
		foreach my $mqth (@{$MAPQ}){
			if($mqth =~ /\D/){
				next;
			}
			else{
				if($A[4] >= $mqth){
					if($judge eq 'end2end'){
						$hash->{$mqth}{$judge} .= $line."\n";
					}
					$hash->{$mqth}{all} .= $line."\n";
					$hash->{$mqth}{seqlen} += length($A[9]);
					$hash->{$mqth}{cnt_mapped} += 1;
				}
			}
		}
		$cnt++;
		
		if($cnt == $seg){
			foreach my $mqth (@{$MAPQ}){
				if($mqth =~ /\D/){
					next;
				}
				else{
					if($hash->{$mqth}{end2end}){
						if($mqth >= 60){
							my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
							open(my $rfh, "| gzip >> $rf0");
							print $rfh $hash->{$mqth}{end2end};
							close $rfh;
							$hash->{$mqth}{end2end} = "";
						}
						else{
							$hash->{$mqth}{end2end} = "";
						}
					}
					if($hash->{$mqth}{all}){
						my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
						open(my $rfh, "| gzip >> $rf0");
						print $rfh $hash->{$mqth}{all};
						close $rfh;
						$hash->{$mqth}{all} = "";
					}
				}
			}
			$seg += $add;
		}
	}
}
close $fh;

foreach my $mqth (@{$MAPQ}){
	if($mqth =~ /\D/){
		next;
	}
	else{
		if($hash->{$mqth}{end2end}){
			if($mqth >= 60){
				my $rf0 = "./$rsamdir/end2end_".$mqth."_".$sid.".sam.gz";
				open(my $rfh, "| gzip >> $rf0");
				print $rfh $hash->{$mqth}{end2end};
				close $rfh;
				$hash->{$mqth}{end2end} = "";
			}
			else{
				$hash->{$mqth}{end2end} = "";
			}
		}
		if($hash->{$mqth}{all}){
			my $rf0 = "./$rsamdir/align_".$mqth."_".$sid.".sam.gz";
			open(my $rfh, "| gzip >> $rf0");
			print $rfh $hash->{$mqth}{all};
			close $rfh;
			$hash->{$mqth}{all} = "";
		}
	}
}

my $mapped_pcnt = 0;
my $unmapped_pcnt = 0;
if($cnt_read > 0){
	$mapped_pcnt = sprintf("%.1f", $cnt_mapped / $cnt_read * 100);
	$unmapped_pcnt = sprintf("%.1f", $cnt_unmapped / $cnt_read * 100);
}
$seqlen = sprintf("%.0f", $seqlen / 1000000);

my $logstat = "";
#$logstat .= "! total read      = [$cnt_read]\n";
#$logstat .= "! aligned         = [$cnt_mapped ($mapped_pcnt \%)]\n";
#$logstat .= "! unmapped        = [$cnt_unmapped ($unmapped_pcnt \%)]\n";
#$logstat .= "! total length    = [$seqlen] Mb\n";
#$logstat .= "\n";

#print "! thread [$j] : [$sid] | $cnt_mapped ($mapped_pcnt \%) aligned\n";
#print "! thread [$j] : [$sid] | $cnt_mapped ($seqlen Mb) aligned\n";

foreach my $mqth (@{$MAPQ}){
	if(defined $hash->{$mqth}{seqlen}){
		my $seqlen_each = sprintf("%.0f", $hash->{$mqth}{seqlen} / 1000000);
		print "! thread [$j] : [$sid] [$mqth] | $hash->{$mqth}{cnt_mapped} ($seqlen_each Mb) aligned\n";
	}
}

if($cnt_read > 0){
	my $logf = "log_stat_alignment.tsv";
	if(! -e $logf){
		$logstat = "reference\tseqID\tnum read\tread Mb\tcnt_aligned\tpcnt_aligned\tcnt_unmapped\tpcnt_unmapped\n";
		$logstat .= $dbfasta."\t".$sid."\t".$cnt_read."\t".$seqlen."\t".$cnt_mapped."\t".$mapped_pcnt."\t".$cnt_unmapped."\t".$unmapped_pcnt."\n";
		
		open(my $lfh, ">", $logf);
		print $lfh $logstat;
		close $lfh;
	}
	else{
		$logstat = $dbfasta."\t".$sid."\t".$cnt_read."\t".$seqlen."\t".$cnt_mapped."\t".$mapped_pcnt."\t".$cnt_unmapped."\t".$unmapped_pcnt."\n";
		
		open(my $lfh, ">>", $logf);
		print $lfh $logstat;
		close $lfh;
	}
}

}


#----------------------------------------------------------
sub SAM2depth_batch2{
my ($src_statdepth2, $bam, $sid, $rdir, $rfqgz, $seqlen, $rf0, $rf1, $rf2, $asfile, $j, $winsize, $sh, $mqth, $s1s2_th, $default_exceptional_endlen) = @_;

my $cmd = "perl $src_statdepth2 $bam $sid $rdir $rfqgz $seqlen $rf0 $rf1 $rf2 $asfile $j $winsize $mqth $s1s2_th $default_exceptional_endlen";
open(my $rfh, ">", $sh);
print $rfh $cmd;
close $rfh;

my $err = 0;
if(system($cmd) != 0){
	$err++;
}
else{
	system("rm $sh");
}

return $err;
}


#----------------------------------------------------------
sub SAM2depth_batch{
my ($src_statdepth, $sam, $sid, $rdir, $rfqgz, $seqlen, $rf0, $rf1, $rf2, $asfile, $j, $winsize, $sh) = @_;

my $cmd = "perl $src_statdepth $sam $sid $rdir $rfqgz $seqlen $rf0 $rf1 $rf2 $asfile $j $winsize";
open(my $rfh, ">", $sh);
print $rfh $cmd;
close $rfh;

my $err = 0;
if(system($cmd) != 0){
	$err++;
}
else{
	system("rm $sh");
}

return $err;
}


#----------------------------------------------------------
sub Adjust_CPUthread{
my ($core, $mqth, $rsamdir, $mem_gb, $swap_gb) = @_;

my $tmp_du = "_tmp_dusam_";
my $cmd = "";
if($mqth !~ /e2e/){
	$cmd = "du -hs ./$rsamdir/align_".$mqth."_*.sam.gz > $tmp_du";
}
else{
	$mqth =~ s/e2e//;
	$cmd = "du -hs ./$rsamdir/end2end_".$mqth."_*.sam.gz > $tmp_du";
}

print "! cmd = [$cmd]\n";
if(system($cmd) != 0){
	print "! unable to obtain file size info...\n";
	die;
}

my $sumgb = 0;
my $numf = 0;
if(-e $tmp_du){
	open(my $fh, "<", $tmp_du) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		if(! $line || $line =~ /_chloro/ || $line =~ /_mitoch/){
			next;
		}
		my @A = split(/\s/, $line);
		if($A[0]){
			if($A[0] =~ /G/){
				$A[0] =~ s/G//;
			}
			elsif($A[0] =~ /M/){
				$A[0] =~ s/M//;
				$A[0] = $A[0] / 1000;
			}
			elsif($A[0] =~ /K/){
				$A[0] =~ s/K//;
				$A[0] = $A[0] / 1000000;
			}
			if($A[0] =~ /\d/){
				$sumgb += $A[0];
				$numf++;
			}
		}
	}
	close $fh;
	
	system("rm $tmp_du");
}
else{
	print "! missing $tmp_du ...\n";
	die;
}

print "! total [$numf] sam.gz files with [$sumgb] Gbyte\n";
print "! RAM = [$mem_gb] Gb, Swap = [$swap_gb] Gb\n";

#my $core_stat = int( ($mem_gb + $swap_gb / 3) / ($sumgb * 2.3));
my $core_stat = int( ($mem_gb + $swap_gb / 7) / ($sumgb * 2.3));
if($core_stat > $core){
	$core_stat =  $core;
}
if($core_stat != $core){
	print "! CPU threads : [$core] -> [$core_stat]\n";
}

return $core_stat;
}


#----------------------------------------------------------
sub Get_raminfo{

open my $fh, '<', '/proc/meminfo' or die $!;
my $mem_gb = 0;
my $swap_gb = 0;
while (<$fh>) {
	if (/^MemTotal:\s+(\d+)\s+kB/) {
		my $mem_kb = $1;
		my $mem_mb = int($mem_kb / 1024);
		$mem_gb = sprintf("%.0f", $mem_mb / 1024);
	}
	elsif (/^SwapTotal:\s+(\d+)\s+kB/) {
		my $mem_kb = $1;
		my $mem_mb = int($mem_kb / 1024);
		$swap_gb = sprintf("%.0f", $mem_mb / 1024);
	}
}
close $fh;

return ($mem_gb, $swap_gb);
}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;
my $v = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	if(! $v){
		print "! output [$file]\n";
	}
}

}


#----------------------------------------------------------
sub Read_fai{
my $file = shift;

#print "! reading index [$file]...\n";
my $fh;
if($file =~ /\.gz/){
	open($fh, "gzip -dc $file |") or die;
}
else{
	open($fh, "<", $file) or die;
}

my $AoA = [];
my $hash = {};
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	if(! $line){
		next;
	}
	my @A = split(/\t/, $line);
	push(@{$AoA}, \@A);
	$hash->{$A[0]} = $A[1];
}
close $fh;

return ($AoA, $hash);
}


#----------------------------------------------------------
sub File_select{
my $kw = shift;
my $str = shift;

my @files2;
my $q1;
my @files = glob("*");

foreach my $file (@files){
	if($file =~ /$kw/){
		unless($file =~ /\.pl/ || $file =~ /\~/ || $file =~ /vcf\.idx/ || $file =~ /\.fai/ || $file =~ /\.bai/ || $file =~ /Stats_/){
			push(@files2, $file);
		}
	}
}

print "--------------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "--------------------------------------------------------------------------\n";

RET:{
	my $RET = 1;
}

unless($q1){
	print "Select $str: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}
elsif($q1 =~ /[a-z]/i){
	goto RET;
}

if(! $files2[$q1]){
	goto RET;
}
print "! [$files2[$q1]]\n";

return $files2[$q1];
}


#-----------------------------------------------------------
sub Num2Month{
my $mon = shift;

if($mon == 0){$mon = "Jan";}
elsif($mon == 1){$mon = "Feb";}
elsif($mon == 2){$mon = "Mar";}
elsif($mon == 3){$mon = "Apr";}
elsif($mon == 4){$mon = "May";}
elsif($mon == 5){$mon = "Jun";}
elsif($mon == 6){$mon = "Jul";}
elsif($mon == 7){$mon = "Aug";}
elsif($mon == 8){$mon = "Sep";}
elsif($mon == 9){$mon = "Oct";}
elsif($mon == 10){$mon = "Nov";}
elsif($mon == 11){$mon = "Dec";}

return $mon;
}


#---------------------------------------------------------------------
sub Search_singularity_app{
my ($hbinpath, $path_sif, $app, $wpath, $host, $HOME, $user) = @_;

my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}

my $cmd = "which singularity > $tmp 2>&1";
system($cmd);

open(my $fh, "<", $tmp);
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line){
		my @A = split(/\//, $line);
		my $numA = @A;
		if($A[$numA - 1] eq 'singularity'){
#			print " [singularity] = [$line] <OK>\n";
			$hbinpath->{singularity} = $line;
			last;
		}
	}
}
close $fh;
system("rm $tmp");

if(! $hbinpath->{singularity} || ! -e $hbinpath->{singularity}){
	print " NOT found [singularity], please check PATH\n";
	$hbinpath->{err} += 1;
}
else{
	$cmd = "";
	if($app eq 'vg'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app version > $tmp 2>&1";
	}
	elsif($app eq 'bowtie2' || $app eq 'gatk' || $app eq 'hisat2' || $app eq 'stringtie' || $app eq 'minimap2' || $app eq 'sniffles'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app --version > $tmp 2>&1";
	}
	elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app --version | grep $app > $tmp 2>&1";
	}
	elsif($app eq 'gffread' || $app eq 'hisat2_extract_splice_sites.py'){
		$cmd = "LC_ALL=C singularity exec $path_sif $app -h > $tmp 2>&1";
	}
	elsif($app =~ /\.jar/){
		$cmd = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app > $tmp 2>&1";
	}
	
	if($cmd){
		system($cmd);
		
		my $app_judge = "false";
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			if(! $line){
				next;
			}
			
			if($app eq 'vg' && $line =~ /vg version/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'java' && $line =~ /openjdk /){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gatk' && $line =~ /The Genome Analysis Toolkit /){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'bowtie2' && $line =~ /bowtie2-align-s version/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif bowtie2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec $path_sif bowtie2-build";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec --bind /media $path_sif bowtie2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{bt2build} = "LC_ALL=C singularity exec $path_sif bowtie2-build";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2' && $app ne 'hisat2_extract_splice_sites.py' && $line =~ /hisat2-align-s version/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif hisat2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec $path_sif hisat2-build";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec --bind /media $path_sif hisat2-build";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
						$hbinpath->{ht2build} = "LC_ALL=C singularity exec $path_sif hisat2-build";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'stringtie' && $line =~ /2.2.2/){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'minimap2' || $app eq 'sniffles'){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2_extract_splice_sites.py' && $line =~ /USAGE/i){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gffread' && $line =~ /USAGE/i){
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app} = "LC_ALL=C singularity exec --bind /media $path_sif $app";
					}
					else{
						$hbinpath->{$app} = "LC_ALL=C singularity exec $path_sif $app";
					}
				}
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app});
				$hbinpath->{$app} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /\.jar/ && $line =~ /USAGE/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-0\.38\.jar//;
				$app_prefix =~ s/\.jar//;
				
				if($host eq 'shiho_gsc'){
					if($wpath =~ /\/data2\//){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /$WD[1]/$WD[2] $path_sif java -jar /usr/local/bin/$app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app";
					}
				}
				else{
					if($wpath =~ /\/media/){
						my @WD = split(/\//, $wpath);
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec --bind /media $path_sif java -jar /usr/local/bin/$app";
					}
					else{
						$hbinpath->{$app_prefix} = "LC_ALL=C singularity exec $path_sif java -jar /usr/local/bin/$app";
					}
				}
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
		}
		close $fh;
		system("rm $tmp");
		
		if($app_judge eq 'false'){
			print " NOT found [$app], please check PATH\n";
			$hbinpath->{err} += 1;
		}
	}
	else{
		print " NOT found [$app], please check PATH\n";
		$hbinpath->{err} += 1;
	}
}

return $hbinpath;
}


#---------------------------------------------------------------------
sub Search_app2{
my ($hbin, $script_path, $HOME, $xp_wrapper, $user) = @_;

my @APP = keys(%{$hbin});
@APP = sort {$a cmp $b} @APP;
my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}

if($xp_wrapper == 0){
	print "! checking PATH of required programs...\n";
}

my $hash = {};
my $happ = {};
foreach my $app (@APP){
	my $Bin = $hbin->{$app};
	foreach my $bin (@{$Bin}){
		system("find $script_path | grep $bin | grep -v '4.1.8' > $tmp");
#		if(-e "$HOME/miniconda3/bin"){
#			system("find $HOME/miniconda3/bin | grep $bin >> $tmp");
#		}
		if($app =~ /container_/ && ! -e $bin){
			if(-d "/data2/Soybean_genome/container_sif" && $script_path =~ /Soybean_genome/){
				system("find /data2/Soybean_genome/container_sif/$bin >> $tmp");
			}
			elsif(-d "/data2/Cucurbits_genome/container_sif" && $script_path =~ /Cucurbits_genome/){
				system("find /data2/Cucurbits_genome/container_sif/$bin >> $tmp");
			}
			elsif(-d "/media/localcache/singularity"){
				system("find /media/localcache/singularity/$bin >> $tmp");
			}
			elsif(-d "$script_path/singularity"){
				system("find $script_path/singularity/$bin >> $tmp");
			}
		}
		open(my $fh, "<", $tmp);
		while(my $line = <$fh>){
			$line =~ s/\n//;
			$line =~ s/\r//;
			
			if($line){
				my @A = split(/\//, $line);
				my $numA = @A;
				if($A[$numA - 1] eq $bin){
					$hash->{$bin} = $line;
					last;
				}
			}
		}
		close $fh;
		system("rm $tmp");
		
		if(! $hash->{$bin} || ! -e $hash->{$bin}){
			system("which $bin > $tmp");
			open(my $fh, "<", $tmp);
			while(my $line = <$fh>){
				$line =~ s/\n//;
				$line =~ s/\r//;
				
				if($line && $line =~ /$bin/i){
					$hash->{$bin} = $line;
					last;
				}
			}
			close $fh;
			system("rm $tmp");
		}
	}
	
	foreach my $bin (@{$Bin}){
		if($hash->{$bin} && -e $hash->{$bin}){
			if($bin !~ /bowtie2/ && $bin !~ /samtools/ && $bin !~ /gatk/){
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
			elsif($bin =~ /custom/){
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
			}
			elsif($bin =~ /bowtie2/){
				my $testcmd = "$hash->{$bin} --version > $tmp";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /bowtie2-align-s version /i){
						my @tmp2 = split(/bowtie2-align-s version /, $line);
						my @tmp3 = split(/\./, $tmp2[1]);
						$appver = shift(@tmp3);
						$appver .= ".".join("", @tmp3);
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				my @F = split(/\//, $hash->{$bin});
				my $numF = @F;
				$F[$numF - 1] = "bowtie2-build";
				$happ->{bt2build} = join("/", @F);
				unless(-e $happ->{bt2build}){
					$happ->{bt2build} = "bowtie2-build";
				}
				
				if($appver < 2.34){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver2.34 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
			elsif($bin =~ /samtools/){
				my $testcmd = "$hash->{$bin} --version > $tmp 2>&1";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /samtools /i){
						my @tmp2 = split(/samtools /, $line);
						$appver = $tmp2[1];
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				my @tmp = split(/\./, $appver);
				my $ntmp = @tmp;
				my @tmp2;
				for(my $i = 0; $i <= 1; $i++){
					push(@tmp2, $tmp[$i]);
				}
				$appver = join(".", @tmp2);
				
				if($appver < 1.10){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver1.10 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
			elsif($bin =~ /gatk/){
				my $testcmd1 = "$hash->{$bin} --version > $tmp 2>&1";
				my $tmp_bin = $hash->{$bin};
				$tmp_bin =~ s/gatk-4.6.1.0\/gatk/gatk-4.6.1.0\/gatk-package-4.6.1.0-local.jar/;
				my $testcmd2 = "$HOME/miniconda3/bin/java -jar $tmp_bin --version >> $tmp 2>&1";
				system($testcmd1);
				system($testcmd2);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($line && $line =~ /The Genome Analysis Toolkit/i){
						my @tmp2 = split(/v/, $line);
						my @tmp3 = split(/\./, $tmp2[1]);
						$appver = shift(@tmp3);
						$appver .= ".".join("", @tmp3);
					}
				}
				close $fh;
				system("rm $tmp");
				
				if($appver < 4.1){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use ver4.1 or later\n";
					}
					$hash->{err} += 1;
				}
				else{
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] <OK> (version $appver)\n";
					}
					$happ->{$app} = $hash->{$bin};
				}
			}
		}
		else{
			print " NOT found [$bin], please check PATH\n";
			$happ->{err} += 1;
		}
	}
}

return $happ;
}


#----------------------------------------------------------
sub File_select_multi{
my $kw = shift;
my $str = shift;

my @files2;
my $q1;

my @files = glob("*");

foreach my $file (@files){
	if($file =~ /$kw/){
		unless($file =~ /\.pl/ || $file =~ /\~/ || $file =~ /\.csv/ || $file =~ /\.fai/ || $file =~ /Stats_/){
			push(@files2, $file);
		}
	}
}

print "--------------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "--------------------------------------------------------------------------\n";

unless($q1){
	print "Select $str file (0,1,4 or all): ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}
elsif($q1 =~ /a/i){
	$q1 = "all";
}

my $file_str = "";
if($q1 eq 'all'){
	print "[all]\n";
	$file_str = join(",", @files2);
}
elsif($q1 =~ /-/){
	my @nums = split(/-/, $q1);
	if(defined $nums[0] && defined $nums[1]){
		my @tmp;
		for(my $i = $nums[0]; $i <= $nums[1]; $i++){
			if($files2[$i]){
				print "[$files2[$i]]\n";
				push(@tmp, $files2[$i]);
			}
		}
		$file_str = join(",", @tmp);
	}
	else{
		print "[all]\n";
		$file_str = join(",", @files2);
	}
}
else{
	my @nums = split(/,/, $q1);
	my @tmp;
	foreach my $n (@nums){
		print "[$files2[$n]]\n";
		push(@tmp, $files2[$n]);
	}
	$file_str = join(",", @tmp);
}

return $file_str;
}


