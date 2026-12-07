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
$version .= "Medaka_Lnx.pl, version 1.01\n";
$version .= "last update: [2025\/12\/20]\n";

print "$version";

#-------------------------------------------------------------------------------

my $fasta = shift;
my $fastq = shift;
my $alnmode = shift;
my $mapq_th = shift;
my $s1s2_th = shift;
my $qual_th = shift;
my $only_snp_shortindel = shift;
my $iter = shift;
my $core = shift;
my $check = shift;
my $nohup = shift;
my $eaddr = shift;
my $out = shift;
my $timestamp = shift;

$iter = 1;		# 複数回はあまり意味が無いかも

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
$hbin->{Medaka_split_batch}[0] = "Medaka_split_batch.pl";
$hbin->{Polish_ONTcontig_sub3}[0] = "Polish_ONTcontig_sub3.pl";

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
unless($fasta){
	$fasta = File_select(".fa", "genome fasta", ".fai", ".fastq");
}

unless($fastq){
	$fastq = File_select(".fastq", "nanopore read", ".fai", ".fasta");
}

unless($nohup){
	unless(defined $alnmode){
		print "\n----------------------------------------------------------------------\n";
		print "minimap2 mode : [0] -a -uf -k21 -A 2 -B 4 -O 4,24 -E 2,1 (default)\n";
		print "                [1] -ax map-ont\n";
		print "----------------------------------------------------------------------\n";
		print "select option (default 0): ";
		$alnmode = <STDIN>;
		$alnmode =~ s/\n//;
		$alnmode =~ s/\r//;
		unless($alnmode){
			$alnmode = 0;
		}
		unless($alnmode =~ /[0-9]/){
			if($alnmode =~ /[a-z]/i){
				print "! error: not numerous input [$alnmode]\n";
				goto END;
			}
		}
		print "! [$alnmode]\n";
	}
	
	unless($mapq_th){
		print "\nEnter minimap2 mapQ threshold (default 1): ";
		$mapq_th = <STDIN>;
		$mapq_th =~ s/\n//;
		$mapq_th =~ s/\r//;
		unless($mapq_th){
			$mapq_th = 1;
		}
		unless($mapq_th =~ /[0-9]/){
			if($mapq_th =~ /[a-z]/i){
				print "! error: not numerous input [$mapq_th]\n";
				goto END;
			}
		}
		print "! [$mapq_th]\n";
	}
	
	unless($s1s2_th){
		print "\nEnter thresholds for s1 - s2 difference to remove multimap (default 1, n=disable): ";
		$s1s2_th = <STDIN>;
		$s1s2_th =~ s/\n//;
		$s1s2_th =~ s/\r//;
		my $tester = "t".$s1s2_th;
		if($tester eq 't'){
			$s1s2_th = 1;
		}
		if($s1s2_th =~ /n/i){
			$s1s2_th = "n";
		}
		elsif($s1s2_th !~ /\d/){
			$s1s2_th = 1;
		}
		if($s1s2_th < 1){
			print "*caution : should not be <1 as multi-map alignments may wrongly correct sequences.\n";
		}
		print "! [$s1s2_th]\n";
	}
	
	unless($only_snp_shortindel){
		print "\nCorrect only SNP and short indels? (e.g. <=5 bp difference, Y/n): ";
		$only_snp_shortindel = <STDIN>;
		$only_snp_shortindel =~ s/\n//;
		$only_snp_shortindel =~ s/\r//;
		unless($only_snp_shortindel){
			$only_snp_shortindel = "y";
		}
		unless($only_snp_shortindel =~ /y/i || $only_snp_shortindel =~ /n/i){
			print "! error: [$only_snp_shortindel]\n";
			goto ICHECK;
		}
		print "! [$only_snp_shortindel]\n";
	}
	
#	if($only_snp_shortindel !~ /y/i){
		unless($qual_th){
			print "\nEnter vcf qual threshold to be corrected (default 10): ";
			$qual_th = <STDIN>;
			$qual_th =~ s/\n//;
			$qual_th =~ s/\r//;
			unless($qual_th){
				$qual_th = 10;
			}
			if($qual_th =~ /\D/){
				print "! error: not numerous input [$qual_th]\n";
				goto END;
			}
			print "! [$qual_th]\n";
		}
#	}
#	else{
#		$qual_th = "successive";
#	}
	
	unless($iter){
		print "\nEnter iteration number for pilon polish (default 3): ";
		$iter = <STDIN>;
		$iter =~ s/\n//;
		$iter =~ s/\r//;
		unless($iter){
			$iter = 3;
		}
		unless($iter =~ /[0-9]/){
			if($iter =~ /[a-z]/i){
				print "! error: not numerous input [$iter]\n";
				goto END;
			}
		}
		print "! [$iter]\n";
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
				goto RETURN;
			}
		}
		print "! [$core]\n";
	}
}

my $dir = $fasta;
if($dir =~ /\.fasta/){
	$dir =~ s/\.fasta//;
}
elsif($dir =~ /\.fa/){
	$dir =~ s/\.fa//;
}
#my @B = split(/\//, $bam);
#my $nB = @B;
#$dir .= "_".$B[$nB - 1];
#$dir =~ s/\.bam//;

if($iter > 1){
	if($qual_th =~ /suc/){
		$dir = "Medaka_".$dir."__mq-".$mapq_th."_s1s2-".$s1s2_th."_qual-suc_iter-".$iter;
	}
	else{
		$dir = "Medaka_".$dir."__mq-".$mapq_th."_s1s2-".$s1s2_th."_qual-".$qual_th."_iter-".$iter;
	}
}
else{
	$dir = "Medaka_".$dir."__mq-".$mapq_th."_s1s2-".$s1s2_th."_qual-".$qual_th;
}

$wpath = $wpath."/".$dir;
my $log_file = $wpath."/log.txt";

my $scoption_str = "-a -uf -k21 -A 2 -B 4 -O 4,24 -E 2,1";
if($alnmode eq '1'){
	$scoption_str = "-ax map-ont";
}

my $log;
$log .= "\n--------------------------------------------------------------------------\n";
$log .= "genome fasta        [$fasta]\n";
$log .= "nanopore fastq      [$fastq]\n";
$log .= "stringency          [$scoption_str]\n";
$log .= "mapq threshold      [$mapq_th]\n";
$log .= "s1 - s2 threshold   [$s1s2_th]\n";
#$log .= "vcf qual threshold  [$qual_th]\n";
$log .= "snp/indel only      [$only_snp_shortindel]\n";
$log .= "iteration           [$iter]\n";
$log .= "CPU thread          [$core]\n";
$log .= "outdir              [$dir]\n";
$log .= "nohup               [$nohup]\n";
$log .= "e-mail address      [$eaddr]\n";
$log .= "--------------------------------------------------------------------------\n";

print $log;

print "\n! cmd=[Medaka_Lnx.pl $fasta $fastq $alnmode $mapq_th $s1s2_th $qual_th $only_snp_shortindel $iter $core y n n]\n";

unless($check){
	print "\nOK? (Y/n): ";
	$check = <STDIN>;
	$check =~ s/\n//;
	$check =~ s/\r//;
	unless($check){
		$check = "y";
	}
}

if($check =~ /y/i){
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
	
	unless(-e $dir){
		system("mkdir $dir");
	}
	
	chdir $wpath;
	SAVE($log_file, $log);
	$log = "";
	
	if(! -e $fastq){
		system("ln -s ../$fastq ./");
	}
	
	#------------------------------------------------------//
	for(my $i = 0; $i < $iter; $i++){
		print "\niteration [$i]\n";
		$log .= "\niteration [$i]\n";
		my $pref = $fasta;
		if($pref =~ /\.fasta/){
			$pref =~ s/\.fasta//;
		}
		elsif($pref =~ /\.fa/){
			$pref =~ s/\.fa//;
		}
		
		my $wref = $i."_".$fasta;
		my $polished = $i."_".$pref."_polished";
		my $polished_fasta = $polished.".fasta";
		
		unless(-e $i){
			system("mkdir $i");
		}
		chdir $i;
		
		if(-e $polished_fasta){
			print "! [$polished_fasta] already exists, skip round [$i]...\n";
			chdir $wpath;
			next;
		}
		
		unless(-e $wref){
			my $cmd0;
			if($i == 0){
				$cmd0 = "ln -s ../../$fasta $wref";
			}
			else{
				my $prev = $i - 1;
				my $prev_fasta = "../".$prev."/".$prev."_".$pref."_polished.fasta";
				$cmd0 = "ln -s $prev_fasta $wref";
			}
			print "$cmd0\n";
			$log .= "$cmd0\n";
			system("$cmd0");
		}
		
		$pref = $i."_".$pref;
		
		unless(-e "$i.bam"){
#			if(-e "$i.sam"){
#				system("rm $i.sam");
#			}
			
			if(! -e "$i.sam"){
				print "! mapping reads [$fastq] to [$wref]...\n";
				my $cmd1 = "";
				if($alnmode eq '0'){
					$cmd1 = "$hbinpath->{minimap2} -a -uf -k21 -A 2 -B 4 -O 4,24 -E 2,1 --MD -p 1 -t $core $wref ../$fastq > $i.sam 2> log_minimap2";
				}
				else{
					$cmd1 = "$hbinpath->{minimap2} -ax map-ont --MD -p 1 -t $core $wref ../$fastq > $i.sam 2> log_minimap2";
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
			else{
				print "! [$i.sam] already present, skip minimap2...\n";
			}
			
			SAMpurge("$i.sam", $mapq_th, $s1s2_th, 1000, "null");
			
			my $score = $core;
			if($score > 32){
				$score = 32;
			}
			
			my $cmd3 = "$hbinpath->{samtools} view -bS -1 $i.sam > $i.bam -@ $score";
			my $cmd4 = "$hbinpath->{samtools} sort -T $i -@ $score -o $i.bam $i.bam";
#			my $cmd5 = "$hbinpath->{samtools} index $i.bam";
			
			print "$cmd3\n";
			$log .= "$cmd3\n";
			system("$cmd3");
			
			if(-e "$i.bam"){
				system("rm $i.sam");
			}
			
			print "$cmd4\n";
			$log .= "$cmd4\n";
			system("$cmd4");
#			print "$cmd5\n";
#			$log .= "$cmd5\n";
#			system("$cmd5");
		}
		else{
			print "! bam already exists [$i], skip alignment...\n";
			$log .= "! bam already exists [$i], skip alignment...\n";
		}
		
		my $tmp_dir = $i.".batch_tmp";
		unless(-e $polished_fasta){
			my $core_medaka = $core;
			if($core > 32){
				$core_medaka = 32;
			}
			
			my $qual_thtmp = $qual_th;
			if($qual_th eq 'successive'){
				$qual_thtmp = ($i + 1) * 10;
			}
			
			my $cmd6 = "$hbinpath->{Medaka_split_batch} $i.bam $wref $tmp_dir $polished_fasta $qual_thtmp $only_snp_shortindel $i $core_medaka pipe true n > log_medaka.txt";
			$log .= "$cmd6\n";
			print "! cmd=[$cmd6]\n";
			print "! log = [tail -f $wpath/$i/log_medaka.txt]\n";
			if(system($cmd6) != 0){
				print "! failed.\n";
				die;
			}
			else{
				print "! done.\n";
			}
			
	#		system("rm -R $tmp_dir/*.bam* > /dev/null 2>&1");
	#		system("rm -R $tmp_dir/_split*.fasta* > /dev/null 2>&1");
			system("rm -R $tmp_dir/_split*.vcf.backup* > /dev/null 2>&1");
	#		system("rm -R $tmp_dir/consensus_*.fasta > /dev/null 2>&1");
			
			my $tmp_polished = $tmp_dir."/".$polished_fasta;
			if(-e $tmp_polished){
				system("mv $tmp_polished $polished_fasta");
			}
			else{
				print "! error : batch execution of pilon failed. [$i], abort script.\n";
				goto F;
			}
		}
		else{
			print "! medaka output already exists [$i] [$polished] skipping...\n";
			$log .= "! medaka output already exists [$i] [$polished] skipping...\n";
		}
		
		chdir $wpath;
		ADD($log_file, $log);
	}
	#------------------------------------------------------//
	
	F:
	{
		my $F = 1;
	}
}

END:
{
	print "\nprocess finished.\n\n";
}

END2:
{
	my $END2 = 1;
}


################################################################################
#-------------------------------------------------------------------------------
sub SAMpurge{
my $file = shift;
my $mapq_th = shift;
my $s1s2_th = shift;
my $len_th = shift;
my $softclip_th = shift;

my $tmp = $file.".tmp";
if(-e $tmp){
	system("rm $tmp");
}

open(my $fh, "<", $file);
my $rec;
my $cnt = 0;
my $mis = 0;
my $short = 0;
my $cnt_unique = 0;
my $cnt_multi = 0;
my $nrID = {};
my $seqlen = 0;
my $seg = 100000;
my $add = $seg;
while (my $line = <$fh>) {
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	my @A = split(/\t/, $line);
	my $numA = @A;
	$cnt++;
	
	if($numA < 8){
		$rec .= $line."\n";
	}
	elsif($A[9] && $A[9] ne '*'){
		if($A[1] eq '0' || $A[1] eq '16'){		#only primary aligned read
			my $tag;
			foreach my $val (@A){
				if($val =~ /NM:i:/){
					$tag = $val;
					last;
				}
			}
			
			unless($tag){
				print "! error : missing NM:i tag in [$line]. abort script.\n";
				die;
			}
			else{
				$tag =~ s/NM:i://;
			}
			
			my $each_len = length($A[9]);
			my $cigar = $A[5]."0";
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
				for(my $t = $numA; $t > 12; $t--){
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
			
			if($softclip_th ne 'null'){
				if($each_len >= $len_th && $A[4] >= $mapq_th && $soft_clip_5 < $softclip_th && $soft_clip_3 < $softclip_th){
					$rec .= $line."\n";
					$seqlen += length($A[9]); 
					$cnt_unique++;
					
					my @tmp = split(/\.t/, $A[2]);			#transcript -> gene ID
				}
			}
			else{
				if($each_len >= $len_th && $A[4] >= $mapq_th){
					$rec .= $line."\n";
					$seqlen += length($A[9]); 
					$cnt_unique++;
					
					my @tmp = split(/\.t/, $A[2]);			#transcript -> gene ID
				}
			}
		}
		$nrID->{$A[0]} = 1;
	}
	else{
		$mis++;
	}
	
	if($cnt_unique == $seg){
		open(my $rfh, ">>", $tmp);
		print $rfh $rec;
		close $rfh;
		$rec = "";
		$seg += $add;
	}
}
close $fh;

if($rec){
	open(my $rfh, ">>", $tmp);
	print $rfh $rec;
	close $rfh;
}

system("rm $file");
system("mv $tmp $file");

my @nrid = keys(%{$nrID});
my $total = @nrid;
my $unique_pcnt = sprintf("%.1f", $cnt_unique / $total * 100);
$seqlen = sprintf("%.0f", $seqlen / 1000000);

print "! [$cnt] lines, [$mis] skipped | [$total] reads, [$cnt_unique] ($seqlen Mb) aligned, removed [$cnt_multi] (s1 < s2)\n";

}


#-------------------------------------------------------------------------------
sub File_select{
my $keyword = shift;
my $str = shift;
my $ak1 = shift;
my $ak2 = shift;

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
		unless($file =~ /\.pl/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /\.gfa/ || $file =~ /$ak1/ || $file =~ /$ak2/){
			push(@files2, $file);
		}
	}
}

print "\n--------------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "--------------------------------------------------------------------------\n";

unless($q1){
	print "Select $str file: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}
elsif(! $files2[$q1]){
	$q1 = 0;
}
print "! [$files2[$q1]]\n";

return $files2[$q1];
}


#-------------------------------------------------------------------------------
sub File_select_sub{
my $keyword = shift;
my $str = shift;
my $ak1 = shift;
my $ak2 = shift;

my @files2;
my $q1;

my $tmp = "Pilon_file_search.txt";
system("find . | grep .bam > $tmp");

open(my $fh, "<", $tmp);
while(my $file = <$fh>){
	$file =~ s/\n//;
	$file =~ s/\r//;
	
	if($file =~ /$keyword/){
		unless($file =~ /\.pl/ || $file =~ /\.fa\.n../ || $file =~ /\.fa\.p../ || $file =~ /\.ffa\.n../ || $file =~ /\.csv/ || $file =~ /$ak1/ || $file =~ /$ak2/){
			push(@files2, $file);
		}
	}
}
close $fh;
system("rm $tmp");

print "\n--------------------------------------------------------------------------\n";
my $cnt0 = 0;
foreach my $file (@files2){
	print "[$cnt0] $file\n";
	$cnt0++;
}
print "--------------------------------------------------------------------------\n";

unless($q1){
	print "Select $str file: ";
	$q1 = <STDIN>;
	$q1 =~ s/\n//;
	$q1 =~ s/\r//;
}
unless($q1){
	$q1 = 0;
}
elsif(! $files2[$q1]){
	$q1 = 0;
}
print "! [$files2[$q1]]\n";

return $files2[$q1];
}


#-------------------------------------------------------------------------------
sub SAVE{
my $rfile = shift;
my $lines = shift;
my $v = shift;

if($lines){
	open(my $rfh, ">", $rfile) or die;
	print $rfh $lines;
	close $rfh;
	if(! $v){
		print "! output [$rfile]\n";
	}
}

}


#-------------------------------------------------------------------------------
sub ADD{
my $rfile = shift;
my $lines = shift;

if($lines){
	open(my $rfh, ">>", $rfile) or die;
	print $rfh $lines;
	close $rfh;
}

}


#-------------------------------------------------------------------------------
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


