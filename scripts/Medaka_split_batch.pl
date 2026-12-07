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
$version .= "Medaka_split_batch.pl, version 1.01\n";
$version .= "last update: [2025\/12\/19]\n";

#print "$version";

#-------------------------------------------------------------------------------

#Polish_ONTcontig.pl でも使用

my $bam = shift;
my $dbfasta = shift;
my $rdir = shift;
my $rdbfasta = shift;
my $qual_th = shift;
my $only_snp_shortindel = shift;
my $iter = shift;
my $core = shift;
my $q = shift;
my $nohup = shift;
my $eaddr = shift;
my $out = shift;
my $timestamp = shift;

if(! $q){
	print "$version";
}
if(! $iter){
	$iter = 0;
}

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

my $sub3script = $hbinpath->{Polish_ONTcontig_sub3};
my $bin_bcftools = $hbinpath->{bcftools};
my $bin_bgzip = $hbinpath->{bgzip};
my $bin_samtools = $hbinpath->{samtools};
my $bin_medaka = $hbinpath->{medaka};

my $err = 0;
unless(-e $bin_medaka){
	print "! unable to find medaka...\n";
	$err++;
}
unless(-e $bin_samtools){
	print "! unable to find samtools...\n";
	$err++;
}
unless(-e $bin_bgzip){
	print "! unable to find bgzip...\n";
	$err++;
}
unless(-e $bin_bcftools){
	print "! unable to find bcftools...\n";
	$err++;
}
unless(-e $sub3script){
	print "! unable to find $sub3script...\n";
	$err++;
}
if($err > 0){
	goto END;
}

#directory setting--------------------------------------------------------------//
my $script_log = "";
unless($script_log){
	$script_log = "/media/hdd0/script_logs";
	unless(-e $script_log){
		$script_log = getcwd();
	}
}
my $current_path = getcwd();
#directory setting--------------------------------------------------------------//

unless($nohup){
	print "\n";
	unless($bam && -e $bam){
		$bam = File_select(".bam", "alignment bam");
	}
	
	print "\n";
	unless($dbfasta && -e $dbfasta){
		$dbfasta = File_select(".fasta", "reference fasta");
	}
	
	unless($qual_th){
		print "\nEnter vcf qual threshold to be corrected (default 30): ";
		$qual_th = <STDIN>;
		$qual_th =~ s/\n//;
		$qual_th =~ s/\r//;
		unless($qual_th){
			$qual_th = 30;
		}
		if($qual_th =~ /\D/){
			print "! error: not numerous input [$qual_th]\n";
			goto END;
		}
		print "! [$qual_th]\n";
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
			goto END;
		}
		print "! [$only_snp_shortindel]\n";
	}

	unless($core){
		print "\nEnter CPU threads used for each analysis (default 24): ";
		$core = <STDIN>;
		$core =~ s/\n//;
		$core =~ s/\r//;
		unless($core){
			$core = 24;
		}
		if($core =~ /\D/){
			print "! error: not numerous input [$core]\n";
			goto END;
		}
		print "! [$core]\n";
	}
}

if($core > 16){
	$core = 16;
}

my $prefix = $dbfasta;
$prefix =~ s/\.fasta//;
$prefix =~ s/\.fa//;
$prefix .= "_".$bam;
$prefix =~ s/\.bam//;
unless($rdir){
	$rdir = "Medaka_split_batch_".$prefix;
}

if(! $rdbfasta){
	$rdbfasta = $dbfasta;
	$rdbfasta =~ s/\.fasta//;
	$rdbfasta =~ s/\.fa//;
	$rdbfasta .= "_medaka.fasta";
}

my $analysis_log = "\n";
$analysis_log .= "-------------------------------------------------------------------------------------------------------\n";
$analysis_log .= "alignment bam     [$bam]\n";
$analysis_log .= "reference fasta   [$dbfasta]\n";
$analysis_log .= "output directory  [$rdir]\n";
$analysis_log .= "polished fasta    [$rdbfasta]\n";
$analysis_log .= "vcf qual th       [$qual_th]\n";
$analysis_log .= "only SNP/indel    [$only_snp_shortindel]\n";
$analysis_log .= "CPU threads       [$core]\n";
$analysis_log .= "-------------------------------------------------------------------------------------------------------\n";

if($q !~ /pipe/i){
	print $analysis_log;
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
	
	#-----------------------------------------------------------------//
	unless(-e $rdir){
		system("mkdir $rdir");
	}
	chdir $rdir;
	
	if($dbfasta =~ /\//){
		my @DFasta = split(/\//, $dbfasta);
		my $nD = @DFasta;
		my $ffasta = $DFasta[$nD - 1];
		unless(-e $ffasta){
			system("ln -s ../$dbfasta $ffasta");
		}
		$dbfasta = $ffasta;
	}
	else{
		unless(-e $dbfasta){
			system("ln -s ../$dbfasta ./");
		}
	}
	
	if($bam =~ /\//){
		my @DBam = split(/\//, $bam);
		my $nD = @DBam;
		my $fbam = $DBam[$nD - 1];
		unless(-e $fbam){
			system("ln -s ../$bam $fbam");
		}
		$bam = $fbam;
	}
	else{
		unless(-e $bam){
			system("ln -s ../$bam ./");
		}
	}
	
	my $bai = $bam.".bai";
	if(! -e $bai){
		print "\n! create index for [$bam]...\n";
		if(system("$bin_samtools index $bam") != 0){
			print "! error: samtools index failed.\n";
			goto ABORT;
		}
		print "! done.\n";
	}
	
	my $rh = Split_fasta($dbfasta);
	my $SID = $rh->{SID};
	my $num_SID = @{$SID};
	
	if(-e "log_medaka.txt"){
		system("rm log_medaka.txt");
	}
	
	print "\n! split bam by sequence...\n";
	my $d = int($num_SID / $core) + 1;
	if($num_SID % $core == 0){
		$d = int($num_SID / $core);
	}
	for(my $i = 0; $i < $d; $i++){
		my $p0 = $i * $core;
		my $p1 = ($i + 1) * $core;
		
		my $thrs = [];
		for(my $j = $p0; $j < $p1; $j++){
			if($SID->[$j]){
				my $sid = $SID->[$j];
				my $each_fasta = "_split_".$sid.".fasta";
				my $each_bam = "_split_".$sid.".bam";
				my $each_bai = "_split_".$sid.".bam.bai";
				
				if(-e $each_bam && -e $each_bai){
					print " - thread [$j] | bam already exists for [$sid], skip...\n";
				}
				else{
					if(-e $each_bam){
						system("rm $each_bam");
					}
					if(-e $each_bai){
						system("rm $each_bai");
					}
					my $thr = threads->new(\&Split_bam, $bin_samtools, $bam, $each_bam, $each_bai, $sid, $j);
					push(@{$thrs}, $thr);
				}
			}
		}
		if(@{$thrs}){
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
		}
	}
	
	my $logdir = "log";
	if(! -d $logdir){
		system("mkdir $logdir");
	}
	
	print "\n! polish with [$core] threads...\n";
	for(my $i = 0; $i < $d; $i++){
		my $p0 = $i * $core;
		my $p1 = ($i + 1) * $core;
		
		my $thrs = [];
		for(my $j = $p0; $j < $p1; $j++){
			if($SID->[$j]){
				my $sid = $SID->[$j];
				my $each_fasta = "_split_".$sid.".fasta";
				my $each_polished = "consensus_".$sid.".fasta";
				my $each_bam = "_split_".$sid.".bam";
				my $each_hdf = "_split_".$sid.".hdf";
				my $each_vcf = "_split_".$sid.".vcf";
				my $each_vgz = "_split_".$sid.".vcf.gz";
				my $each_sh = "./$logdir/_medaka_".$sid.".sh";
				my $each_log = "./$logdir/log_medaka_".$sid.".txt";
				
				if(-e $each_polished){
					print " - thread [$j] | polished fasta already exists for [$sid], skip...\n";
				}
				else{
					if(-e $each_hdf){
						system("rm $each_hdf");
					}
					if(-e $each_vcf){
						system("rm $each_vcf");
					}
					if(-e $each_vgz){
						system("rm $each_vgz");
					}
					my $thr = threads->new(\&Medaka_inference, $bin_medaka, $bin_bgzip, $bin_bcftools, $sub3script, $each_fasta, $each_bam, $each_hdf, $each_vcf, $each_vgz, $each_sh, $each_log, $each_polished, $sid, $j, $qual_th, $only_snp_shortindel, $iter);
					push(@{$thrs}, $thr);
				}
			}
		}
		if(@{$thrs}){
			foreach my $thr (@{$thrs}){
				$thr->join();
			}
		}
	}
	
	print "\n! collecting polished fasta...\n";
	my $polished_fasta;
	foreach my $sid (@{$SID}){
		my $each_polished = "consensus_".$sid.".fasta";
		$polished_fasta .= Open_fasta($each_polished);
	}
	
	SAVE($rdbfasta, $polished_fasta);
	print "! output [$rdbfasta]\n";
	#-----------------------------------------------------------------//
	
	ABORT:{
		my $abort = 1;
	}
}

END:{
	if($nohup !~ /true/i){
		print "\n! End of script.\n\n";
	}
}
END2:{
	my $end2 = "";
}


################################################################################
#-------------------------------------------------------------------------------
sub Medaka_inference{
my ($bin_medaka, $bin_bgzip, $bin_bcftools, $sub3script, $each_fasta, $each_bam, $each_hdf, $each_vcf, $each_vgz, $each_sh, $each_log, $each_polished, $sid, $j, $qual_th, $only_snp_shortindel, $iter) = @_;

my $cmd = "$bin_medaka inference --model r1041_e82_400bps_sup_v5.0.0 $each_bam $each_hdf\n";
$cmd .= "$bin_medaka vcf $each_hdf $each_fasta $each_vcf\n";
$cmd .= "perl $sub3script $each_vcf $qual_th $only_snp_shortindel\n";
$cmd .= "$bin_bgzip $each_vcf\n";
$cmd .= "$bin_bcftools index $each_vgz\n";
$cmd .= "$bin_bcftools consensus -f $each_fasta $each_vgz > $each_polished\n";

open(my $rfh, ">", $each_sh);
print $rfh $cmd;
close $rfh;

print " - thread [$j] | [$sid] running...\n";
my $err = 0;
if(system("bash $each_sh > $each_log 2>&1") != 0){
	$err++;
}
else{
	if(-e $each_vcf){
		system("rm $each_vcf");
	}
	else{
		print "! thread [$j] | [$sid] completed.\n";
	}
}

return $err;
}


#-------------------------------------------------------------------------------
sub Split_bam{
my ($bin_samtools, $bam, $each_bam, $each_bai, $sid, $j) = @_;

print " - thread [$j] | [$sid] running...\n";
my $cmd = "$bin_samtools view -bh $bam $sid > $each_bam";
my $err = 0;
if(system($cmd) != 0){
	$err++;
}
else{
	$cmd = "$bin_samtools index $each_bam > /dev/null 2>&1";
	if(system($cmd) != 0){
		$err++;
	}
	else{
		print "! thread [$j] | [$sid] completed.\n";
	}
}

return $err;
}


#-------------------------------------------------------------------------------
sub Check_log{
my $file = shift;

my $judge = "OK";
if(-e $file){
	open(my $fh, "<", $file) or die;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /core dumped/){
			$judge = "core_dump";
		}
	}
	close $fh;
}

return $judge;
}


#-------------------------------------------------------------------------------
sub SAMheader{
my $file = shift;

if(-e $file){
	open(my $fh, "<", $file) or die;
	my $header;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		my @A = split(/\t/, $line);
		my $numA = @A;
		if($numA < 11){
			$header .= $line."\n";
		}
		else{
			last;
		}
	}
	close $fh;
	
	return $header;
}

}


#-------------------------------------------------------------------------------
sub Check_fasta{
my $file = shift;
my $original_seqlen = shift;

my $judge = "NA";

if(-e $file){
	open(my $fh, "<", $file) or die;
	my $ID;
	my $seq;
	my $fasta;
	my $seqlen = 0;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\>/){
			if($seq){
				$seqlen += length($seq);
			}
			
			$ID = $line;
			$ID =~ s/\>//;
			my @tmp = split(/\s/, $ID);
			$ID = $tmp[0];
			$seq = "";
		}
		else{
			$seq .= $line;
		}
	}
	close $fh;
	
	if($seq){
		$seqlen += length($seq);
	}
	
	if($seqlen / $original_seqlen >= 0.9){
		$judge = "OK";
	}
	else{
		$judge = "truncated";
	}
}

return $judge;
}


#-------------------------------------------------------------------------------
sub Open_fasta{
my $file = shift;

if(-e $file){
	open(my $fh, "<", $file) or die;
	my $ID;
	my $seq;
	my $fasta;
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line =~ /\>/){
			if($seq){
				$fasta .= ">".$ID."\n".$seq."\n";
			}
			
			$ID = $line;
			$ID =~ s/\>//;
			my @tmp = split(/\s/, $ID);
			$ID = $tmp[0];
			$seq = "";
		}
		else{
			$seq .= $line;
		}
	}
	close $fh;
	
	if($seq){
		$fasta .= ">".$ID."\n".$seq."\n";
	}
	
	return $fasta;
}

}


#-------------------------------------------------------------------------------
sub Split_fasta{
my $file = shift;

print "\n! reading [$file]...\n";
open(my $fh, "<", $file) or die;
my $hash = {};
my @IDs;
my $ID;
my $seq;
while(my $line = <$fh>){
	$line =~ s/\n//;
	$line =~ s/\r//;
	
	if($line =~ /\>/){
		if($seq){
			my $n = length($seq);
			$hash->{$ID}{len} = $n;
			$hash->{$ID}{seq} = $seq;
			push(@IDs, $ID);
#			print "  $ID = [$n] bp\n";
		}
		
		$ID = $line;
		$ID =~ s/\>//;
		my @tmp = split(/\s/, $ID);
		$ID = $tmp[0];
		$seq = "";
	}
	else{
		$seq .= $line;
	}
}
close $fh;

if($seq){
	my $n = length($seq);
	$hash->{$ID}{len} = $n;
	$hash->{$ID}{seq} = $seq;
	push(@IDs, $ID);
#	print "  $ID = [$n] bp\n";
}

my $numID = @IDs;

print "! total [$numID] sequences\n";
print "! saving each fasta...\n";
my $rh = {};
foreach my $sid (@IDs){
	$rh->{fasta}{$sid} = "_split_".$sid.".fasta";
	$rh->{fasta_len}{$sid} = $hash->{$sid}{len};
	
	my $fasta = ">".$sid."\n".$hash->{$sid}{seq}."\n";
	open(my $rfh, ">", $rh->{fasta}{$sid});
	print $rfh $fasta;
	close $rfh;
}
print "! done.\n";

$rh->{SID} = \@IDs;

return $rh;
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


#-------------------------------------------------------------------------------
sub Add{
my $file = shift;
my $str = shift;

if($str){
	$str .= "\n";
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
}

}


#-------------------------------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
#	print "! output [$file]\n";
}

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
		unless($file =~ /\.pl/ || $file =~ /\~/ || $file =~ /vcf\.idx/ || $file =~ /_in_IGM_/){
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


