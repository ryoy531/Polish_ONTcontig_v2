package Personal_settings;
use Sys::Hostname;

#---------------------------------------------------------------------
sub Search_app2{
my ($hbin, $script_path, $HOME, $xp_wrapper, $user, $token) = @_;

my @APP = keys(%{$hbin});
@APP = sort {$a cmp $b} @APP;
my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}
if(defined $token){
	$tmp .= "_".$token;
}

if($xp_wrapper == 0){
	print "! checking PATH of required programs...\n";
}

my $hash = {};
my $happ = {};
foreach my $app (@APP){
	my $Bin = $hbin->{$app};
	foreach my $bin (@{$Bin}){
		system("find $script_path | grep $bin | grep -v '4.1.8' | grep -v singularity > $tmp 2> /dev/null");
#		if(-e "$HOME/miniconda3/bin"){
#			system("find $HOME/miniconda3/bin | grep $bin >> $tmp");
#		}
		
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
			if($bin =~ /singularity/ && $hash->{$bin} !~ /\.sif/){
				my $testcmd = "$hash->{$bin} version > $tmp";
				system($testcmd);
				
				my $appver;
				open(my $fh, "<", $tmp);
				while(my $line = <$fh>){
					$line =~ s/\n//;
					$line =~ s/\r//;
					
					if($hash->{$bin} =~ /apptainer/i){
						$appver = "apptainer";
					}
					elsif($line && $line =~ /\d{1}\.\d{1}/i){
						my @tmp2 = split(/\./, $line);
						my $nval = @tmp2;
						if($nval >= 2 && $tmp2[0] && $tmp2[0] =~ /\d/ && $tmp2[0] !~ /\D/ && $tmp2[1] && $tmp2[1] =~ /\d/ && $tmp2[1] !~ /\D/){
							$appver = $tmp2[0].".".$tmp2[1];
						}
						elsif($nval == 1 && $tmp2[0] && $tmp2[0] =~ /\d/ && $tmp2[0] !~ /\D/){
							$appver = $tmp2[0];
						}
						else{
							$appver = 0;
						}
						last;
					}
				}
				close $fh;
				system("rm $tmp");
				
				if($appver && $appver eq 'apptainer'){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] -> apptainer's singularity is not recommended\n";
					}
					$hash->{err} += 1;
				}
				elsif($appver < 3.1){
					if($xp_wrapper == 0){
						print " [$bin] = [$hash->{$bin}] (version $appver) -> please use 3.10 or later\n";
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
			else{
				if($xp_wrapper == 0){
					print " [$bin] = [$hash->{$bin}] <OK>\n";
				}
				$happ->{$app} = $hash->{$bin};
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


#---------------------------------------------------------------------
sub Search_local_app{
my ($hbinpath, $path_sif, $app, $wpath, $host, $HOME, $user, $token) = @_;

my $tmp = "_search_app_temp_".$user."_";
if(-e $HOME){
	$tmp = $HOME."/".$tmp;
}
if(defined $token){
	$tmp .= "_".$token;
}

my $cmd = "which $app > $tmp 2>&1";
my $app_path;
if($app eq 'medaka'){
	$app_path = "$HOME/miniconda3/bin/medaka";
}
else{
	system($cmd);
	
	open(my $fh, "<", $tmp);
	while(my $line = <$fh>){
		$line =~ s/\n//;
		$line =~ s/\r//;
		
		if($line){
			my @A = split(/\//, $line);
			my $numA = @A;
			if($A[$numA - 1] eq $app){
				$app_path = $line;
				last;
			}
		}
	}
	close $fh;
	system("rm $tmp");
}

if($app_path){
	if($app eq 'vg'){
		$cmd = "$app version > $tmp 2>&1";
	}
	elsif($app eq 'bowtie2' || $app eq 'gatk' || $app eq 'hisat2' || $app eq 'stringtie' || $app eq 'minimap2' || $app eq 'sniffles' || $app eq 'matcher' || $app eq 'plink' || $app eq 'plink2' || $app eq 'vcftools' || $app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb' || $app eq 'busco' || $app eq 'miniprot' || $app eq 'cactus-pangenome'){
		$cmd = "$app_path --version > $tmp 2>&1";
	}
	elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix'){
		$cmd = "$app_path --version | grep $app > $tmp 2>&1";
	}
	elsif($app eq 'gffread' || $app eq 'hisat2_extract_splice_sites.py' || $app eq 'htseq-count' || $app eq 'clustalw' || $app eq 'maf-convert'){
		$cmd = "$app_path -h > $tmp 2>&1";
	}
	elsif($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb'){
		$cmd = "$app_path -version > $tmp 2>&1";
	}
	elsif($app eq 'gth'){
		$cmd = "$app_path -version > $tmp 2>&1";
	}
	elsif($app eq 'medaka'){
		$cmd = "$app_path --version > $tmp 2>&1";
	}
	elsif($app eq 'blat' || $app eq 'blat2hints'){
		$cmd = "$app_path > $tmp 2>&1";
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
				$line =~ s/vg version //;
				$line =~ s/ \"Annicco\"//;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'java' && $line =~ /openjdk /){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gatk' && $line =~ /The Genome Analysis Toolkit /){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'bowtie2' && $line =~ /bowtie2-align-s version/){
				$hbinpath->{$app} = "$app_path";
				$hbinpath->{bt2build} = "bowtie2-build";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2' && $app ne 'hisat2_extract_splice_sites.py' && $line =~ /hisat2-align-s version/){
				$hbinpath->{$app} = "$app_path";
				$hbinpath->{ht2build} = "hisat2-build";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'stringtie' && $line =~ /2.2.2/){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'samtools' || $app eq 'bcftools' || $app eq 'bgzip' || $app eq 'tabix' || $app eq 'matcher'){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app =~ /plink/ && $line =~ /PLINK v\d{1}.\d{1}/){
				$line =~ s/PLINK v//;
				my @tmp = split(/\s/, $line);
				$line = $tmp[0];
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'vcftools' && $line =~ /VCFtools \(\d{1,2}\.\d{1,2}\.\d{1,2}\)/){
				$line =~ s/VCFtools \(//;
				$line =~ s/\)//;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'miniprot' && $line =~ /\d{1,2}\.\d{1,2}-r\d{1,3}/){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gth' && $line =~ /gth \(GenomeThreader\) 1\.7\.0/){
				$line =~ s/gth \(GenomeThreader\) //;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat' && $line =~ /blat - Standalone BLAT v\. 35x1/){
				$line =~ s/blat - Standalone BLAT v\. //;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'blat2hints' && $line =~ /Usage: /){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'lastal' || $app eq 'last-split' || $app eq 'lastdb') && ($line =~ /lastal \d{1,4}/ || $line =~ /last-split \d{1,4}/ || $line =~ /lastdb \d{1,4}/) ){
				$line =~ s/lastal //;
				$line =~ s/last-split //;
				$line =~ s/lastdb //;
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/g;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app_prefix}] <OK> ($line)\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'minimap2' || $app eq 'sniffles'){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'hisat2_extract_splice_sites.py' && $line =~ /USAGE/i){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'medaka' && $line =~ /medaka \d\.\d\.\d/i){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK> ($line)\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'gffread' && $line =~ /USAGE/i){
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <OK>\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'busco' && $line =~ /BUSCO \d{1}.\d{1}.\d{1}/){
				$line =~ s/BUSCO //;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'cactus-pangenome' && $line =~ /9.\d{1}.\d{1}/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app_prefix}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'htseq-count' && $line =~ /version 2\./i){
				my @tmp = split(/version /, $line);
				$line = "ver. ".$tmp[1];
				my $appmod = 'htseq_count';
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$appmod}] <$line>\n";
				
				my @PD = split(/\s/, $hbinpath->{$appmod});
				$hbinpath->{$appmod} = join(" ", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif( ($app eq 'blastn' || $app eq 'blastp' || $app eq 'blastx' || $app eq 'makeblastdb') && ($line =~ /blast\D{1}: \d{1}.\d{1,2}/ || $line =~ /makeblastdb: \d{1}.\d{1,2}/) ){
				$hbinpath->{$app} = "$app_path";
				my @tmp = split(/: /, $line);
				if($tmp[1]){
					print " [$app] = [$hbinpath->{$app}] <OK> ($tmp[1])\n";
					$app_judge = "true";
					last;
				}
			}
			elsif($app eq 'clustalw' && $line =~ /CLUSTAL 2\./i){
				my @tmp = split(/ Multiple Sequence Alignments/, $line);
				$tmp[0] =~ s/CLUSTAL//gi;
				$tmp[0] =~ s/\s//g;
				$line = "ver. ".$tmp[0];
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app}] <$line>\n";
				$app_judge = "true";
				last;
			}
			elsif($app eq 'maf-convert' && $line =~ /Read MAF-format alignments/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-/_/;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app eq 'paftools.js' && $line =~ /Usage: paftools.js/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\./_/;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /jvarkit\.jar/ && $line =~ /55ae70c49/i){
				my $app_prefix = $app;
				$app_prefix =~ s/\.jar//;
				
				$hbinpath->{$app} = "$app_path";
				print " [$app] = [$hbinpath->{$app_prefix}] <OK>\n";
				
				my @PD = split(/\s/, $hbinpath->{$app_prefix});
				$hbinpath->{$app_prefix} = join(",", @PD);
				
				$app_judge = "true";
				last;
			}
			elsif($app =~ /\.jar/ && $line =~ /USAGE/i){
				my $app_prefix = $app;
				$app_prefix =~ s/-0\.38\.jar//;
				$app_prefix =~ s/\.jar//;
				
				$hbinpath->{$app} = "$app_path";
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
sub Getgroup{
my $user = shift;

my $hash = {};
if(defined $user){
	while (my @grp = getgrent()) {
	    my ($name, $passwd, $gid, $members) = @grp;
		
	    if ($members =~ /\b\Q$user\E\b/) {
#	        print "$name ($gid)\n";
			$hash->{$name} = 1;
	    }
	}
}

return $hash;
}


#---------------------------------------------------------------------
sub PrintExec_mlines{
my $lines = shift;

my @L = split(/\n/, $lines);
my $err = 0;
foreach my $cmd (@L){
	if($cmd){
		print "! cmd=[$cmd]\n";
		if(system($cmd) != 0){
			$err++;
		}
	}
}

return $err;
}


#---------------------------------------------------------------------
sub PrintExec{
my $cmd = shift;

if($cmd){
	$cmd =~ s/\n//;
	print "! cmd=[$cmd]\n";
	if(system($cmd) != 0){
		return 1;
	}
	else{
		return 0;
	}
}

}


#---------------------------------------------------------------------
sub MkDir{
my $dir = shift;

if($dir && ! -d $dir){
	system("mkdir $dir");
}

}


#---------------------------------------------------------------------
sub Prefix{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
$fname =~ s/\.fasta\.gz//;
$fname =~ s/\.fa\.gz//;
$fname =~ s/\.gff3\.gz//;
$fname =~ s/\.gff\.gz//;
$fname =~ s/\.vcf\.gz//;
$fname =~ s/\.csv\.gz//;
$fname =~ s/\.tsv\.gz//;
$fname =~ s/\.txt\.gz//;
$fname =~ s/\.giraffe\.gbz//;
$fname =~ s/\.gbz//;
$fname =~ s/\.fasta//;
$fname =~ s/\.fa//;
$fname =~ s/\.gff3//;
$fname =~ s/\.gff//;
$fname =~ s/\.vcf//;
$fname =~ s/\.csv//;
$fname =~ s/\.tsv//;
$fname =~ s/\.txt//;

return $fname;
}


#---------------------------------------------------------------------
sub FormatPath{
my $path = shift;

my @Chars = split(//, $path);
my $lastchar = pop(@Chars);
if($lastchar && $lastchar eq '/'){
	$path = join("", @Chars);
}

return $path;
}


#---------------------------------------------------------------------
sub MkLinkpath{
my ($file, $outdir) = @_;

my $fname = $file;
if($outdir && $outdir ne 'null'){
	unless(-d $outdir){
		system("mkdir $outdir");
	}
	
	chdir $outdir;
	my @D = split(/\//, $file);
	$fname = pop(@D);
	
	if(! -e $fname){
		if(-e $file){
			system("ln -s $file ./");
		}
		elsif(-e "../$file"){
			system("ln -s ../$file ./");
		}
		else{
			print "! error: unable to create symlink for [$file]...\n";
			die;
		}
	}
	chdir "../";
}
else{
	my @D = split(/\//, $file);
	$fname = pop(@D);
	
	if(! -e $fname){
		if(-e $file){
			system("ln -s $file ./");
		}
		elsif(-e "../$file"){
			system("ln -s ../$file ./");
		}
		else{
			print "! error: unable to create symlink for [$file]...\n";
			die;
		}
	}
}

return $fname;
}


#---------------------------------------------------------------------
sub Cp2path{
my ($file, $outdir) = @_;

my $fname = $file;
if($outdir && $outdir ne 'null'){
	unless(-d $outdir){
		system("mkdir $outdir");
	}
	
	chdir $outdir;
	my @D = split(/\//, $file);
	$fname = pop(@D);
	
	if(! -e $fname){
		if(-e $file){
			system("cp $file ./");
		}
		elsif(-e "../$file"){
			system("cp ../$file ./");
		}
		else{
			print "! error: unable to create symlink for [$file]...\n";
			die;
		}
	}
	chdir "../";
}
else{
	my @D = split(/\//, $file);
	$fname = pop(@D);
	
	if(! -e $fname){
		if(-e $file){
			system("cp $file ./");
		}
		elsif(-e "../$file"){
			system("cp ../$file ./");
		}
		else{
			print "! error: unable to create symlink for [$file]...\n";
			die;
		}
	}
}

return $fname;
}


#---------------------------------------------------------------------
sub CpFile{
my $path = shift;
my $host = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
if($path ne 'null' && -e $path && ! -e $fname){
	if($host && $host eq 'shiho_gsc'){
		system("cp -n $path ./");
	}
	else{
		system("cp --update=none $path ./");
	}
}

return $fname;
}


#---------------------------------------------------------------------
sub LnFile{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);
if(! -e $fname){
	system("ln -s $path ./");
}

return $fname;
}


#---------------------------------------------------------------------
sub Path2fname{
my $path = shift;

my @D = split(/\//, $path);
my $fname = pop(@D);

return $fname;
}


#---------------------------------------------------------------------
sub RmChars{
my $outdir = shift;

if($outdir){
	$outdir =~ s/\`//g;
	$outdir =~ s/\+//g;
	$outdir =~ s/\///g;
	$outdir =~ s/\;//g;
	$outdir =~ s/\://g;
	$outdir =~ s/\^//g;
	$outdir =~ s/\\//g;
	$outdir =~ s/\#//g;
	$outdir =~ s/\&//g;
	$outdir =~ s/\%//g;
	$outdir =~ s/\$//g;
	$outdir =~ s/\=//g;
	$outdir =~ s/\!//g;
	$outdir =~ s/\~//g;
	$outdir =~ s/\@//g;
	$outdir =~ s/\[//g;
	$outdir =~ s/\]//g;
	$outdir =~ s/\(//g;
	$outdir =~ s/\)//g;
	$outdir =~ s/\'//g;
	$outdir =~ s/\"//g;
	$outdir =~ s/\*//g;
	$outdir =~ s/\|//g;
}

if($outdir){
	return $outdir;
}
else{
	return "";
}

}


#---------------------------------------------------------------------
sub Fpath{
my ($wpath, $file) = @_;

if($file && $file ne 'null' && $file ne 'false'){
	my $fpath = $file;
	my @Char = split(//, $file);
	if($Char[0] ne '/'){
		my @D = split(/\//, $file);
		my $nD = @D;
		if($D[0] eq '.'){
			my @RD;
			for(my $i = 1; $i < $nD; $i++){
				push(@RD, $D[$i]);
			}
			$fpath = $wpath."/".join("\/", @RD);
		}
		else{
			$fpath = $wpath."/".join("\/", @D);
		}
	}
	
	if(! -e $fpath){
		print "! error : unable to set full path for [$file] [$fpath]...\n";
		die;
	}
	return $fpath;
}
else{
	return $file;
}

#print " [$file] > [$fpath]\n";

}


#---------------------------------------------------------------------
sub SetTrueFalse{
my $param = shift;

if($param){
	if($param =~ /false/i){
		$param = "false";
	}
	else{
		$param = "true";
	}
}
else{
	$param = "false";
}

return $param;
}


#---------------------------------------------------------------------
sub SetNum{
my ($param, $default, $lower, $upper) = @_;

if(! $param){
	$param = $default;
}
else{
	my $tmpv = $param;
	$tmpv =~ s/\.//;
	
	if($tmpv !~ /\d/ || $tmpv =~ /\D/){
		$param = $default;
	}
	elsif(defined $lower && $param <= $lower){
		$param = $lower;
	}
	elsif(defined $upper && $param >= $upper){
		$param = $upper;
	}
}

return $param;
}


#---------------------------------------------------------------------
sub SetInt{
my ($param, $default, $lower, $upper) = @_;

if(! $param || $param !~ /\d/ || $param =~ /\D/){
	$param = $default;
}
elsif(defined $lower && $param <= $lower){
	$param = $lower;
}
elsif(defined $upper && $param >= $upper){
	$param = $upper;
}

return $param;
}


#---------------------------------------------------------------------
sub Set01{
my $param = shift;

if($param){
	$param = 1;
}
else{
	$param = 0;
}

return $param;
}


#---------------------------------------------------------------------
sub Rm{
my $file = shift;
my $verbose = shift;

if($file && -e $file){
	system("rm $file");
	
	if($verbose){
		print " - rm $file\n";
	}
}

}


#----------------------------------------------------------
sub SAVE{
my $file = shift;
my $str = shift;
my $option = shift;

if($str){
	open(my $fh, ">", $file) or die;
	print $fh $str;
	close $fh;
	
	if(! $option){
		print "! output [$file]\n";
	}
}

}


#----------------------------------------------------------
sub ADD{
my $file = shift;
my $str = shift;
my $option = shift;

if($str){
	open(my $fh, ">>", $file) or die;
	print $fh $str;
	close $fh;
	
	if(! $option){
		print "! output [$file]\n";
	}
}

}

1
