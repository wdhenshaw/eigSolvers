eval 'exec perl -S $0 ${1+"$@"}'
if 0;
# =====================================================================================
#  Run regression tests for genEigs.
#
#  Usage:
#     checkGenEigs.p [-test=<name>] [-replace] [-verbose=<0|1>] [-testsFile=<file>] [name]
#
#  -test=name (or just name) : run only tests whose check-file name starts with "name"
#  -replace                   : replace the reference check files in results/ with new ones
#  -verbose=0                 : print a terse summary
#  -testsFile=file            : list of tests (default testsGenEigs)
#
#  The tests file holds: the program name, then lines of the form
#      name.check  commandFile.cmd  [options...]
#  Each test is run as
#      program -noplot commandFile.cmd [options...] -checkFile=genEigs.check
#  and genEigs.check is compared to results/name.check using checkCompare.pm
#  (tolerant comparison, see that file for the rules).
# =====================================================================================
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin";
use checkCompare;

my $resultsDir = "results";
my $testName   = "all";
my $testsFile  = "testsGenEigs";
my $replace    = 0;
my $verbose    = 1;
my $newCheckFile = "genEigs.check";   # check file written by genEigs

foreach my $arg ( @ARGV )
{
  if(    $arg =~ /^-test=(.*)/ )      { $testName=$1; }
  elsif( $arg =~ /^-?replace$/ )      { $replace=1; }
  elsif( $arg =~ /^-verbose=(.*)/ )   { $verbose=$1; }
  elsif( $arg =~ /^-testsFile=(.*)/ ) { $testsFile=$1; }
  else                                { $testName=$arg; }
}
$testName =~ s/\.check$//;

# ---- read the list of tests ----
open(my $fh, '<', $testsFile) or die "checkGenEigs.p: unable to open $testsFile\n";
my $program = "";
my @tests;
while( my $line = <$fh> )
{
  next if $line =~ /^\s*#/;
  chomp($line);
  $line =~ s/\s*#.*//;   # trailing comments
  $line =~ s/^\s+//;
  next if $line eq "";
  if( $program eq "" ){ $program = $line; next; }
  push(@tests,$line);
}
close($fh);

if( ! -x $program )
{
  print "checkGenEigs.p: ERROR: unable to find the executable [$program]. Maybe you need to make it.\n";
  exit 1;
}
if( ! -d "debug" ){ mkdir("debug"); }          # genEigs requires a debug directory
if( ! -d $resultsDir ){ mkdir($resultsDir); }

if( $verbose ){ print "\n=================== genEigs regression tests ($program) ===================\n"; }

my ($numTests,$numErrors,$numWarnings) = (0,0,0);
my @failed;
foreach my $test ( @tests )
{
  my ($checkName,$args) = split(/\s+/,$test,2);
  $checkName =~ s/\.check$//;
  next if( $testName ne "all" && $checkName !~ /^$testName/ );
  $numTests++;

  my $refFile = "$resultsDir/$checkName.check";
  my $outFile = "$resultsDir/$checkName.out";
  unlink($newCheckFile);

  my $cmd = "$program -noplot $args -checkFile=$newCheckFile > $outFile 2>&1";
  if( $verbose ){ print "running: $cmd\n"; }
  my $startTime = time();
  my $rt = system($cmd);
  my $cpu = time()-$startTime;

  if( $rt != 0 || ! -e $newCheckFile )
  {
    print "  *** ERROR: test [$checkName] failed to run (see $outFile) ***\n";
    $numErrors++; push(@failed,$checkName);
    next;
  }

  if( $replace || ! -e $refFile )
  {
    system("cp $newCheckFile $refFile");
    if( $verbose ){ print "  ... creating/replacing $refFile\n"; }
    next;
  }

  my ($numDiff,$numWarn,@messages) = checkCompare::compareFiles($newCheckFile,$refFile);
  $numWarnings += $numWarn;
  foreach my $msg ( @messages ){ print "  $checkName: $msg\n"; }
  if( $numDiff != 0 )
  {
    print "  ++++ [$checkName] does NOT agree: $numDiff differences ++++\n";
    $numErrors++; push(@failed,$checkName);
  }
  else
  {
    if( $verbose ){ printf("  ... [$checkName] appears to be correct (%ds)\n",$cpu); }else{ print "$numTests,"; }
  }
}

# --- clean up temporary files ---
unlink($newCheckFile,"genEigs.cmd","genEigsTable.tex","genEigs.m");

print "\n";
if( $replace )
{
  print "==== checkGenEigs: replaced $numTests check files ($numErrors errors) ====\n";
}
elsif( $numErrors==0 )
{
  print "==== checkGenEigs: all $numTests tests apparently successful ($numWarnings warnings) ====\n";
}
else
{
  print "==== checkGenEigs: $numErrors of $numTests tests FAILED: @failed ====\n";
}
exit( $numErrors==0 ? 0 : 1 );
