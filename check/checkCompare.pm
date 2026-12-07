package checkCompare;
# =====================================================================================
#  Tolerant comparison of regression-test check files (used by checkGenEigs.p).
#  NOTE: this is a copy of cgwave/checkCommon/checkCompare.pm -- keep the two in sync.
#
#  Check files hold lines such as
#        grid=square32;
#        maxEigErr= 3.25e-15;
#        lambdav=[ ...
#        4.44e+00 , 7.02e+00 , ... ];
#         freq= 0, omega=   5.000, (adjusted=   5.002) T= 1.25664, ...
#  Each line is split into text and numeric tokens; every token is labelled with the
#  current key (the name before '=', which carries over the continuation lines of an array).
#  The first line (header with the date) is ignored.
#
#  Rules:
#   - text tokens and integers must agree exactly (except for iteration counts below)
#   - iteration counts (%iterationKeys) that change only give a WARNING
#   - errors/residuals (key matches /err|res/i):
#        if both values are >= $errAbsThreshold : relative tol max(1.5 ulp, $errRelTol)
#        otherwise (roundoff level)             : pass if new <= $errFactor*old + $errFloor
#                                                 (getting smaller always passes)
#   - other reals: agree to within 1.5 units in the last printed digit (or $relFloor relative)
#
#  Column format (checkWave, written by CgWave::outputResults):
#        t  numComponents  [ i  maxError  solutionNorm ] x numComponents
#  is selected with format=>"columns"; tokens are then labelled t, numComponents,
#  component, maxError, solutionNorm (so maxError uses the error rule above).
#
#  Usage:
#     use checkCompare;
#     my ($numErrors,$numWarnings,@messages) = checkCompare::compareFiles($newFile,$oldFile);
#     my ($numErrors,$numWarnings,@messages) = checkCompare::compareFiles($newFile,$oldFile,format=>"columns");
# =====================================================================================
use strict;
use warnings;

our %iterationKeys = map { $_ => 1 } qw( numberOfIterations numWaveSolves numEigsComputed );

our $errAbsThreshold = 1.e-8;   # errors/residuals smaller than this are considered roundoff level
our $errRelTol       = 1.e-3;   # relative tolerance for errors/residuals above the threshold
our $errFactor       = 20.;     # roundoff-level errors may grow by at most this factor ...
our $errFloor        = 1.e-14;  # ... plus this absolute amount
our $relFloor        = 1.e-10;  # minimum relative tolerance for other reals

my $numRegex = qr/[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?/;

# Return a list of tokens [ key, string, isNumber, lineNumber ]
sub tokenize
{
  my ($fileName,$format) = @_;
  open(my $fh, '<', $fileName) or return undef;
  my @tokens;
  if( $format eq "columns" )
  {
    my @names = ("component", "maxError", "solutionNorm");
    my $lineNumber = 0;
    while( my $line = <$fh> )
    {
      $lineNumber++;
      next if $lineNumber == 1;   # title line
      my @f = split(' ', $line);
      for( my $j=0; $j<@f; $j++ )
      {
        my $key = $j==0 ? "t" : $j==1 ? "numComponents" : $names[($j-2) % 3];
        push(@tokens, [ $key, $f[$j], ($f[$j] =~ /^$numRegex$/ ? 1 : 0), $lineNumber ]);
      }
    }
    close($fh);
    return \@tokens;
  }
  my $key = "";
  my $inArray = 0;
  my $lineNumber = 0;
  while( my $line = <$fh> )
  {
    $lineNumber++;
    next if $lineNumber == 1;   # header contains the date
    chomp($line);
    my $rest = $line;
    if( !$inArray )
    {
      if( $rest =~ s/^\s*([A-Za-z_]\w*)\s*=// ){ $key = $1; }
      else { $key = "line$lineNumber"; }
      $inArray = 1 if $rest =~ /\[/;
    }
    $inArray = 0 if $rest =~ /\]/;

    # split into numbers and text
    while( length($rest) )
    {
      if( $rest =~ s/^\s*($numRegex)// )
      {
        push(@tokens, [ $key, $1, 1, $lineNumber ]);
      }
      elsif( $rest =~ s/^\s*([A-Za-z_]\w*)// )      # words (may contain digits, e.g. square32)
      {
        push(@tokens, [ $key, $1, 0, $lineNumber ]);
      }
      elsif( $rest =~ s/^\s*(\S)// )                # punctuation
      {
        push(@tokens, [ $key, $1, 0, $lineNumber ]);
      }
      else { last; }   # only blanks left
    }
  }
  close($fh);
  return \@tokens;
}

# unit in the last printed place of a number string
sub ulp
{
  my ($s) = @_;
  my $exp = 0;
  if( $s =~ /[eE]([+-]?\d+)$/ ){ $exp = $1; }
  my $mant = $s; $mant =~ s/[eE].*$//;
  my $digits = ($mant =~ /\.(\d*)$/) ? length($1) : 0;
  return 10.**($exp - $digits);
}

sub compareFiles
{
  my ($newFile, $oldFile, %options) = @_;
  my $format = $options{format} // "keys";
  my $new = tokenize($newFile,$format);
  my $old = tokenize($oldFile,$format);
  return (1, 0, "unable to open $newFile") if !defined($new);
  return (1, 0, "unable to open $oldFile") if !defined($old);

  my ($numErrors, $numWarnings) = (0, 0);
  my @messages;
  my $n = @$new < @$old ? scalar(@$new) : scalar(@$old);
  for( my $i=0; $i<$n; $i++ )
  {
    my ($keyN, $sN, $isNumN, $lineN) = @{$new->[$i]};
    my ($keyO, $sO, $isNumO, $lineO) = @{$old->[$i]};
    if( $keyN ne $keyO )
    {
      push(@messages, "ERROR: structure differs at line $lineN (new key=[$keyN]) and line $lineO (old key=[$keyO])");
      return ($numErrors+1, $numWarnings, @messages);   # files are out of sync, stop here
    }
    my $where = "$keyN (line $lineN)";

    if( !$isNumN || !$isNumO )
    {
      if( $sN ne $sO )
      {
        push(@messages, "ERROR: $where: text differs: new=[$sN] old=[$sO]");
        $numErrors++;
      }
      next;
    }

    my $isIntN = ($sN =~ /^[+-]?\d+$/);
    my $isIntO = ($sO =~ /^[+-]?\d+$/);
    if( $isIntN && $isIntO )
    {
      if( $sN != $sO )
      {
        if( $iterationKeys{$keyN} )
        {
          push(@messages, "WARNING: $where: iteration count changed: new=$sN old=$sO");
          $numWarnings++;
        }
        else
        {
          push(@messages, "ERROR: $where: integers differ: new=$sN old=$sO");
          $numErrors++;
        }
      }
      next;
    }

    my ($a, $b) = ($sN + 0., $sO + 0.);
    my $diff = abs($a - $b);
    my $vmax = abs($a) > abs($b) ? abs($a) : abs($b);
    my $u = ulp($sN) > ulp($sO) ? ulp($sN) : ulp($sO);
    my $ok;
    my $rule;
    if( $keyN =~ /err|res/i )
    {
      if( abs($a) >= $errAbsThreshold && abs($b) >= $errAbsThreshold )
      {
        my $tol = 1.5*$u > $errRelTol*$vmax ? 1.5*$u : $errRelTol*$vmax;
        $ok = $diff <= $tol;
        $rule = sprintf("tol=%.2e", $tol);
      }
      else
      {
        $ok = abs($a) <= $errFactor*abs($b) + $errFloor;
        $rule = sprintf("roundoff level: require new <= %g*old + %.0e", $errFactor, $errFloor);
      }
    }
    else
    {
      my $tol = 1.5*$u > $relFloor*$vmax ? 1.5*$u : $relFloor*$vmax;
      $ok = $diff <= $tol;
      $rule = sprintf("tol=%.2e", $tol);
    }
    if( !$ok )
    {
      push(@messages, "ERROR: $where: values differ: new=$sN old=$sO ($rule)");
      $numErrors++;
    }
  }

  if( @$new != @$old )
  {
    push(@messages, sprintf("ERROR: files have different lengths: new has %d tokens, old has %d tokens",
                            scalar(@$new), scalar(@$old)));
    $numErrors++;
  }
  return ($numErrors, $numWarnings, @messages);
}

1;
