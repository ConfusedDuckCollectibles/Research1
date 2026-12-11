#!/bin/sh
set -eu
run() {
 f="$1"; ra="$2"; dec="$3"
 read lo hi dn up <<EOF
$(python3 -c 'import sys,math;r,d=map(float,sys.argv[1:]);a=2.001/math.cos(math.radians(d));print(r-a,r+a,d-2.001,d+2.001)' "$ra" "$dec")
EOF
 q="SELECT targetid,mean_fiber_ra,mean_fiber_dec,z,zcat_primary,zwarn,spectype,deltachi2,survey,program FROM desi_dr1.zpix WHERE mean_fiber_ra BETWEEN $lo AND $hi AND mean_fiber_dec BETWEEN $dn AND $up AND z BETWEEN 0 AND 1.6 AND spectype='GALAXY' AND zwarn=0 AND survey='main'"
 curl -fLsS --max-time 65 -G 'https://datalab.noirlab.edu/tap/sync' --data-urlencode REQUEST=doQuery --data-urlencode LANG=ADQL --data-urlencode FORMAT=csv --data-urlencode MAXREC=500000 --data-urlencode "QUERY=$q" -o "desi-$f.tmp"
 grep -q '^targetid,mean_fiber_ra' "desi-$f.tmp" || { head -c 1000 "desi-$f.tmp"; return 1; }
 mv "desi-$f.tmp" "desi-$f.csv"
}
run 1 25.435 0 & a=$!
run 2 170 52.5 & b=$!
run 3 226 55 & c=$!
wait "$a"; wait "$b"; wait "$c"
wc -l desi-*.csv
