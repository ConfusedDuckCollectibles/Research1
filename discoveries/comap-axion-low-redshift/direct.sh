#!/bin/sh
set -eu
run() {
 f="$1"; ra="$2"; dec="$3"
 read lo hi dn up <<EOF
$(python3 -c 'import sys,math;r,d=map(float,sys.argv[1:]);a=1.0/math.cos(math.radians(d));print(r-a,r+a,d-1.0,d+1.0)' "$ra" "$dec")
EOF
 q="SELECT zcat_primary,program,COUNT(*) AS n FROM desi_dr1.zpix WHERE mean_fiber_ra BETWEEN $lo AND $hi AND mean_fiber_dec BETWEEN $dn AND $up AND z BETWEEN 0.1588235294117647 AND 0.5153846153846154 AND spectype='GALAXY' AND zwarn=0 AND survey='main' GROUP BY zcat_primary,program"
 curl -fLsS --max-time 65 -G 'https://datalab.noirlab.edu/tap/sync' --data-urlencode REQUEST=doQuery --data-urlencode LANG=ADQL --data-urlencode FORMAT=csv --data-urlencode MAXREC=500000 --data-urlencode "QUERY=$q" -o "direct-$f.tmp"
 grep -q '^zcat_primary,program,n' "direct-$f.tmp" || { head -c 1000 "direct-$f.tmp"; return 1; }
 mv "direct-$f.tmp" "direct-$f.csv"
}
run 1 25.435 0 & a=$!
run 2 170 52.5 & b=$!
run 3 226 55 & c=$!
wait "$a"; wait "$b"; wait "$c"
wc -l direct-*.csv
