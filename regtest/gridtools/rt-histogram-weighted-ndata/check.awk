# Four samples: x=(0,1,1,2), weights=(1,2,3,4).
# Independent weighted-bin sums are (1,5,4,0), N=4, W=10.
function abs(x) { return x < 0 ? -x : x }
BEGIN { split(expected, want, ","); rows=0; headers=0; failed=0 }
$1=="#!" && $2=="SET" && $3=="normalisation" {
  headers++
  if(abs($4-norm)>1e-10) { print "wrong normalisation", $4, norm; failed=1 }
}
# Current KDE may extend the lower boundary with an empty discrete bin.
$1!="#!" && NF>0 && $1==-1 {
  extra++
  if(tolower($2) ~ /nan|inf/ || abs($2)>1e-10) { print "nonempty extra bin", $0; failed=1 }
  next
}
$1!="#!" && NF>0 {
  rows++
  if(tolower($2) ~ /nan|inf/ || rows>4 || abs($1-(rows-1))>1e-10 || abs($2-want[rows])>1e-6) {
    print "wrong bin", rows, $0, want[rows]; failed=1
  }
}
END { if(rows!=4 || headers!=1 || extra>1) { print "wrong row/header count", rows, headers; failed=1 }; exit failed }
