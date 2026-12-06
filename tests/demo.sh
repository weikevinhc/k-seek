#!/bin/bash
# demo.sh KSEEK : six reads that show corrections 1 and 2; compares the calls with the expected ones.
#   r1-r4  TTAGGG and AAGAG reads with one deletion (correction 1)
#   r5     a TTTAGGG read with one substituted copy (correction 2)
#   r6     a clean TTTAGGG read
set -euo pipefail
K=${1:?usage: demo.sh path/to/kseek}
here=$(cd "$(dirname "$0")" && pwd); tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
calls() { awk 'NR%5==1{n=substr($0,2)} NR%5==0{print n"\t"$0}' "$1"; }
"$K" seek --v4 "$here/demo.fq" "$tmp/v4" 2> /dev/null
"$K" seek      "$here/demo.fq" "$tmp/v5" 2> /dev/null
ok=1
for v in v4 v5; do
  if calls "$tmp/$v.rep" | cmp -s - "$here/demo.$v.expected"; then echo "$v: as expected"; else echo "$v: DIFFERS from tests/demo.$v.expected"; ok=0; fi
done
echo; echo "read, version 4 call, version 5 call ('-' = not reported):"
join -t $'\t' -a 1 -a 2 -e - -o 0,1.2,2.2 <(calls "$tmp/v4.rep" | sort) <(calls "$tmp/v5.rep" | sort) | awk -F'\t' '{printf "  %-34s %-12s %s\n", $1, $2, $3}'
[ $ok = 1 ]
