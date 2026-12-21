#!/bin/sh
# usage: run_slice.sh groups_file start end secs outprefix
f=$1; s=$2; e=$3; secs=$4; out=$5
sed -n "${s},${e}p" "$f" | while read N m n r; do
  res=$(./cayley_climb $m $n $r $secs $N$r 2>&1 >>"$out.hits" | tail -1)
  echo "$N $m $n $r $res" >> "$out.log"
done
