#!/bin/sh
# usage: run_lift.sh spec groups_file start end secs outprefix
spec=$1; f=$2; s=$3; e=$4; secs=$5; out=$6
sed -n "${s},${e}p" "$f" | while read N m n r; do
  res=$(./lift_tabu "$spec" $m $n $r $secs $N$r 2>&1 >>"$out.hits" | tail -1)
  echo "$N $m $n $r $res" >> "$out.log"
done
