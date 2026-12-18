#!/bin/bash
# N=19 k=18 sym=1 D=6: 8000 further random tasks disjoint from the first 400 (sample18_D6b.txt, seed 7777), 4 processes. Resume: the same command.
cd "$(dirname "$0")"
for p in 0 1 2 3; do
  TASKS=sample18_D6b.txt ./vsearch3.exe 19 18 1 6 4 $p doneS18D6b_p$p.txt >> runS18D6b_p$p.log &
done
wait
