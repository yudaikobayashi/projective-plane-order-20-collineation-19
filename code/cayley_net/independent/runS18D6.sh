#!/bin/bash
# N=19 k=18 sym=1 D=6 (343,700 tasks in all): 400 random tasks (sample18_D6.txt, seed 20261218), 4 processes. Resume: the same command.
cd "$(dirname "$0")"
for p in 0 1 2 3; do
  TASKS=sample18_D6.txt ./vsearch3.exe 19 18 1 6 4 $p doneS18D6_p$p.txt >> runS18D6_p$p.log &
done
wait
