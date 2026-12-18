#!/bin/bash
# N=19 k=18 sym=1 D=3 (1029 tasks in all): a random list of 160 (sample18.txt, seed 20261218), 3 processes. Resume: the same command. (Stopped after the first 3 tasks.)
cd "$(dirname "$0")"
for p in 0 1 2; do
  TASKS=sample18.txt ./vsearch3.exe 19 18 1 3 3 $p doneS18_p$p.txt >> runS18_p$p.log &
done
wait
