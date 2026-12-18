@echo off
rem Runs ksearch2 for N = 19 over all 17 values of k, one after another, resumable by task.
rem k = 18, 8, 3, 4 represent the four classes; the other 13 are duplicates and were not run (stopped after k = 4).
rem The original had an absolute "cd /d <working folder>" here; it now changes to the folder of this script.
cd /d "%~dp0"
for %%k in (18 8 3 4 2 10 12 17 13 7 9 11 16 5 15 6 14) do (
  if not exist fin19_k%%k.txt (
    "%~dp0ksearch2.exe" 19 %%k 1 done19_k%%k.txt 3 >> run19_k%%k.log
    if not errorlevel 1 echo finished > fin19_k%%k.txt
  )
)
