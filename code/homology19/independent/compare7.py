# compare per-row raw run against class run: python compare7.py classlog classmap rowlog rowmap
import sys, collections
def rd(log, mp):
    L = {int(l.split()[0]): l.split() for l in open(log)}
    M = {}
    for l in open(mp):
        i, key = l.split(' ', 1); M[int(i)] = key.strip()
    return L, M
cl, cm = rd(sys.argv[1], sys.argv[2]); rl, rm = rd(sys.argv[3], sys.argv[4])
cnt = collections.Counter(); sl = collections.defaultdict(set)
for i, key in rm.items():
    cnt[key] += 1; sl[key].add(int(rl[i][3]))
ok = True; wsum = 0; rsum = sum(int(rl[i][3]) for i in rl)
for i, key in cm.items():
    w = int(cl[i][1]); s = int(cl[i][3]); wsum += w * s
    if cnt[key] != w or sl[key] != {s}: ok = False; print("MISMATCH", key, w, cnt[key], s, sl[key])
assert set(cm.values()) == set(rm.values()), "class key sets differ"
print("classes", len(cm), "rows", len(rm), "weighted", wsum, "raw-per-row sum", rsum, "consistent" if ok else "INCONSISTENT")
