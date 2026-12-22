"""Driver: type-B filter (bfm.exe) over all (A, rho) in rho_<tag>.json.  Resumable: results appended to b_<tag>.jsonl.
python -I run_b.py tag group [maxprint] [rowlimit] [part nparts]   group = z7x2 | z19x7 | f25"""
import sys, os, json, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import idle
import grp
tag, gname = sys.argv[1], sys.argv[2]
EXE = os.environ.get('FM_EXE', 'bfm')
LIMIT = int(os.environ.get('FM_LIMIT', '1000000'))
maxprint = sys.argv[3] if len(sys.argv) > 3 else '2'
rowlimit = sys.argv[4] if len(sys.argv) > 4 else '20000000'
part, nparts = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
G = grp.f25() if gname == 'f25' else grp.zp(int(gname[1:].split('x')[0]), int(gname.split('x')[1]))
data = json.load(open(os.path.join(HERE, f'rho_{tag}.json')))
out = os.path.join(HERE, f'{EXE}_{tag}_p{part}.jsonl')
done = set()
if os.path.exists(out):
    for line in open(out):
        r = json.loads(line); done.add((r['i'], r['k']))
print(idle.banner(), 'tag', tag, G['name'], 'entries', len(data), 'done', len(done), flush=True)
def inp(A, p, q):
    N = G['N']; s = [str(N)]
    for row in G['add']: s.append(' '.join(map(str, row)))
    s.append(' '.join(map(str, G['al']))); s.append(str(G['e1']))
    for row in A: s.append(' '.join(map(str, row)))
    s.append(' '.join(map(str, p))); s.append(' '.join(map(str, q)))
    return '\n'.join(s) + '\n'
for d in data[:LIMIT]:
    if d['i'] % nparts != part: continue
    for k, (p, q) in enumerate(d['rho']):
        if (d['i'], k) in done: continue
        t0 = time.time()
        r = subprocess.run([os.path.join(HERE, EXE + '.exe'), maxprint, rowlimit, '0'], input=inp(d['A'], p, q), capture_output=True, text=True)
        lines = r.stdout.strip().splitlines()
        res = [l for l in lines if l.startswith('RESULT')]
        if r.returncode != 0 or not res:
            print('ERROR', d['i'], k, r.returncode, r.stderr[:300], flush=True); sys.exit(1)
        w = res[0].split(); st = {w[i]: w[i + 1] for i in range(1, len(w) - 1, 2)}
        rec = dict(i=d['i'], k=k, y=int(st.get('y', st.get('ybij', -1))), g=int(st.get('g', st.get('x', -1))), f=int(st['f']), row0=int(st['row0']), all=int(st['all']),
                   ms=int(st['ms']), prio=st['prio'], fails=[l for l in lines if l.startswith('FAILS')][0],
                   surv=[l for l in lines if l.startswith('SURV')])
        with open(out, 'a') as fo: fo.write(json.dumps(rec) + '\n')
        print(f"i={d['i']} k={k} y={rec['y']} g={rec['g']} f={rec['f']} row0={rec['row0']} all={rec['all']} {rec['ms']}ms {rec['prio']}", flush=True)
