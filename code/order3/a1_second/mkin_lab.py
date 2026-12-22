"""stdin for rowcount.exe from a lab json entry: python -I mkin_lab.py lab.json key group pi_json_tag i k"""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grp
lab = json.load(open(sys.argv[1]))[sys.argv[2]]
gname = sys.argv[3]
G = grp.f25() if gname == 'f25' else grp.zp(int(gname[1:].split('x')[0]), int(gname.split('x')[1]))
if len(sys.argv) > 6:
    d = json.load(open(f'rho_{sys.argv[4]}.json'))[int(sys.argv[5])]; p, q = d['rho'][int(sys.argv[6])]
else:
    p, q = lab['pi'], lab['pip']
s = [str(G['N'])] + [' '.join(map(str, r)) for r in G['add']] + [' '.join(map(str, G['al'])), str(G['e1'])]
s += [' '.join(map(str, r)) for r in lab['A']] + [' '.join(map(str, p)), ' '.join(map(str, q))]
for k in ('y', 'x', 'g', 'f'): s.append(' '.join(map(str, lab[k])))
print('\n'.join(s))
