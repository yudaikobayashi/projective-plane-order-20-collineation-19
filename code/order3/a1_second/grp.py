"""Group tables for E with fixed-point-free alpha of order 3.  Z_p with alpha = x a;  F25 = F5[w]/(w^2+w+1), alpha = x w."""
def zp(p, a):
    add = [[(i + j) % p for j in range(p)] for i in range(p)]
    al = [(a * i) % p for i in range(p)]
    assert all(al[al[al[i]]] == i for i in range(p)) and all(al[i] != i for i in range(1, p))
    return dict(N=p, add=add, al=al, e1=1, name=f'Z{p}x{a}')
def f25():
    els = [(a, b) for a in range(5) for b in range(5)]          # a + b w
    idx = {e: i for i, e in enumerate(els)}
    add = [[idx[((x[0] + y[0]) % 5, (x[1] + y[1]) % 5)] for y in els] for x in els]
    # w*(a + b w) = a w + b w^2 = a w + b(-1 - w) = -b + (a - b) w
    al = [idx[((-b) % 5, (a - b) % 5)] for (a, b) in els]
    assert all(al[al[al[i]]] == i for i in range(25)) and all(al[i] != i for i in range(1, 25))
    return dict(N=25, add=add, al=al, e1=idx[(1, 0)], name='F25w', els=els, idx=idx)
