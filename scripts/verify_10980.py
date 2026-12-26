"""Exact modular checks for the two-slot circuit construction in PC-10980.

Use both embeddings of the imaginary unit into the prime field, so conjugation
pairs the two evaluations. A nonzero minor after reduction certifies nonzero
rank over the original algebraic field. Equality modulo one prime alone does
not certify a symbolic identity.
"""
from itertools import product

prime = 1009


def square_root(k):
    return next(x for x in range(prime) if (x*x-k) % prime == 0)


def unit(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(x):
    return list(map(list, zip(*x)))


def mul(x,y):
    cols = transpose(y)
    return [[sum(a*b for a,b in zip(row,col)) % prime for col in cols] for row in x]


def combine(x,y,factor):
    return [[(a+factor*b) % prime for a,b in zip(left,right)] for left,right in zip(x,y)]


def eliminate(x, size):
    a = [row[:] for row in x]
    r = 0
    for col in range(size):
        pivot = next((k for k in range(r,len(a)) if a[k][col] % prime),None)
        if pivot is None:
            continue
        a[r],a[pivot] = a[pivot],a[r]
        inverse = pow(a[r][col],-1,prime)
        a[r] = [u*inverse % prime for u in a[r]]
        for k in range(len(a)):
            if k != r and a[k][col]:
                weight = a[k][col]
                a[k] = [(u-weight*v) % prime for u,v in zip(a[k],a[r])]
        r += 1
    return r,a


def cayley(k,step):
    eye = unit(len(k))
    minus = combine(eye,k,-step)
    plus = combine(eye,k,step)
    rank, reduced = eliminate([r+s for r,s in zip(minus,plus)],len(k))
    assert rank == len(k)
    return [r[len(k):] for r in reduced]


def spin(o,imag):
    x = [[[0]*o for _ in range(o)] for _ in range(3)]
    half = pow(2,-1,prime)
    for n in range(o):
        x[2][n][n] = -imag*(o-1-2*n)*half % prime
        if n:
            c = square_root(n*(o-n))*half % prime
            x[0][n-1][n] = x[0][n][n-1] = -imag*c % prime
            x[1][n-1][n] = -c % prime
            x[1][n][n-1] = c
    for a in range(3):
        b = (a+1)%3
        assert combine(mul(x[a],x[b]),mul(x[b],x[a]),-1) == x[(a+2)%3]
    return x


def traceless_basis(i,imag):
    h = []
    for a in range(i):
        for b in range(a):
            for t in (1,imag):
                q = [[0]*i for _ in range(i)]
                q[b][a] = t
                q[a][b] = 1 if t == 1 else -t
                h.append(q)
        if a:
            q = [[0]*i for _ in range(i)]
            q[0][0] = 1
            q[a][a] = -1
            h.append(q)
    return h


def columns(block):
    # Entries are (row, spin index, real coefficient).
    for k in range(block):
        links = []
        for a in range(3):
            if block == 4 and k == 0:
                links.append((a+1,a,1))
            elif k == a+block-3:
                if block == 4:
                    links.append((0,a,-1))
            else:
                j = k-(block-3)
                links.append((3-j-a+block-3,a,1 if j == (a+1)%3 else -1))
        yield links


def probes(i,o,imag,step):
    h = traceless_basis(i,imag)
    x = spin(o,imag)
    r = i*i-1
    blocks = [3]*(r//3) if r%3 == 0 else [4,4]+[3]*((r-8)//3)
    z = [unit(i*o)]
    offset = 0
    for b in blocks:
        for links in columns(b):
            generator = [[sum(c*h[offset+row][u//o][v//o]*x[a][u%o][v%o]
                                 for row,a,c in links) % prime for v in range(i*o)]
                         for u in range(i*o)]
            z.append(cayley(generator,step))
        offset += b
    return z


def coefficient_rows(z,zbar,i,o):
    for u,v in product(range(o), repeat=2):
        yield [sum(zbar[c*o+a][s*o+u]*z[c*o+b][t*o+v] for c in range(i)) % prime
               for s,t,a,b in product(range(i),range(i),range(o),range(o))]


qubit = None
for i,o in [(2,2),(2,3),(3,2),(3,3),(4,2),(4,4),(6,2)]:
    for exponent in (1,2):
        step = pow(2,-exponent,prime)
        z,zbar = [probes(i,o,imag,step) for imag in (square_root(-1),-square_root(-1))]
        assert len(z) == i*i
        rows = []
        for a,b in zip(z,zbar):
            assert mul(transpose(b),a) == unit(i*o)
            rows.extend(coefficient_rows(a,b,i,o))
        rank,_ = eliminate(rows,(i*o)**2)
        print((i,o),"exponent",exponent,"probe count",len(z),"coefficient rank",rank)
        if rank == 1+i*i*(o*o-1):
            break
    assert rank == 1+i*i*(o*o-1)
    if (i,o) == (2,2):
        qubit = z,zbar

# Check all 4^3 linked Lugano tensors over the prime field. A column is
# indexed by (p,e), a row by the future record o and ancillary result f.
bits = list(product(range(2), repeat=3))
indices = list(product(bits,bits))


def lugano(out):
    a,b,c = out
    return (1-b)*c,(1-c)*a,(1-a)*b


def linked(gates):
    rows = []
    for out,f in indices:
        w = lugano(out)
        row = []
        for past,e in indices:
            v = 1
            for k in range(3):
                v *= gates[k][2*f[k]+out[k]][2*(past[k]^w[k])+e[k]]
            row.append(v % prime)
        rows.append(row)
    return rows


def sparse_gram(a,b):
    gram = [[0]*len(a) for _ in a]
    for row,bar in zip(a,b):
        r = [(k,v) for k,v in enumerate(row) if v]
        for j,y in enumerate(bar):
            if y:
                for k,x in r:
                    gram[j][k] += x*y
    return [[x % prime for x in r] for r in gram]


for labels in product(range(4),repeat=3):
    a,b = (linked([gates[k] for k in labels]) for gates in qubit)
    assert sparse_gram(a,b) == unit(64)
print("64 Lugano probe tuples passed the modular unitarity check.")

# Evaluate the spectator correction in §8 directly using each probe, without
# assuming in advance that the final map is the contraction of the permutation.
z,zbar = qubit
flip = [[int((i^2) == j) for j in range(4)] for i in range(4)]
for gate,bar in zip(z,zbar):
    correction = mul(mul(gate,flip),transpose(bar))
    for past,e,a,b in product(bits,range(2),range(2),range(2)):
        amp = [0]*16
        for fc,c in product(range(2),repeat=2):
            ia = past[0]^((1-b)*c)
            ib = past[1]^((1-c)*a)
            m = correction if (a,b) == (0,1) else unit(4)
            for k in range(4):
                amp[8*ia+4*ib+k] += m[k][2*fc+c]*gate[2*fc+c][2*past[2]+e]
        for ia,ib,fc,c in product(range(2),repeat=4):
            wa,wb,wc = lugano((a,b,c))
            expected = gate[2*fc+c][2*(past[2]^wc)+e] if (ia,ib) == (past[0]^wa,past[1]^wb) else 0
            assert amp[8*ia+4*ib+2*fc+c] % prime == expected
print("Spectator correction passed all 4096 qubit face amplitudes.")

# Exhaust the deterministic classical interventions, including constant maps.
for maps in product(list(product(range(2),repeat=2)), repeat=3):
    fixed = [out for out in bits if tuple(g[x] for g,x in zip(maps,lugano(out))) == out]
    assert len(fixed) == 1
print("All 64 binary deterministic interventions had a unique fixed point.")
