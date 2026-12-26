"""Integer linear algebra for the completion examples in PC-10980.

Stay on a subset of the calibration labels and add a noncommuting rational
probe. The proof shows that all other labels preserve the displayed solution.
The matrices are scaled by common integer denominators, which cancel in
commutators and the paired restriction equations.
"""
from itertools import product
from math import gcd


def transpose(a):
    return {(j,i):v for (i,j),v in a.items()}


def index_rows(a):
    rows = {}
    for (i,j),v in a.items():
        rows.setdefault(i,[]).append((j,v))
    return rows


def multiply(a,b):
    entries = {}
    rows = index_rows(b)
    for (i,k),v in a.items():
        for j,w in rows.get(k,()):
            entries[i,j] = entries.get((i,j),0) + v*w
    return {key:v for key,v in entries.items() if v}


def bit_unit(registers,axis,u,v):
    index = {z:i for i,z in enumerate(registers)}
    return {(index[z[:axis]+(u,)+z[axis+1:]],j):1
            for j,z in enumerate(registers) if z[axis]==v}


def lifted(a,n):
    return {(i+t*n,j+t*n):v for (i,j),v in a.items() for t in range(2)}


def constraints(a,n,commute=True,rhs=None):
    # Variables x_ij form a matrix on R. Impose [I_2 tensor x, a] = 0,
    # or (I_2 tensor x) a = RHS when checking prescribed restrictions.
    equations = {}
    for (i,j),v in a.items():
        for k in range(n):
            var = k*n+i%n
            row = equations.setdefault((i//n*n+k,j),{})
            row[var] = row.get(var,0)+v
            if commute:
                var = j%n*n+k
                row = equations.setdefault((i,j//n*n+k),{})
                row[var] = row.get(var,0)-v
    if rhs:
        for coord,v in rhs.items():
            equations.setdefault(coord,{})[n*n] = -v
    for row in equations.values():
        if row:
            yield {k:v for k,v in row.items() if v}


def insert(rows,basis):
    # Integral, fraction-free sparse elimination with exact gcd reduction.
    for row in rows:
        while row:
            pivot = min(row)
            if pivot not in basis:
                divisor = 0
                for value in row.values():
                    divisor = gcd(divisor,value)
                basis[pivot] = {j:a//divisor for j,a in row.items()}
                break
            previous = basis[pivot]
            a,b = row[pivot],previous[pivot]
            row = {j:t for j in row.keys()|previous.keys()
                   if (t:= b*row.get(j,0)-a*previous.get(j,0))}


def controls():
    # Z uses the first qubit as a control. Final probe has denominator five.
    for den,v in [(1,[[1,0],[0,1]]),(1,[[0,1],[1,0]]),
                  (1,[[1,0],[0,-1]]),(5,[[3,4],[4,-3]])]:
        a = {(0,0):den,(1,1):den}
        a.update({(2+i,2+j):v[i][j] for i,j in product(range(2),repeat=2) if v[i][j]})
        assert multiply(a,transpose(a)) == {(i,i):den*den for i in range(4)}
        yield a


def lugano_data():
    # H is (pA,pB,pC,eC,a,b). L tensor R is (fC,pA,pB,a,b,c).
    states = list(product(range(2),repeat=6))
    remainder = list(product(range(2),repeat=5))
    index = {state:i for i,state in enumerate(states)}
    units = list(product(range(2),repeat=2))
    for probe in controls():
        v = {}
        sectors = [{},{}]
        for j,(pa,pb,pc,e,a,b) in enumerate(states):
            for f,c in units:
                z = probe.get((2*f+c,2*(pc^((1-a)*b))+e),0)
                if z:
                    v[index[f,pa,pb,a,b,c],j] = z
                z = probe.get((2*f+c,2*pc+e),0)
                if z:
                    sectors[c][index[pa,pb,f,c,a,b],j] = z
        def push(op):
            return multiply(multiply(v,op),transpose(v))
        q = [multiply(transpose(g),g) for g in sectors]
        t = [push(g) for g in q]
        b = [[push(bit_unit(states,4+j,u,w)) for u,w in units] for j in (0,1)]
        d = [[push(multiply(q[j],bit_unit(states,j,u,w))) for u,w in units] for j in (0,1)]
        for j in (0,1):
            for (u,w),rhs in zip(units,d[j]):
                candidate = lifted(bit_unit(remainder,j,u,w),32)
                assert multiply(candidate,t[j]) == rhs
        yield t,b,d


contexts = list(lugano_data())
first = contexts[0][0][0]
last = contexts[-1][0][0]
assert multiply(first,last) != multiply(last,first)
for j in (0,1):
    n = 32
    basis = {}
    for t,b,d in contexts:
        for g in t+b[j]+d[1-j]:
            insert(constraints(g,n),basis)
    algebra_dimension = n*n-len(basis)
    kernel = basis.copy()
    for t,b,d in contexts:
        insert(constraints(t[j],n,False),kernel)
    kernel_dimension = n*n-len(kernel)
    for k in range(4):
        image = basis.copy()
        for t,b,d in contexts:
            insert(constraints(t[j],n,False,d[j][k]),image)
        assert n*n not in image
    assert (algebra_dimension,kernel_dimension)==(24,4)
    print("Lugano wire",j,"algebra dimension",algebra_dimension,
          "kernel dimension",kernel_dimension,"all image tests passed")


def check_serial(oa,ob,wrong_first):
    states = list(product(range(2),range(oa),range(ob),range(2)))
    n = 2*oa*ob
    eye = {(i,i):1 for i in range(2*n)}
    first = [bit_unit(states,0 if wrong_first else 3,u,v) for u,v in product(range(2),repeat=2)]
    for j,count in enumerate((oa,ob)):
        own = [bit_unit(states,j+1,u,v) for u,v in product(range(count),repeat=2)]
        basis = {}
        for g in own+(first if j else []):
            insert(constraints(g,n),basis)
        if j == 0:
            assert n*n-len(basis) == (2*ob)**2
            for target in first:
                test = basis.copy()
                insert(constraints(eye,n,False,target),test)
                assert (n*n in test)==wrong_first
        elif not wrong_first:
            assert n*n-len(basis) == oa**2
    print("Serial returns",oa,ob,"wrong start" if wrong_first else "specified start",
          "image failure" if wrong_first else ("kernel failure" if oa%2 else "valid"))


check_serial(2,2,False)
check_serial(2,2,True)
check_serial(3,4,False)
