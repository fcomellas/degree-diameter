# Generate split metacyclic groups Z_m x|_r Z_n (r^n = 1 mod m), one rep per cyclic subgroup <r>,
# require ord(r) in allowed set (default: ord(r)==n). Output GROUP format for search2.
# usage: python3 genmeta.py Nmin Nmax outfile [fullonly=1]
import sys, math
Nmin, Nmax, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
fullonly = int(sys.argv[4]) if len(sys.argv) > 4 else 1
def order(r, m):
    k, x = 1, r % m
    while x != 1:
        x = x * r % m; k += 1
    return k
f = open(out, 'w')
cnt = 0
for N in range(Nmin, Nmax + 1):
    if N % 2: continue
    for n in range(2, N):
        if N % n: continue
        m = N // n
        if m < 3: continue
        units = [r for r in range(2, m) if math.gcd(r, m) == 1]
        seen = set()
        for r in units:
            o = order(r, m)
            if n % o: continue
            if fullonly and o != n: continue
            if not fullonly and o < 2: continue
            sub = frozenset(pow(r, k, m) for k in range(o))
            if sub in seen: continue
            seen.add(sub)
            # element (x,y) -> index y*m + x ; right mult by a=(1,0): (x + r^y, y); by b=(0,1): (x, y+1)
            ry = [pow(r, y, m) for y in range(n)]
            pa = [0] * N; pb = [0] * N
            for y in range(n):
                for x in range(m):
                    i = y * m + x
                    pa[i] = y * m + (x + ry[y]) % m
                    pb[i] = ((y + 1) % n) * m + x
            gid = m * 100000 + r   # encode m and r in id
            f.write(f"GROUP {N} {gid} {N} 2 0\n")
            f.write(" ".join(map(str, pa)) + "\n")
            f.write(" ".join(map(str, pb)) + "\n")
            cnt += 1
print(cnt, "groups")
