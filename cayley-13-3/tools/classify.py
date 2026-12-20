# classify.py prefix_glob outdir
# Reads <prefix>_sols.txt / <prefix>_g6.txt pairs, canonically labels with nauty-labelg,
# groups solutions into isomorphism classes, writes one checked edge list per class,
# computes |Aut| with dreadnaut, and prints a summary.
import sys, glob, subprocess, os, re
from collections import deque, defaultdict

def decode(line):
    b = [c - 63 for c in line.strip().encode()]
    if b[0] == 63:
        n = (b[1] << 12) | (b[2] << 6) | b[3]; b = b[4:]
    else:
        n = b[0]; b = b[1:]
    adj = [[] for _ in range(n)]
    p = 0; bits = []
    for v in b:
        for k in range(5, -1, -1): bits.append((v >> k) & 1)
    for j in range(1, n):
        for i in range(j):
            if bits[p]: adj[i].append(j); adj[j].append(i)
            p += 1
    return n, adj

def diameter(n, adj):
    d = 0
    for s in range(n):
        dist = [-1] * n; dist[s] = 0; q = deque([s])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if dist[y] < 0: dist[y] = dist[x] + 1; q.append(y)
        if min(dist) < 0: return -1
        d = max(d, max(dist))
    return d

def autsize(n, adj):
    inp = "$=0 n=%d g\n" % n
    inp += "\n".join(" ".join(str(y) for y in adj[i] if y > i) + (";" if i < n - 1 else ".") for i in range(n))
    inp += "\nx q\n"
    out = subprocess.run(["dreadnaut"], input=inp, capture_output=True, text=True).stdout
    m = re.search(r"grpsize=([0-9.e+]+)", out)
    return m.group(1) if m else "?"

prefix_glob, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
records = []   # (canon, g6, solline)
for sf in sorted(glob.glob(prefix_glob + "_sols.txt")):
    gf = sf.replace("_sols.txt", "_g6.txt")
    sols = [l.rstrip("\n") for l in open(sf) if l.strip()]
    g6 = [l.rstrip("\n") for l in open(gf) if l.strip()]
    if len(sols) != len(g6):
        print("WARNING length mismatch", sf, len(sols), len(g6))
        k = min(len(sols), len(g6)); sols, g6 = sols[:k], g6[:k]
    canon = subprocess.run(["nauty-labelg", "-q"], input="\n".join(g6) + "\n", capture_output=True, text=True).stdout.split()
    assert len(canon) == len(g6)
    records += list(zip(canon, g6, sols))

classes = defaultdict(list)
for c, g, s in records: classes[c].append((g, s))
order = sorted(classes, key=lambda c: -len(classes[c]))
print(f"{len(records)} solutions, {len(classes)} isomorphism classes")
for k, c in enumerate(order, 1):
    lst = classes[c]
    groups = sorted({int(s.split()[1]) for _, s in lst})
    distinct_sets = len({s for _, s in lst})
    n, adj = decode(lst[0][0])
    diam = diameter(n, adj)
    degs = sorted({len(a) for a in adj})
    aut = autsize(n, adj)
    fn = os.path.join(outdir, f"class{k}_edges.txt")
    with open(fn, "w") as f:
        for i in range(n):
            for j in adj[i]:
                if i < j: f.write(f"{i} {j}\n")
    with open(os.path.join(outdir, f"class{k}_gensets.txt"), "w") as f:
        for s in sorted({s for _, s in lst}): f.write(s + "\n")
    print(f"class {k}: hits={len(lst)} distinct_gensets={distinct_sets} groups={groups} n={n} deg={degs} diam={diam} |Aut|={aut}  -> {fn}")
