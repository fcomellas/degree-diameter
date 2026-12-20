# check_edges.py file : verifies simple regular graph, prints degree, order, diameter (BFS from every vertex)
import sys
from collections import deque
E = [tuple(map(int, l.split())) for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
n = 1 + max(max(e) for e in E)
adj = [set() for _ in range(n)]
for u, v in E:
    assert u != v, "loop"
    assert v not in adj[u], "multi-edge"
    adj[u].add(v); adj[v].add(u)
degs = {len(a) for a in adj}
diam = 0
for s in range(n):
    dist = [-1] * n; dist[s] = 0; q = deque([s])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if dist[y] < 0: dist[y] = dist[x] + 1; q.append(y)
    assert min(dist) >= 0, "disconnected"
    diam = max(diam, max(dist))
print(f"{sys.argv[1]}: vertices={n} edges={len(E)} degrees={sorted(degs)} diameter={diam}")
