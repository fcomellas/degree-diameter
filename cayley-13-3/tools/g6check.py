import sys
from collections import deque
def decode(line):
    b = [c - 63 for c in line.strip().encode()]
    if b[0] == 63: n = (b[1] << 12) | (b[2] << 6) | b[3]; b = b[4:]
    else: n = b[0]; b = b[1:]
    bits = []
    for v in b:
        for k in range(5, -1, -1): bits.append((v >> k) & 1)
    adj = [[] for _ in range(n)]; p = 0
    for j in range(1, n):
        for i in range(j):
            if bits[p]: adj[i].append(j); adj[j].append(i)
            p += 1
    return n, adj
if __name__ == "__main__":
  for line in open(sys.argv[1]):
      n, adj = decode(line)
      dist = [-1]*n; dist[0] = 0; q = deque([0])
      while q:
          x = q.popleft()
          for y in adj[x]:
              if dist[y] < 0: dist[y] = dist[x]+1; q.append(y)
      print(n, sorted({len(a) for a in adj}), "ecc(0)=", max(dist), "edges=", sum(map(len, adj))//2)
