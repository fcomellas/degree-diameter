// Tabu / local search for Cayley graphs of degree D (default 13) and diameter 3,
// with incremental evaluation of single-unit replacements.
// Build:  gcc -O3 -march=native -o search2 search2.c
// Usage:  ./search2 groupfile seconds_per_group seed tlist mode [D] [restart_secs] [extra...]
//   groupfile : groups as right-regular permutation representations (written by export.g / genmeta.py)
//   tlist     : comma-separated numbers t of involutions in the generating set (D - t must be even)
//   mode 0: random position, best candidate (sideways moves allowed)
//   mode 1: full-neighbourhood tabu search (the one used for all results)
//   mode 2: tabu search with coverage weights on uncovered elements
//   mode 3: exhaustive two-unit repair from given units  (extra = the units)
//   mode 4: collect solutions; extra = output prefix, writes <prefix>_sols.txt and <prefix>_g6.txt
//   mode 9: self-test of the incremental evaluation
// Environment overrides: TENURE (tabu tenure, default 7 + number of units), STALL (iterations without
// improvement before a random perturbation, default 400).
// A "unit" is either an involution or a representative x of a pair {x, x^-1}; units are 0-based
// element indices of the group file, which for SmallGroups are positions in AsSSortedList(G).
// On success (modes 0-2) the solution and its edge list are written to found/ (directory must exist).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 2100
typedef uint16_t u16;

static int N, e0;
static u16 *tm;        // tm[y*N+x] = x*y   (right multiplication by y)
static u16 *lm;        // lm[y*N+x] = y*x   (left multiplication by y)
static u16 inv_[MAXN];
static int invols[MAXN], ninv;
static int pairs[MAXN], npairs;
static int isinv[MAXN];
static int D = 13;

static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int rndn(int n) { return (int)(rnd() % (uint64_t)n); }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static inline int MUL(int a, int b) { return tm[(size_t)b * N + a]; }

static int stamp[MAXN], st = 0;
static int b2[MAXN];

static int eval_set(const int *S, int ns) {
  st++;
  int cnt = 0, nb2 = 0;
  stamp[e0] = st; b2[nb2++] = e0; cnt++;
  for (int i = 0; i < ns; i++) if (stamp[S[i]] != st) { stamp[S[i]] = st; b2[nb2++] = S[i]; cnt++; }
  for (int j = 0; j < ns; j++) {
    const u16 *R = tm + (size_t)S[j] * N;
    for (int i = 0; i < ns; i++) { int x = R[S[i]]; if (stamp[x] != st) { stamp[x] = st; b2[nb2++] = x; cnt++; } }
  }
  for (int j = 0; j < ns; j++) {
    const u16 *R = tm + (size_t)S[j] * N;
    for (int i = 0; i < nb2; i++) { int x = R[b2[i]]; if (stamp[x] != st) { stamp[x] = st; cnt++; } }
  }
  return cnt;
}

// ---------- incremental base ----------
static int base_st;           // stamp marking Ball3(S')
static int c0;
static int Sp[32], nsp;       // S'
static int B2p[MAXN], nb2p;   // Ball2(S') list
static int mark0[MAXN];       // mark0[g]==base_id if in Ball3(S')
static int base_id = 0;
static int st2[MAXN], st2c = 0;
static long W[MAXN]; static long c0w, lastw; static int useW = 0;

static void build_base(const int *S, int ns) {
  base_id++;
  nsp = ns; memcpy(Sp, S, sizeof(int) * ns);
  int cnt = 0; nb2p = 0;
  mark0[e0] = base_id; B2p[nb2p++] = e0; cnt++;
  for (int i = 0; i < ns; i++) if (mark0[S[i]] != base_id) { mark0[S[i]] = base_id; B2p[nb2p++] = S[i]; cnt++; }
  for (int j = 0; j < ns; j++) {
    const u16 *R = tm + (size_t)S[j] * N;
    for (int i = 0; i < ns; i++) { int x = R[S[i]]; if (mark0[x] != base_id) { mark0[x] = base_id; B2p[nb2p++] = x; cnt++; } }
  }
  for (int j = 0; j < ns; j++) {
    const u16 *R = tm + (size_t)S[j] * N;
    for (int i = 0; i < nb2p; i++) { int x = R[B2p[i]]; if (mark0[x] != base_id) { mark0[x] = base_id; cnt++; } }
  }
  c0 = cnt;
  if (useW) { c0w = 0; for (int g = 0; g < N; g++) if (mark0[g] == base_id) c0w += W[g]; }
}

#define ADD(g) do { int _g = (g); if (mark0[_g] != base_id && st2[_g] != st2c) { st2[_g] = st2c; nw++; nww += W[_g]; } } while (0)

// number of new elements when adding unit x (pair {x,x^-1} if !invol, else {x})
static int eval_add(int x) {
  st2c++;
  int nw = 0; long nww = 0;
  int T[2], nt;
  T[0] = x; nt = 1;
  if (!isinv[x]) { T[1] = inv_[x]; nt = 2; }
  for (int q = 0; q < nt; q++) {
    int t = T[q];
    const u16 *L = lm + (size_t)t * N;   // t*y
    const u16 *R = tm + (size_t)t * N;   // y*t
    for (int i = 0; i < nb2p; i++) { int y = B2p[i]; ADD(L[y]); ADD(R[y]); }
    // a t b
    for (int a = 0; a < nsp; a++) {
      int at = R[Sp[a]];
      for (int b = 0; b < nsp; b++) ADD(tm[(size_t)Sp[b] * N + at]);
      // t a t'
      for (int q2 = 0; q2 < nt; q2++) ADD(MUL(L[Sp[a]], T[q2]));
    }
  }
  if (nt == 2) {
    int z2[2] = { MUL(x, x), MUL(inv_[x], inv_[x]) };
    for (int q = 0; q < 2; q++) {
      int z = z2[q];
      ADD(z);
      const u16 *L = lm + (size_t)z * N, *R = tm + (size_t)z * N;
      for (int a = 0; a < nsp; a++) { ADD(L[Sp[a]]); ADD(R[Sp[a]]); }
      ADD(MUL(z, T[q]));  // x^3, x^-3
    }
  }
  lastw = c0w + nww;
  return c0 + nw;
}

static int nunits, tcur;
static int Sbuf[32];
static int expand_skip(const int *U, int skip, int *S) {
  int ns = 0;
  for (int i = 0; i < nunits; i++) {
    if (i == skip) continue;
    S[ns++] = U[i];
    if (i >= tcur) S[ns++] = inv_[U[i]];
  }
  return ns;
}
static int eval_units(const int *U) { int ns = expand_skip(U, -1, Sbuf); return eval_set(Sbuf, ns); }

static int read_group(FILE *f, int *gn, int *gid) {
  int n, id, NN, k, ee;
  char tag[16];
  if (fscanf(f, "%15s %d %d %d %d %d", tag, &n, &id, &NN, &k, &ee) != 6) return 0;
  N = NN; e0 = ee; *gn = n; *gid = id;
  int *gp = malloc(sizeof(int) * k * N);
  for (int g = 0; g < k; g++) for (int i = 0; i < N; i++) if (fscanf(f, "%d", &gp[g * N + i]) != 1) return 0;
  if (tm) { free(tm); free(lm); }
  tm = malloc(sizeof(u16) * (size_t)N * N);
  lm = malloc(sizeof(u16) * (size_t)N * N);
  char *vis = calloc(N, 1);
  int *queue = malloc(sizeof(int) * N);
  int qh = 0, qt = 0;
  for (int i = 0; i < N; i++) tm[(size_t)e0 * N + i] = i;
  vis[e0] = 1; queue[qt++] = e0;
  while (qh < qt) {
    int y = queue[qh++];
    u16 *ry = tm + (size_t)y * N;
    for (int g = 0; g < k; g++) {
      int *pg = gp + g * N;
      int z = pg[ry[e0]];
      if (!vis[z]) {
        vis[z] = 1; queue[qt++] = z;
        u16 *rz = tm + (size_t)z * N;
        for (int i = 0; i < N; i++) rz[i] = pg[ry[i]];
      }
    }
  }
  if (qt != N) { fprintf(stderr, "closure failed %d/%d\n", qt, N); exit(1); }
  for (int y = 0; y < N; y++) for (int x = 0; x < N; x++) lm[(size_t)x * N + y] = tm[(size_t)y * N + x];
  for (int y = 0; y < N; y++) { u16 *ry = tm + (size_t)y * N; for (int x = 0; x < N; x++) if (ry[x] == e0) { inv_[y] = x; break; } }
  ninv = npairs = 0;
  for (int x = 0; x < N; x++) {
    isinv[x] = (x != e0 && inv_[x] == x);
    if (x == e0) continue;
    if (inv_[x] == x) invols[ninv++] = x;
    else if (x < inv_[x]) pairs[npairs++] = x;
  }
  free(gp); free(vis); free(queue);
  return 1;
}

static int inU(const int *U, int x, int skip) {
  for (int j = 0; j < nunits; j++) if (j != skip && U[j] == x) return 1;
  return 0;
}

static void random_units(int *U, int t) {
  for (int i = 0; i < nunits; i++) {
    int x, dup;
    do { x = (i < t) ? invols[rndn(ninv)] : pairs[rndn(npairs)]; dup = 0; for (int j = 0; j < i; j++) if (U[j] == x) dup = 1; } while (dup);
    U[i] = x;
  }
}

static void selftest(void) {
  for (int rep = 0; rep < 2000; rep++) {
    int t = 1 + 2 * rndn(3); if (t > ninv) t = 1;
    tcur = t; nunits = t + (D - t) / 2;
    int U[16]; random_units(U, t);
    int full = eval_units(U);
    int i = rndn(nunits);
    int ns = expand_skip(U, i, Sbuf); build_base(Sbuf, ns);
    int v = eval_add(U[i]);
    if (v != full) { printf("MISMATCH %d %d (i=%d t=%d)\n", v, full, i, t); exit(1); }
  }
  printf("selftest ok\n");
}

static int tabu_until[MAXN];
static long iter_global = 0;

// mode 0: random position local search with sideways + perturbation
// mode 1: tabu search over the full neighbourhood
static int run(int mode, int t, double tend, int *bestU, long *evals) {
  tcur = t; nunits = t + (D - t) / 2;
  int U[16];
  random_units(U, t);
  int cur = eval_units(U); (*evals)++;
  int best = cur; memcpy(bestU, U, sizeof(int) * nunits);
  int cand[2 * MAXN], ncand;
  int stall = 0;
  memset(tabu_until, 0, sizeof(int) * N);
  useW = (mode == 2);
  for (int g = 0; g < N; g++) W[g] = 1;
  long it = 0;
  int tenure = 7 + nunits;
  { const char *e = getenv("TENURE"); if (e) tenure = atoi(e); }
  int stall_lim = (mode == 2 ? 2000 : 400);
  { const char *e = getenv("STALL"); if (e) stall_lim = atoi(e); }
  while (now() < tend) {
    it++;
    if (mode == 0) {
      int i = rndn(nunits);
      int ns = expand_skip(U, i, Sbuf); build_base(Sbuf, ns);
      int pool = (i < t) ? ninv : npairs; int *src = (i < t) ? invols : pairs;
      int bv = -1; ncand = 0;
      for (int c = 0; c < pool; c++) {
        int x = src[c];
        if (inU(U, x, i)) continue;
        int v = eval_add(x); (*evals)++;
        if (v > bv) { bv = v; ncand = 0; cand[ncand++] = x; } else if (v == bv) cand[ncand++] = x;
      }
      if (bv > cur) { stall = 0; } else stall++;
      if (bv >= cur) { U[i] = cand[rndn(ncand)]; cur = bv; }
      if (stall > 30 + 4 * nunits) {
        int k = 1 + rndn(2);
        for (int r = 0; r < k; r++) {
          int j = rndn(nunits), x;
          do { x = (j < t) ? invols[rndn(ninv)] : pairs[rndn(npairs)]; } while (inU(U, x, j));
          U[j] = x;
        }
        cur = eval_units(U); (*evals)++; stall = 0;
      }
    } else {
      // full neighbourhood (mode 1) / weighted (mode 2): best non-tabu move (aspiration if beats best)
      int bv = -1; ncand = 0; long bw = -1;
      for (int i = 0; i < nunits; i++) {
        int ns = expand_skip(U, i, Sbuf); build_base(Sbuf, ns);
        int pool = (i < t) ? ninv : npairs; int *src = (i < t) ? invols : pairs;
        for (int c = 0; c < pool; c++) {
          int x = src[c];
          if (x == U[i] || inU(U, x, i)) continue;
          int v = eval_add(x); (*evals)++;
          if (tabu_until[x] > it && v <= best) continue;
          if (mode == 2) {
            if (v > best) lastw += 1000000000L;   // aspiration / improvement
            if (lastw > bw) { bw = lastw; bv = v; ncand = 0; cand[ncand++] = i * 4096 + x; }
            else if (lastw == bw && ncand < 2 * MAXN) cand[ncand++] = i * 4096 + x;
            continue;
          }
          if (v > bv) { bv = v; ncand = 0; cand[ncand++] = i * 4096 + x; } else if (v == bv && ncand < 2 * MAXN) cand[ncand++] = i * 4096 + x;
        }
      }
      if (ncand == 0) { memset(tabu_until, 0, sizeof(int) * N); continue; }
      int pick = cand[rndn(ncand)];
      int i = pick / 4096, x = pick % 4096;
      tabu_until[U[i]] = it + tenure + rndn(5);
      U[i] = x; cur = bv;
      if (mode == 2) {
        cur = eval_units(U); (*evals)++;
        for (int g = 0; g < N; g++) if (stamp[g] != st) W[g] += 1;
      }
      if (cur > best) stall = 0; else stall++;
      if (stall > stall_lim) {
        for (int r = 0; r < 3; r++) {
          int j = rndn(nunits), y;
          do { y = (j < t) ? invols[rndn(ninv)] : pairs[rndn(npairs)]; } while (inU(U, y, j));
          U[j] = y;
        }
        cur = eval_units(U); (*evals)++; stall = 0;
      }
    }
    if (cur > best) {
      best = cur; memcpy(bestU, U, sizeof(int) * nunits);
      if (best == N) return best;
    }
  }
  return best;
}

// exhaustive 2-unit replacement around U (t involution units first). returns best count; writes into U if solved
static int two_opt(int *U, int t, long *evals) {
  tcur = t; nunits = t + (D - t) / 2;
  int best = eval_units(U);
  int U2[16];
  for (int i = 0; i < nunits; i++) for (int j = i + 1; j < nunits; j++) {
    int pi = (i < t) ? ninv : npairs; int *si = (i < t) ? invols : pairs;
    int pj = (j < t) ? ninv : npairs; int *sj = (j < t) ? invols : pairs;
    memcpy(U2, U, sizeof(int) * nunits);
    for (int a = 0; a < pi; a++) {
      int x = si[a];
      U2[i] = x;
      if (inU(U2, x, i)) continue;
      U2[j] = -1;
      int ns = expand_skip(U2, j, Sbuf); build_base(Sbuf, ns);
      for (int b = 0; b < pj; b++) {
        int y = sj[b];
        if (inU(U2, y, j)) continue;
        int v = eval_add(y); (*evals)++;
        if (v > best) { best = v; }
        if (v == N) { U2[j] = y; memcpy(U, U2, sizeof(int) * nunits); return v; }
      }
    }
  }
  return best;
}

// write Cayley graph Cay(G,S) as graph6 line
static void write_g6(FILE *fo, const int *S, int ns) {
  static unsigned char adjbits[MAXN * MAXN / 8 + 8];
  memset(adjbits, 0, (size_t)N * N / 8 + 8);
  for (int x = 0; x < N; x++) for (int k = 0; k < ns; k++) {
    int y = tm[(size_t)S[k] * N + x];
    size_t p1 = (size_t)x * N + y, p2 = (size_t)y * N + x;
    adjbits[p1 >> 3] |= 1 << (p1 & 7); adjbits[p2 >> 3] |= 1 << (p2 & 7);
  }
  if (N <= 62) fputc(63 + N, fo);
  else { fputc(126, fo); fputc(63 + ((N >> 12) & 63), fo); fputc(63 + ((N >> 6) & 63), fo); fputc(63 + (N & 63), fo); }
  int acc = 0, nb = 0;
  for (int j = 1; j < N; j++) for (int i = 0; i < j; i++) {
    size_t p = (size_t)i * N + j;
    acc = (acc << 1) | ((adjbits[p >> 3] >> (p & 7)) & 1); nb++;
    if (nb == 6) { fputc(63 + acc, fo); acc = 0; nb = 0; }
  }
  if (nb) { acc <<= (6 - nb); fputc(63 + acc, fo); }
  fputc('\n', fo);
}

int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "usage: groupfile secs seed tlist mode [D] [restart_secs]\n"); return 1; }
  FILE *f = fopen(argv[1], "r");
  double secs = atof(argv[2]);
  rs = strtoull(argv[3], 0, 10) * 2654435761ULL + 88172645463325252ULL;
  for (int i = 0; i < 10; i++) rnd();
  int tl[16], ntl = 0;
  { char *p = strtok(argv[4], ","); while (p) { tl[ntl++] = atoi(p); p = strtok(0, ","); } }
  int mode = atoi(argv[5]);
  if (argc > 6) D = atoi(argv[6]);
  double rsecs = argc > 7 ? atof(argv[7]) : -1;
  int gn, gid;
  if (mode == 3) {   // two-opt from given units: argv[8..]
    read_group(f, &gn, &gid);
    int t = tl[0]; int U[16]; int nu = t + (D - t) / 2;
    for (int i = 0; i < nu; i++) U[i] = atoi(argv[8 + i]);
    long ev = 0; double t0 = now();
    tcur = t; nunits = nu;
    int start = eval_units(U);
    int v = two_opt(U, t, &ev);
    printf("%d %d two-opt start=%d best=%d def=%d evals=%ld time=%.1f units:", gn, gid, start, v, N - v, ev, now() - t0);
    for (int i = 0; i < nu; i++) printf(" %d", U[i]);
    printf("\n");
    return 0;
  }
  if (mode == 4) {   // collect many solutions per group; argv[8] = output prefix
    const char *pre = argv[8];
    while (read_group(f, &gn, &gid)) {
      int okt[16], nok = 0;
      for (int a = 0; a < ntl; a++) { int t = tl[a]; if (t <= ninv && (D - t) % 2 == 0 && (D - t) / 2 <= npairs) okt[nok++] = t; }
      if (!nok) continue;
      char fn1[256], fn2[256];
      snprintf(fn1, sizeof fn1, "%s_sols.txt", pre); snprintf(fn2, sizeof fn2, "%s_g6.txt", pre);
      FILE *fs = fopen(fn1, "a"), *fg = fopen(fn2, "a");
      double tend = now() + secs; long evals = 0; int nsol = 0, r = 0, runs = 0;
      int U[16];
      while (now() < tend) {
        int t = okt[r++ % nok];
        double ts = now() + rsecs; if (ts > tend) ts = tend;
        int v = run(1, t, ts, U, &evals); runs++;
        if (v == N) {
          nsol++;
          tcur = t; nunits = t + (D - t) / 2;
          int ns = expand_skip(U, -1, Sbuf);
          fprintf(fs, "%d %d t=%d units:", gn, gid, t);
          for (int i = 0; i < nunits; i++) fprintf(fs, " %d", U[i]);
          fprintf(fs, "\n"); fflush(fs);
          write_g6(fg, Sbuf, ns); fflush(fg);
        }
      }
      fclose(fs); fclose(fg);
      printf("%d %d nsol=%d runs=%d\n", gn, gid, nsol, runs); fflush(stdout);
    }
    return 0;
  }
  while (read_group(f, &gn, &gid)) {
    int okt[16], nok = 0;
    for (int a = 0; a < ntl; a++) {
      int t = tl[a];
      if (t > ninv || (D - t) % 2 || (D - t) / 2 > npairs) continue;
      okt[nok++] = t;
    }
    if (mode == 9) { selftest(); continue; }
    if (!nok) { printf("%d %d skip (ninv=%d)\n", gn, gid, ninv); fflush(stdout); continue; }
    double t0 = now(), tend = t0 + secs;
    int best = -1, bestt = 0, bU[16], U[16];
    long evals = 0;
    int r = 0;
    while (now() < tend && best < N) {
      int t = okt[r++ % nok];
      double sl = rsecs > 0 ? rsecs : secs / (2.0 * nok);
      double tslice = now() + sl; if (tslice > tend) tslice = tend;
      int v = run(mode, t, tslice, U, &evals);
      if (v > best) { best = v; bestt = t; memcpy(bU, U, sizeof(U)); }
    }
    printf("%d %d N=%d ninv=%d best=%d def=%d t=%d evals=%ld time=%.1f units:", gn, gid, N, ninv, best, N - best, bestt, evals, now() - t0);
    for (int i = 0; i < bestt + (D - bestt) / 2; i++) printf(" %d", bU[i]);
    printf("\n");
    fflush(stdout);
    if (best == N) {   // save solution + edge list (vertices = indices of the regular representation)
      char fn[256];
      int ns = (tcur = bestt, nunits = bestt + (D - bestt) / 2, expand_skip(bU, -1, Sbuf));
      snprintf(fn, sizeof fn, "found/edges_%d_3_%d_id%d_seed%s.txt", D, N, gid, argv[3]);
      FILE *fo = fopen(fn, "w");
      for (int x = 0; x < N; x++) for (int k = 0; k < ns; k++) { int y = tm[(size_t)Sbuf[k] * N + x]; if (x < y) fprintf(fo, "%d %d\n", x, y); }
      fclose(fo);
      snprintf(fn, sizeof fn, "found/sol_%d_3_%d_id%d_seed%s.txt", D, N, gid, argv[3]);
      fo = fopen(fn, "w");
      fprintf(fo, "order %d group_id %d t %d units", N, gid, bestt);
      for (int i = 0; i < nunits; i++) fprintf(fo, " %d", bU[i]);
      fprintf(fo, "\n");
      fclose(fo);
    }
  }
  return 0;
}
