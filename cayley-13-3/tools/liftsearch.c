// liftsearch: very large neighbourhood search for Cayley graphs of degree D, diameter 3.
// G has a normal subgroup K with G/K = Q. A "Q-pattern" fixes, for every unit of the
// generating set (t involutions + (D-t)/2 pairs {x,x^-1}), the coset xK. This program
// enumerates ALL lifts of a Q-pattern (every choice of unit inside its coset), up to
// conjugation by K on the first unit, and reports the best deficiency and all solutions.
// Mode "nb" also tries every Q-pattern obtained by moving one unit to another coset.
//
// Usage: ./liftsearch groupfile cosetfile hfile t mode u_1 ... u_n   (hfile: automorphisms fixing all cosets, or - for conjugation by K)
//   cosetfile: N integers, coset index of each element (0-based element numbering)
//   mode: "fix" = lifts of the given pattern only; "nb" = also all 1-unit coset changes
// Prints: "PAT ... def=<best> sols=<k>" per pattern and "SOL units: ..." per solution.
#define main search2_main
#include "search2.c"
#undef main
#include <math.h>

static int coset[MAXN], ncos;
static int *cand[16], ncand[16];      // candidate elements for each unit
static int ucos[16], uinv[16], nun, tt;
static int cur[16];
static long leaves, nsols;
static int bestdef;
static int bestS_units[16];
static int Kel[MAXN], nK;

static void make_cands(int i, int c, int inv) {
  int n = 0;
  if (!cand[i]) cand[i] = malloc(sizeof(int) * MAXN);
  for (int x = 0; x < N; x++) {
    if (coset[x] != c || x == e0) continue;
    if (inv) { if (isinv[x]) cand[i][n++] = x; }
    else {
      if (isinv[x]) continue;
      int y = inv_[x];
      if (coset[y] == c && y < x) continue;   // pair already listed through y
      cand[i][n++] = x;
    }
  }
  ncand[i] = n;
}

static int conj_by(int k, int x) { return MUL(MUL(k, x), inv_[k]); }   // k x k^-1

// symmetry group H (automorphisms of G fixing every coset), as permutations of the elements
static int Hn; static u16 *Hp;
static int *St; static int nSt;                    // stabilizer of the level-0 choice (indices into H)
static int reps0[MAXN], nreps0, reps1[MAXN], nreps1;
static int seenb[MAXN], seenc = 0;
// orbit representatives of cand list c[0..n) under the H elements idx[0..m)
static int orbit_reps(const int *c, int n, int pairunit, const int *idx, int m, int *out) {
  seenc++; int k = 0;
  for (int a = 0; a < n; a++) {
    int x = c[a];
    if (seenb[x] == seenc) continue;
    out[k++] = x;
    for (int j = 0; j < m; j++) {
      int y = Hp[(size_t)idx[j] * N + x];
      seenb[y] = seenc;
      if (pairunit) seenb[inv_[y]] = seenc;
    }
  }
  return k;
}
static int *allH;
static int piv1;    // 1 if unit 1 is a second pivot (reduced by the stabilizer of unit 0)

static void report(void) {
  printf("SOL units:");
  for (int i = 0; i < nun; i++) printf(" %d", cur[i]);
  printf("\n"); fflush(stdout);
}

static int used(int x, int upto) {
  for (int i = 0; i < upto; i++) { if (cur[i] == x || (!uinv[i] && inv_[cur[i]] == x)) return 1; }
  return 0;
}

static void dfs(int i) {
  if (i == nun - 1) {
    // all units but the last are fixed: incremental evaluation of the last unit
    int S[32], ns = 0;
    for (int j = 0; j < nun - 1; j++) { S[ns++] = cur[j]; if (!uinv[j]) S[ns++] = inv_[cur[j]]; }
    build_base(S, ns);
    int start = 0;
    if (i > 0 && ucos[i] == ucos[i - 1] && uinv[i] == uinv[i - 1]) {   // same coset as previous unit: increasing order
      for (start = 0; start < ncand[i] && cand[i][start] != cur[i - 1]; start++);
      start++;
    }
    for (int a = start; a < ncand[i]; a++) {
      int x = cand[i][a];
      if (used(x, i)) continue;
      int v = eval_add(x); leaves++;
      int def = N - v;
      if (def < bestdef) { bestdef = def; memcpy(bestS_units, cur, sizeof(int) * i); bestS_units[i] = x; }
      if (def == 0) { cur[i] = x; nsols++; report(); }
    }
    return;
  }
  if (i == 0) {
    for (int a = 0; a < nreps0; a++) {
      int x = reps0[a]; cur[0] = x;
      if (piv1) {
        nSt = 0;
        for (int h = 0; h < Hn; h++) { int y = Hp[(size_t)h * N + x]; if (y == x || (!uinv[0] && y == inv_[x])) St[nSt++] = h; }
        nreps1 = orbit_reps(cand[1], ncand[1], !uinv[1], St, nSt, reps1);
      }
      dfs(1);
    }
    return;
  }
  if (i == 1 && piv1) {
    int r1[MAXN], n1 = nreps1; memcpy(r1, reps1, sizeof(int) * n1);
    for (int a = 0; a < n1; a++) { int x = r1[a]; if (used(x, 1)) continue; cur[1] = x; dfs(2); }
    return;
  }
  int start = 0;
  if (i > 0 && ucos[i] == ucos[i - 1] && uinv[i] == uinv[i - 1]) {
    for (start = 0; start < ncand[i] && cand[i][start] != cur[i - 1]; start++);
    start++;
  }
  for (int a = start; a < ncand[i]; a++) {
    int x = cand[i][a];
    if (used(x, i)) continue;
    cur[i] = x;
    dfs(i + 1);
  }
}

// run all lifts of pattern (ucos[], uinv[]); unit order: sort so that equal cosets are adjacent
static int run_pattern(void) {
  // sort units by (uinv desc, coset) so equal-coset units are adjacent
  for (int a = 0; a < nun; a++) for (int b = a + 1; b < nun; b++) {
    int ka = (1 - uinv[a]) * 100000 + ucos[a], kb = (1 - uinv[b]) * 100000 + ucos[b];
    if (kb < ka) { int t1 = ucos[a]; ucos[a] = ucos[b]; ucos[b] = t1; t1 = uinv[a]; uinv[a] = uinv[b]; uinv[b] = t1; }
  }
  for (int i = 0; i < nun; i++) { make_cands(i, ucos[i], uinv[i]); if (ncand[i] == 0) return -1; }
  // symmetry: move the two units with most candidates whose cosets are unique among the units
  // to positions 0 and 1; unit 0 runs over H-orbit representatives, unit 1 over orbit
  // representatives of the stabilizer of the unit-0 choice
  piv1 = 0;
  for (int lev = 0; lev < 2; lev++) {
    int p = -1;
    for (int i = lev; i < nun; i++) {
      int uniq = 1;
      for (int j = 0; j < nun; j++) if (j != i && ucos[j] == ucos[i] && uinv[j] == uinv[i]) uniq = 0;
      if (uniq && ncand[i] > 1 && (p < 0 || ncand[i] > ncand[p])) p = i;
    }
    if (p < 0) break;
    if (p > lev) {
      int c = ucos[p], v = uinv[p], *cp = cand[p], n = ncand[p];
      for (int j = p; j > lev; j--) { ucos[j] = ucos[j - 1]; uinv[j] = uinv[j - 1]; cand[j] = cand[j - 1]; ncand[j] = ncand[j - 1]; }
      ucos[lev] = c; uinv[lev] = v; cand[lev] = cp; ncand[lev] = n;
    }
    if (lev == 1) piv1 = 1;
  }
  nreps0 = orbit_reps(cand[0], ncand[0], !uinv[0], allH, Hn, reps0);
  if (getenv("DBG")) fprintf(stderr, "reps0=%d piv1=%d\n", nreps0, piv1);
  bestdef = 1 << 30; leaves = 0;
  if (getenv("DBG")) { double p = nreps0; for (int i = 1; i < nun; i++) { fprintf(stderr, " c%d:%d(%d)", ucos[i], ncand[i], uinv[i]); p *= ncand[i]; } fprintf(stderr, " prod<=%.3g\n", p); }
  dfs(0);
  return bestdef;
}


// ---------- pattern scan: score every Q-pattern by expected coverage ----------
static int qmul[256][256], qinv[256], qe, Ksz;
static int invcos[256], ninvcos, pcls[256], npcls;
static double powK[4096];
static int gcos[16], ginv[16];
static double score_pattern(const int *uc, const int *ui, int n, int *ubok) {
  int ng = 0;
  for (int i = 0; i < n; i++) {
    if (ui[i]) { gcos[ng] = uc[i]; ginv[ng] = ng; ng++; }
    else { gcos[ng] = uc[i]; gcos[ng + 1] = qinv[uc[i]]; ginv[ng] = ng + 1; ginv[ng + 1] = ng; ng += 2; }
  }
  static int W[256]; memset(W, 0, sizeof(int) * ncos);
  W[qe]++;
  for (int i = 0; i < ng; i++) {
    W[gcos[i]]++;
    for (int j = 0; j < ng; j++) {
      if (j == ginv[i]) continue;
      int a = qmul[gcos[i]][gcos[j]]; W[a]++;
      for (int k = 0; k < ng; k++) { if (k == ginv[j]) continue; W[qmul[a][gcos[k]]]++; }
    }
  }
  double E = 0; int ub = 0;
  for (int q = 0; q < ncos; q++) { E += Ksz * (1.0 - powK[W[q] < 4095 ? W[q] : 4095]); ub += W[q] < Ksz ? W[q] : Ksz; }
  *ubok = (ub == N);
  return E;
}
typedef struct { float sc; unsigned char u[8]; } patrec;
static patrec *recs; static long nrec, caprec;
static int pu[16], pin[16];
static long npat;
static int nA; static int *Aperm;   // induced coset permutations (dedupe patterns under Aut(G))
static int is_canonical(const int *uc, int t, int nunits) {
  // pattern = sorted involution cosets + sorted pair classes; canonical if lexicographically minimal over Aut images
  int img[16];
  for (int a = 0; a < nA; a++) {
    const int *P = Aperm + (size_t)a * ncos;
    for (int i = 0; i < nunits; i++) { int c = P[uc[i]]; if (i >= t && qinv[c] < c) c = qinv[c]; img[i] = c; }
    for (int i = 1; i < t; i++) { int v = img[i], j = i - 1; while (j >= 0 && img[j] > v) { img[j + 1] = img[j]; j--; } img[j + 1] = v; }
    for (int i = t + 1; i < nunits; i++) { int v = img[i], j = i - 1; while (j >= t && img[j] > v) { img[j + 1] = img[j]; j--; } img[j + 1] = v; }
    for (int i = 0; i < nunits; i++) { if (img[i] < uc[i]) return 0; if (img[i] > uc[i]) break; }
  }
  return 1;
}
static void gen_pairs(int k, int from, int nunits, int t) {
  if (k == nunits) {
    int ok; double sc = score_pattern(pu, pin, nunits, &ok); npat++;
    if (!ok) return;
    if (nA && !is_canonical(pu, t, nunits)) return;
    if (nrec == caprec) { caprec = caprec ? 2 * caprec : 1 << 20; recs = realloc(recs, sizeof(patrec) * caprec); }
    recs[nrec].sc = sc; for (int i = 0; i < nunits; i++) recs[nrec].u[i] = pu[i]; nrec++;
    return;
  }
  for (int c = from; c < npcls; c++) { pu[k] = pcls[c]; pin[k] = 0; gen_pairs(k + 1, c, nunits, t); }
}
static void gen_invs(int k, int from, int t, int nunits) {
  if (k == t) { gen_pairs(t, 0, nunits, t); return; }
  for (int c = from; c < ninvcos; c++) { pu[k] = invcos[c]; pin[k] = 1; gen_invs(k + 1, c, t, nunits); }
}
static int cmprec(const void *a, const void *b) { float x = ((const patrec *)a)->sc, y = ((const patrec *)b)->sc; return x < y ? 1 : x > y ? -1 : 0; }
static void setup_q(void) {
  int rep[256]; for (int c = 0; c < ncos; c++) rep[c] = -1;
  for (int x = 0; x < N; x++) if (rep[coset[x]] < 0) rep[coset[x]] = x;
  for (int a = 0; a < ncos; a++) for (int b = 0; b < ncos; b++) qmul[a][b] = coset[MUL(rep[a], rep[b])];
  for (int a = 0; a < ncos; a++) qinv[a] = coset[inv_[rep[a]]];
  qe = coset[e0]; Ksz = N / ncos;
  for (int w = 0; w < 4096; w++) powK[w] = pow(1.0 - 1.0 / Ksz, w);
  int hasinv[256] = {0}, haspair[256] = {0};
  for (int x = 0; x < N; x++) { if (x == e0) continue; if (isinv[x]) hasinv[coset[x]] = 1; else haspair[coset[x]] = 1; }
  ninvcos = npcls = 0;
  for (int c = 0; c < ncos; c++) { if (hasinv[c]) invcos[ninvcos++] = c; if (haspair[c] && c <= qinv[c]) pcls[npcls++] = c; }
}

int main(int argc, char **argv) {
  if (argc < 7) { fprintf(stderr, "usage: groupfile cosetfile hfile|- t mode units...\n"); return 1; }
  FILE *f = fopen(argv[1], "r"); int gn, gid;
  if (!read_group(f, &gn, &gid)) return 1;
  FILE *fc = fopen(argv[2], "r");
  ncos = 0;
  for (int x = 0; x < N; x++) { if (fscanf(fc, "%d", &coset[x]) != 1) return 1; if (coset[x] + 1 > ncos) ncos = coset[x] + 1; }
  nK = 0; for (int x = 0; x < N; x++) if (coset[x] == coset[e0]) Kel[nK++] = x;
  if (strcmp(argv[3], "-")) {
    FILE *fh = fopen(argv[3], "r"); if (!fh || fscanf(fh, "%d", &Hn) != 1) return 1;
    Hp = malloc(sizeof(u16) * (size_t)Hn * N);
    for (int h = 0; h < Hn; h++) for (int x = 0; x < N; x++) { int v; if (fscanf(fh, "%d", &v) != 1) return 1; Hp[(size_t)h * N + x] = v; }
    fclose(fh);
  } else {
    Hn = nK; Hp = malloc(sizeof(u16) * (size_t)Hn * N);
    for (int h = 0; h < Hn; h++) for (int x = 0; x < N; x++) Hp[(size_t)h * N + x] = conj_by(Kel[h], x);
  }
  allH = malloc(sizeof(int) * Hn); St = malloc(sizeof(int) * Hn);
  for (int h = 0; h < Hn; h++) allH[h] = h;
  tt = atoi(argv[4]);
  const char *mode = argv[5];
  nun = argc - 6;
  int U0[16];
  for (int i = 0; i < nun; i++) U0[i] = atoi(argv[6 + i]);
  if (!strcmp(mode, "scan") || !strcmp(mode, "rank")) {
    setup_q();
    int nunits = tt + (D - tt) / 2;
    if (getenv("AFILE")) {
      FILE *fa = fopen(getenv("AFILE"), "r"); if (!fa || fscanf(fa, "%d", &nA) != 1) return 1;
      Aperm = malloc(sizeof(int) * (size_t)nA * ncos);
      for (int a = 0; a < nA; a++) for (int c = 0; c < ncos; c++) if (fscanf(fa, "%d", &Aperm[(size_t)a * ncos + c]) != 1) return 1;
      fclose(fa);
    }
    double t0 = now();
    gen_invs(0, 0, tt, nunits);
    qsort(recs, nrec, sizeof(patrec), cmprec);
    fprintf(stderr, "Q=%d K=%d invcos=%d pairclasses=%d patterns=%ld feasible=%ld time=%.1f top=%.2f\n", ncos, Ksz, ninvcos, npcls, npat, nrec, now() - t0, nrec ? recs[0].sc : 0);
    if (!strcmp(mode, "rank")) {
      int uc[16], ui[16], ok;
      for (int i = 0; i < nunits; i++) { uc[i] = coset[atoi(argv[6 + i])]; ui[i] = (i < tt); if (!ui[i] && qinv[uc[i]] < uc[i]) uc[i] = qinv[uc[i]]; }
      double sc = score_pattern(uc, ui, nunits, &ok);
      long better = 0; for (long r = 0; r < nrec; r++) if (recs[r].sc > sc + 1e-4) better++;
      printf("given pattern: score=%.3f ubok=%d rank=%ld of %ld feasible\n", sc, ok, better + 1, nrec);
      return 0;
    }
    long M = atol(argv[6]); if (M > nrec) M = nrec;
    long first = argc > 7 ? atol(argv[7]) : 0;
    for (long r = first; r < M; r++) {
      for (int i = 0; i < nunits; i++) { ucos[i] = recs[r].u[i]; uinv[i] = (i < tt); }
      nun = nunits; long s0 = nsols; double t1 = now();
      int dd = run_pattern();
      printf("RANK %ld score=%.2f def=%d sols=%ld time=%.1f cos:", r, recs[r].sc, dd, nsols - s0, now() - t1);
      for (int i = 0; i < nunits; i++) printf(" %d", recs[r].u[i]);
      printf("\n"); fflush(stdout);
    }
    return 0;
  }
  int pc[16], pi[16];
  for (int i = 0; i < nun; i++) { pc[i] = coset[U0[i]]; pi[i] = (i < tt); }
  double t0 = now();
  memcpy(ucos, pc, sizeof pc); memcpy(uinv, pi, sizeof pi);
  int d = run_pattern();
  printf("PAT base def=%d sols=%ld leaves=%ld time=%.1f\n", d, nsols, leaves, now() - t0); fflush(stdout);
  if (!strcmp(mode, "nb")) {
    int gbest = d;
    for (int i = 0; i < nun; i++) {
      for (int c = 0; c < ncos; c++) {
        if (c == pc[i]) continue;
        memcpy(ucos, pc, sizeof pc); memcpy(uinv, pi, sizeof pi);
        ucos[i] = c;
        long s0 = nsols; double t1 = now();
        int dd = run_pattern();
        if (dd < 0) continue;
        if (dd < gbest) gbest = dd;
        printf("PAT unit %d -> coset %d def=%d sols=%ld leaves=%ld time=%.1f\n", i, c, dd, nsols - s0, leaves, now() - t1); fflush(stdout);
      }
    }
    printf("NB best def=%d total sols=%ld time=%.1f\n", gbest, nsols, now() - t0);
  }
  return 0;
}
