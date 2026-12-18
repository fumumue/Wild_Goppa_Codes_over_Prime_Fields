/*
 * goppa_hqc_xor.c
 * GF(8191) 上の Goppa 多項式を用いた評価/留数型符号と、二値 XOR 畳み込み
 * ノイズの復号実験。完全な公開鍵暗号実装ではなく、残差誤りを直接符号語に
 * 加えて訂正できるかを調べる実験プログラム。
 *
 * G(X)=prod_{a=0}^{r-1}(X-a) は相異なる根を持つ分離多項式。
 * 評価点 L は G(a)!=0 の点から選び、符号語は
 *   c_i = G(a_i) f(a_i) / Lambda'(a_i), deg(f)<k, k=n-r
 * とする。Lambda(X)=prod_{a in L}(X-a)。
 *
 * x,y,r1,r2,e は長さ n の二値ベクトル。畳み込みの積は AND、加算は XOR。
 *   err = (x cyclic-conv r2) XOR (r1 cyclic-conv y) XOR e
 * とし、同じ位置への偶数回の衝突は消える。err の 0/1 を GF(8191) の
 * 符号語成分へ加算する。シンドロームから連立一次方程式を解き、誤り位置を
 * 復元して再符号化で検証する。
 *
 * 一意復号の保証半径は t=floor(r/2)。t を超える試行は保証範囲外として集計。
 * これは通常の二値 Goppa 符号そのものではなく、GF(8191) 上の記号符号。
 *
 * 使い方: ./goppa_hqc_xor r trials wx wy wr1 wr2 we [seed]
 * N=8117, P=12637。各ベクトルは指定重みの一様ランダム固定重み。
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define P 12637
#define TARGET_N 8117
typedef int64_t i64;

static uint64_t st = 88172645463325252ULL;
static uint64_t rnd64(void) {
  st ^= st << 7;
  st ^= st >> 9;
  return st;
}
/*
static uint64_t rnd64(void) {
  st ^= st << 13;
  st ^= st >> 7;
  st ^= st << 17;
  return st;
}
  */
static int md(i64 a) {
  a %= P;
  if (a < 0)
    a += P;
  return (int)a;
}
static int pw(int a, int e) {
  i64 r = 1, b = a;
  while (e) {
    if (e & 1)
      r = r * b % P;
    b = b * b % P;
    e >>= 1;
  }
  return (int)r;
}
static int inv(int a) { return pw(a, P - 2); }

static int R, N, K;                /* r=deg g, n, k=n-r */
static int *G, *L, *INV, *GV, *LI; /* GV[i]=g(a_i), LI[i]=1/Lambda'(a_i) */

static int geval(int a) {
  i64 v = 0;
  for (int i = R; i >= 0; i--)
    v = (v * a + G[i]) % P;
  return (int)v;
}

static void mulx(int *T) {
  int carry = T[R - 1];
  for (int i = R - 1; i >= 1; i--)
    T[i] = T[i - 1];
  T[0] = 0;
  if (carry)
    for (int i = 0; i < R; i++)
      T[i] = md((i64)T[i] - (i64)carry * G[i]);
}

static int is_prime(int n) {
  if (n < 2)
    return 0;
  for (int d = 2; d * d <= n; d++)
    if (n % d == 0)
      return 0;
  return 1;
}
static int p_primitive_mod(int n) {
  int a = P % n;
  if (a == 0)
    return 0;
  int x = 1;
  for (int e = 1; e < n; e++) {
    x = x * a % n;
    if (x == 1)
      return e == n - 1;
  }
  return 0;
}

static void setup(void) {
  /* G(X)=prod_{a=0}^{R-1}(X-a)。相異なる根を持つので分離多項式。
     評価点 L は G(a)!=0 の点から選ぶ。 */
  if (R <= 0 || R >= P) {
    fprintf(stderr, "r must satisfy 0 < r < %d\n", P);
    exit(1);
  }
  G = calloc((size_t)R + 1, sizeof(int));
  if (!G) {
    perror("G");
    exit(1);
  }
  G[0] = 1;
  int deg = 0;
  for (int root = 0; root < R; root++) {
    G[deg + 1] = G[deg];
    for (int j = deg; j >= 1; j--)
      G[j] = md((i64)G[j - 1] - (i64)root * G[j]);
    G[0] = md(-(i64)root * G[0]);
    deg++;
  }

  int *all = malloc(sizeof(int) * P), cnt = 0;
  if (!all) {
    perror("all");
    exit(1);
  }
  for (int a = 0; a < P; a++)
    if (geval(a) != 0)
      all[cnt++] = a;
  N = TARGET_N;
  if (cnt < N || !is_prime(N) || !p_primitive_mod(N) || N <= R) {
    fprintf(stderr,
            "fixed N=%d is not supported: available support=%d, prime=%d, "
            "primitive-order=%d\n",
            N, cnt, is_prime(N), p_primitive_mod(N));
    exit(1);
  }
  K = N - R;
  L = malloc(sizeof(int) * N);
  INV = malloc(sizeof(int) * (size_t)N * R);
  GV = malloc(sizeof(int) * N);
  LI = malloc(sizeof(int) * N);
  int *b = malloc(sizeof(int) * R);
  if (!L || !INV || !GV || !LI || !b) {
    fprintf(stderr, "memory allocation failed (N=%d, R=%d)\n", N, R);
    exit(1);
  }
  memcpy(L, all, sizeof(int) * N);
  free(all);
  for (int k = 0; k < N; k++) {
    int a = L[k];
    b[R - 1] = G[R];
    for (int i = R - 1; i >= 1; i--)
      b[i - 1] = md((i64)G[i] + (i64)a * b[i]);
    GV[k] = geval(a);
    int ig = inv(GV[k]);
    for (int j = 0; j < R; j++)
      INV[(size_t)k * R + j] = md(-(i64)b[j] * ig);
    i64 lp = 1;
    for (int j = 0; j < N; j++)
      if (j != k)
        lp = lp * md((i64)a - L[j]) % P;
    LI[k] = inv((int)lp);
  }
  free(b);
}

/* sigma*S - sigma' == 0 mod g。0=一意に解けた, 1=rank<s。sig[0..s] (sig[s]=1)
 */
static int solve_sigma(const int *S, int s, int *sig) {
  if (s == 0) {
    sig[0] = 1;
    for (int i = 0; i < R; i++)
      if (S[i] != 0)
        return 1;
    return 0;
  }
  int **T = malloc(sizeof(int *) * (s + 1));
  T[0] = malloc(sizeof(int) * R);
  memcpy(T[0], S, sizeof(int) * R);
  for (int k = 1; k <= s; k++) {
    T[k] = malloc(sizeof(int) * R);
    memcpy(T[k], T[k - 1], sizeof(int) * R);
    mulx(T[k]);
  }
  int cols = s + 1;
  int *A = calloc((size_t)R * cols, sizeof(int));
  for (int k = 0; k < s; k++) {
    for (int i = 0; i < R; i++)
      A[(size_t)i * cols + k] = T[k][i];
    if (k >= 1)
      A[(size_t)(k - 1) * cols + k] =
          md((i64)A[(size_t)(k - 1) * cols + k] - k);
  }
  for (int i = 0; i < R; i++)
    A[(size_t)i * cols + s] = md(-(i64)T[s][i]);
  A[(size_t)(s - 1) * cols + s] = md((i64)A[(size_t)(s - 1) * cols + s] + s);
  int rank = 0;
  int *pivrow = malloc(sizeof(int) * s);
  for (int col = 0; col < s; col++) {
    int pr = -1;
    for (int i = rank; i < R; i++)
      if (A[(size_t)i * cols + col]) {
        pr = i;
        break;
      }
    if (pr < 0) {
      pivrow[col] = -1;
      continue;
    }
    if (pr != rank)
      for (int j = 0; j < cols; j++) {
        int t = A[(size_t)pr * cols + j];
        A[(size_t)pr * cols + j] = A[(size_t)rank * cols + j];
        A[(size_t)rank * cols + j] = t;
      }
    int iv = inv(A[(size_t)rank * cols + col]);
    for (int j = col; j < cols; j++)
      A[(size_t)rank * cols + j] =
          (int)((i64)A[(size_t)rank * cols + j] * iv % P);
    for (int i = 0; i < R; i++) {
      if (i == rank)
        continue;
      int f = A[(size_t)i * cols + col];
      if (!f)
        continue;
      for (int j = col; j < cols; j++)
        A[(size_t)i * cols + j] = md((i64)A[(size_t)i * cols + j] -
                                     (i64)f * A[(size_t)rank * cols + j]);
    }
    pivrow[col] = rank;
    rank++;
  }
  int res = 1;
  if (rank == s) {
    int consistent = 1;
    for (int i = rank; i < R; i++)
      if (A[(size_t)i * cols + s] != 0) {
        consistent = 0;
        break;
      }
    if (consistent) {
      sig[s] = 1;
      for (int col = 0; col < s; col++)
        sig[col] = A[(size_t)pivrow[col] * cols + s];
      res = 0;
    }
  }
  free(pivrow);
  free(A);
  for (int k = 0; k <= s; k++)
    free(T[k]);
  free(T);
  return res;
}

static void mkerr(int *dst, int cnt) {
  int *tmp = malloc(sizeof(int) * N);
  for (int i = 0; i < N; i++)
    tmp[i] = i;
  for (int i = 0; i < cnt; i++) {
    int j = i + (int)(rnd64() % (uint64_t)(N - i));
    int t = tmp[i];
    tmp[i] = tmp[j];
    tmp[j] = t;
    dst[i] = tmp[i];
  }
  free(tmp);
}

/* メッセージ f (K 個) -> 符号語 c (N 個) */
static void encode(const int *f, int *c) {
  for (int i = 0; i < N; i++) {
    i64 v = 0;
    for (int j = K - 1; j >= 0; j--)
      v = (v * L[i] + f[j]) % P;
    c[i] = (int)(v * GV[i] % P * LI[i] % P);
  }
}

/* 符号語 c -> f (先頭 K 点でラグランジュ補間) */
static void decode_msg(const int *c, int *f) {
  int *M = calloc(K + 1, sizeof(int));
  M[0] = 1;
  for (int i = 0; i < K; i++) { /* M *= (x - a_i) */
    for (int j = i + 1; j >= 1; j--)
      M[j] = md((i64)M[j - 1] - (i64)L[i] * M[j]);
    M[0] = md(-(i64)L[i] * M[0]);
  }
  int *q = malloc(sizeof(int) * K);
  memset(f, 0, sizeof(int) * K);
  for (int i = 0; i < K; i++) {
    int a = L[i];
    q[K - 1] = M[K];
    for (int j = K - 1; j >= 1; j--)
      q[j - 1] = md((i64)M[j] + (i64)a * q[j]);
    i64 qa = 0;
    for (int j = K - 1; j >= 0; j--)
      qa = (qa * a + q[j]) % P;
    int yi = (int)((i64)c[i] * inv(GV[i]) % P * inv(LI[i]) % P); /* f(a_i) */
    int coef = (int)((i64)yi * inv((int)qa) % P);
    for (int j = 0; j < K; j++)
      f[j] = (int)((f[j] + (i64)coef * q[j]) % P);
  }
  free(M);
  free(q);
}

/*
 * 統合した多重度復元器。
 * wv = c + err を受け取り、シンドロームから sigma を復元し、
 * L 上の根と重複度を検査して err を除去する。
 * 戻り値: 0=成功, 1=一意な sigma を得られない/方程式不整合,
 *         2=根・多重度・符号語の検証失敗。
 */
static int recover_message(const int *wv, int D, int *f_out, int *S, int *sig,
                           int *tmp, int *q, int *mult, int *cc) {
  if (D == 0) {
    decode_msg(wv, f_out);
    encode(f_out, cc);
    return memcmp(wv, cc, sizeof(int) * N) == 0 ? 0 : 2;
  }
  memset(S, 0, sizeof(int) * R);
  for (int i = 0; i < N; i++)
    if (wv[i])
      for (int j = 0; j < R; j++)
        S[j] = md((i64)S[j] + (i64)wv[i] * INV[(size_t)i * R + j]);

  if (solve_sigma(S, D, sig))
    return 1;

  int total = 0;
  memset(mult, 0, sizeof(int) * N);
  for (int k = 0; k < N; k++) {
    int a = L[k], deg = D, count = 0;
    memcpy(tmp, sig, sizeof(int) * (D + 1));
    while (deg > 0) {
      q[deg - 1] = tmp[deg];
      for (int i = deg - 1; i >= 1; i--)
        q[i - 1] = md((i64)tmp[i] + (i64)a * q[i]);
      int rem = md((i64)tmp[0] + (i64)a * q[0]);
      if (rem != 0)
        break;
      memcpy(tmp, q, sizeof(int) * deg);
      deg--;
      count++;
    }
    mult[k] = count;
    total += count;
  }
  /* sigma の全次数が L 上の根で説明できることを要求 */
  if (total != D)
    return 2;

  for (int i = 0; i < N; i++)
    cc[i] = md((i64)wv[i] - mult[i]);
  decode_msg(cc, f_out);

  /* 復号結果を再符号化し、cc が本当に符号語か検証 */
  int *check = malloc(sizeof(int) * N);
  if (!check)
    return 2;
  encode(f_out, check);
  int valid = (memcmp(check, cc, sizeof(int) * N) == 0);
  free(check);
  return valid ? 0 : 2;
}

/*
 * XOR版: v-u*y を展開すると h は常に完全キャンセルし
 *   err_i = (xとr2の畳み込み) XOR (r1とyの畳み込み) XOR e
 * になる。「XOR」= 同じ座標に奇数回当たれば1、偶数回当たれば0
 * (衝突しても値が2,3...に増えるのではなく、0に消えるか1のまま残るかの二択)。
 * 実効誤り重み D' = wt(err) は試行ごとに変動する。
 * 一意復号の保証範囲は D'<=r/2。範囲外は保証対象外として別集計する。
 */
int main(int argc, char **argv) {
  if (argc < 8) {
    fprintf(stderr,
            "usage: %s r trials wx wy wr1 wr2 we [seed]\n", argv[0]);
    return 1;
  }
  R = atoi(argv[1]);
  int trials = atoi(argv[2]);
  int wx = atoi(argv[3]), wy = atoi(argv[4]);
  int wr1 = atoi(argv[5]), wr2 = atoi(argv[6]), we = atoi(argv[7]);
  int seed = argc > 8 ? atoi(argv[8]) : 1;
  if (trials <= 0 || wx < 0 || wy < 0 || wr1 < 0 || wr2 < 0 || we < 0) {
    fprintf(stderr, "invalid trials/vector weights\n");
    return 1;
  }
  st ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL;
  for (int i = 0; i < 10; i++)
    rnd64();
  int64_t Draw = (int64_t)wx * wr2 + (int64_t)wr1 * wy + we;
  /* XOR前の発生回数。実効誤り重みとは異なる。 */
  setup();
  if (wx > N || wy > N || wr1 > N || wr2 > N || we > N) {
    fprintf(stderr, "vector weights must not exceed n=%d\n", N);
    return 1;
  }
  printf(
      "p=%d  n=%d (素数, pはnの原始根)  r=%d  k=n-r=%d  t=r/2=%d\n"
      "weights: wx=%d wy=%d wr1=%d wr2=%d we=%d  raw-events=%lld\n",
      P, N, R, K, R / 2, wx, wy, wr1, wr2, we, (long long)Draw);
  double bits = 14.0; /* GF(12637) の要素を固定長14 bitで格納 */
  printf("符号語: %d 記号 (固定長格納なら約 %.0f byte), メッセージ: %d 記号 "
         "(約 %.0f byte)\n",
         N, N * bits / 8, K, K * bits / 8);

  int ok = 0, amb = 0, bad = 0, withcoll = 0, overT = 0;
  long sumDp = 0, minDp = -1, maxDp = -1;
  int *X = malloc(sizeof(int) * (wx > 0 ? wx : 1));
  int *Y = malloc(sizeof(int) * (wy > 0 ? wy : 1));
  int *R1 = malloc(sizeof(int) * (wr1 > 0 ? wr1 : 1));
  int *R2 = malloc(sizeof(int) * (wr2 > 0 ? wr2 : 1));
  int *E = malloc(sizeof(int) * (we > 0 ? we : 1));
  int *f = malloc(sizeof(int) * K), *f2 = malloc(sizeof(int) * K);
  int *c = malloc(sizeof(int) * N);
  int *wv = malloc(sizeof(int) * N), *S = malloc(sizeof(int) * R);
  /* D' は実測。保証半径 t を超える試行では復号方程式を解かない。 */
  int *sig = malloc(sizeof(int) * (R + 1)),
      *tmp = malloc(sizeof(int) * (R + 1)), *q = malloc(sizeof(int) * (R + 1));
  int *mult = malloc(sizeof(int) * N), *cc = malloc(sizeof(int) * N),
      *cnt = malloc(sizeof(int) * N);

  if (wx > N || wy > N || wr1 > N || wr2 > N || we > N) {
    fprintf(stderr, "vector weights must not exceed n=%d\n", N);
    return 1;
  }
  for (int t = 0; t < trials; t++) {
    mkerr(X, wx);
    mkerr(Y, wy);
    /* 暗号化 */
    for (int i = 0; i < K; i++)
      f[i] = (int)(rnd64() % P);
    encode(f, c);
    mkerr(R1, wr1);
    mkerr(R2, wr2);
    if (we > 0)
      mkerr(E, we);

    /* 生の当たり回数(衝突込み)を数える: h は展開で完全キャンセルするので無視 */
    memset(cnt, 0, sizeof(int) * N);
    for (int a = 0; a < wx; a++)
      for (int b = 0; b < wr2; b++)
        cnt[(X[a] + R2[b]) % N]++;
    for (int a = 0; a < wr1; a++)
      for (int b = 0; b < wy; b++)
        cnt[(R1[a] + Y[b]) % N]++;
    for (int a = 0; a < we; a++)
      cnt[E[a]]++;
    int hadcoll = 0;
    for (int i = 0; i < N; i++)
      if (cnt[i] > 1) {
        hadcoll = 1;
        break;
      }
    if (hadcoll)
      withcoll++;

    /* XOR版の実際の誤り: 奇数回当たった座標だけ1 */
    int Dp = 0;
    for (int i = 0; i < N; i++)
      if (cnt[i] & 1)
        Dp++;
    sumDp += Dp;
    if (minDp < 0 || Dp < minDp)
      minDp = Dp;
    if (Dp > maxDp)
      maxDp = Dp;

    if (Dp > R / 2) {
      overT++;
      continue; /* t=r/2 の保証範囲外。試行ごとの巨大連立方程式は解かない */
    }

    memcpy(wv, c, sizeof(int) * N);
    for (int i = 0; i < N; i++)
      if (cnt[i] & 1)
        wv[i] = (wv[i] + 1) % P;

    int dr = recover_message(wv, Dp, f2, S, sig, tmp, q, mult, cc);
    if (dr == 1) {
      amb++;
    } else if (dr != 0 || memcmp(f, f2, sizeof(int) * K) != 0) {
      bad++;
    } else {
      ok++;
    }
  }
  printf("試行 %d 件中: 保証範囲内の復号成功 %d  (一意でない %d, 検証失敗 %d), "
         "D'>t=%d で保証範囲外 %d, 衝突を含んだ試行 %d\n",
         trials, ok, amb, bad, R / 2, overT, withcoll);
  printf("実効誤り重みD' = 平均 %.2f, 最小 %ld, 最大 %ld  (保証半径 t=%d)\n",
         (double)sumDp / trials, minDp, maxDp, R / 2);

  free(X);
  free(Y);
  free(R1);
  free(R2);
  free(E);
  free(f);
  free(f2);
  free(c);
  free(wv);
  free(S);
  free(sig);
  free(tmp);
  free(q);
  free(mult);
  free(cc);
  free(cnt);
  free(G);
  free(L);
  free(INV);
  free(GV);
  free(LI);
  return 0;
}
