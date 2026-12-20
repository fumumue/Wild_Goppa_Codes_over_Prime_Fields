/*
 * goppa_hqc_xor.c
 * GF(12637) 上の Goppa 多項式を用いた評価/留数型符号と、二値 XOR 畳み込み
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
 * とし、同じ位置への偶数回の衝突は消える。err の 0/1 を GF(12637) の
 * 符号語成分へ加算する。重み付き冪和シンドロームをBM反復器に入力し、誤り位置を
 * 復元して再符号化で検証する。
 *
 * 一意復号の保証半径は t=floor(r/2)。t を超える試行は保証範囲外として集計。
 * これは通常の二値 Goppa 符号そのものではなく、GF(12637) 上の記号符号。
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
#define MAX_R 520
#define BM_CAP (2 * MAX_R + 8)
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
static int *G, *L, *GV, *GVI, *LI; /* GVI[i]=1/g(a_i), LI[i]=1/Lambda'(a_i) */

static int geval(int a) {
  i64 v = 0;
  for (int i = R; i >= 0; i--)
    v = (v * a + G[i]) % P;
  return (int)v;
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
  fprintf(stderr, "[setup] constructing Goppa polynomial...\n");
  fflush(stderr);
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

  fprintf(stderr, "[setup] selecting evaluation points...\n");
  fflush(stderr);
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
  GV = malloc(sizeof(int) * N);
  GVI = malloc(sizeof(int) * N);
  LI = malloc(sizeof(int) * N);
  if (!L || !GV || !GVI || !LI) {
    fprintf(stderr, "memory allocation failed (N=%d, R=%d)\n", N, R);
    exit(1);
  }
  memcpy(L, all, sizeof(int) * N);
  free(all);
  fprintf(stderr,
          "[setup] preparing Goppa weights and evaluation multipliers...\n");
  fflush(stderr);
  /* L は R, R+1, ..., R+N-1 の連続点。
     Lambda'(L[k]) = k! * (-1)^(N-1-k) * (N-1-k)!。
     よって LI[k]=1/Lambda'(L[k]) を O(N) で構成できる。 */
  int *fact = malloc(sizeof(int) * N);
  if (!fact) {
    perror("fact");
    exit(1);
  }
  fact[0] = 1;
  for (int i = 1; i < N; i++)
    fact[i] = (int)((i64)fact[i - 1] * i % P);
  for (int k = 0; k < N; k++) {
    int a = L[k];
    GV[k] = geval(a);
    GVI[k] = inv(GV[k]);
    i64 lp = (i64)fact[k] * fact[N - 1 - k] % P;
    if ((N - 1 - k) & 1)
      lp = P - lp;
    LI[k] = inv((int)lp);
  }
  free(fact);
  fprintf(stderr, "[setup] complete.\n");
  fflush(stderr);
}

/*
 * ユーザー提供の2x2多項式行列型BM反復器。
 * 入力 s[0..2t-1] は重み付き冪和シンドローム。
 * 戻り値は t.f に相当する誤り位置多項式の次数。失敗時は -1。
 */
typedef struct {
  int c[BM_CAP];
} bm_poly;

static int bm_deg(const bm_poly *a) {
  for (int i = BM_CAP - 1; i >= 0; --i)
    if (a->c[i])
      return i;
  return -1;
}

static void bm_add_inplace(bm_poly *dst, const bm_poly *src) {
  for (int i = 0; i < BM_CAP; ++i)
    dst->c[i] = md((i64)dst->c[i] + src->c[i]);
}

static int bm_mul(bm_poly *out, const bm_poly *a, const bm_poly *b) {
  int da = bm_deg(a), db = bm_deg(b);
  memset(out, 0, sizeof(*out));
  if (da < 0 || db < 0)
    return 0;
  if (da + db >= BM_CAP)
    return -1;
  for (int i = 0; i <= da; ++i) {
    if (!a->c[i])
      continue;
    for (int j = 0; j <= db; ++j) {
      if (!b->c[j])
        continue;
      out->c[i + j] = (int)((out->c[i + j] + (i64)a->c[i] * b->c[j]) % P);
    }
  }
  return 0;
}

static int bm_itr(const int *s, int slen, int *locator, int *locator_deg) {
  bm_poly U1[2][2], U2[2][2][2], Unew[2][2], tmp;
  memset(U1, 0, sizeof(U1));
  memset(U2, 0, sizeof(U2));
  U2[0][0][0].c[0] = 1;
  U2[0][1][1].c[0] = P - 1; /* -1 */

  for (int m = 0; m < slen; ++m) {
    int d = bm_deg(&U2[0][0][0]);
    if (d < 0 || d > m)
      return -1;
    int p = 2 * d - m - 1;
    int myu = 0;
    for (int i = 0; i <= d; ++i) {
      int si = i + (m - d);
      if (si < 0 || si >= slen)
        return -1;
      myu = (int)((myu + (i64)U2[0][0][0].c[i] * s[si]) % P);
    }

    memset(U1, 0, sizeof(U1));
    if (myu == 0 || p >= 0) {
      U1[0][0].c[0] = 1;
      if (myu != 0) {
        if (p < 0 || p >= BM_CAP)
          return -1;
        U1[0][1].c[p] = md(-(i64)myu);
      }
      U1[1][1].c[0] = 1;
    } else {
      p = -p;
      if (p >= BM_CAP)
        return -1;
      U1[0][0].c[p] = 1;
      U1[0][1].c[0] = md(-(i64)myu);
      U1[1][0].c[0] = inv(myu);
    }

    memset(Unew, 0, sizeof(Unew));
    for (int i = 0; i < 2; ++i) {
      for (int j = 0; j < 2; ++j) {
        for (int k = 0; k < 2; ++k) {
          if (bm_mul(&tmp, &U1[i][k], &U2[0][k][j]) != 0)
            return -1;
          bm_add_inplace(&Unew[i][j], &tmp);
        }
      }
    }
    memcpy(U2[0], Unew, sizeof(Unew));
  }

  int d = bm_deg(&U2[0][0][0]);
  if (d < 0 || d > slen / 2)
    return -1;
  memset(locator, 0, sizeof(int) * (size_t)(slen / 2 + 1));
  memcpy(locator, U2[0][0][0].c, sizeof(int) * (size_t)(d + 1));
  if (locator[d] == 0)
    return -1;
  *locator_deg = d;
  return 0;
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

/*
 * wv=c+err から重み付き冪和シンドローム
 *   S_j = sum_i wv[i] * L[i]^j / G(L[i]), 0<=j<R
 * を作る。符号語成分の寄与は j<R でゼロになる。
 * BMの t.f に相当する locator の根を誤り位置として除去し、再符号化検証。
 */
static int recover_message(const int *wv, const int *c_ref, const int *cnt,
                           int D, int *S, int *sig, int *mult, int *cc) {
  if (D < 0 || D > R / 2)
    return 1;
  memset(S, 0, sizeof(int) * R);

  /*
   * 線形符号なので、符号語 c_ref のシンドロームはゼロ。
   * よって受信語 c_ref+err のシンドロームは err の寄与だけを足せばよい。
   * cnt[i] が奇数の位置だけを走査し、O(NR) から O(DR) に短縮する。
   */
  for (int i = 0; i < N; ++i) {
    if (!(cnt[i] & 1))
      continue;
    int v = GVI[i];
    int power = 1;
    for (int j = 0; j < R; ++j) {
      S[j] = (int)((S[j] + (i64)v * power) % P);
      power = (int)((i64)power * L[i] % P);
    }
  }

  int locdeg = -1;
  if (bm_itr(S, R, sig, &locdeg) != 0 || locdeg != D)
    return 1;

  int total = 0;
  memset(mult, 0, sizeof(int) * N);
  for (int k = 0; k < N; ++k) {
    i64 z = 0;
    for (int j = locdeg; j >= 0; --j)
      z = (z * L[k] + sig[j]) % P;
    if (z == 0) {
      mult[k] = 1;
      ++total;
    }
  }
  if (total != locdeg)
    return 2;

  for (int i = 0; i < N; ++i)
    cc[i] = md((i64)wv[i] - mult[i]);

  /* 復号後の語が、試験に使った元の符号語と一致するか直接検証する。
     ランダムメッセージの補間・再符号化は試行ごとに行わない。 */
  return memcmp(cc, c_ref, sizeof(int) * N) == 0 ? 0 : 2;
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
    fprintf(stderr, "usage: %s r trials wx wy wr1 wr2 we [seed] [paired]\n",
            argv[0]);
    return 1;
  }
  R = atoi(argv[1]);
  if (R != MAX_R) {
    fprintf(stderr, "this BM build is configured for r=%d (got %d)\n", MAX_R,
            R);
    return 1;
  }
  int trials = atoi(argv[2]);
  int wx = atoi(argv[3]), wy = atoi(argv[4]);
  int wr1 = atoi(argv[5]), wr2 = atoi(argv[6]), we = atoi(argv[7]);
  int seed = argc > 8 ? atoi(argv[8]) : 1;
  int paired_cancel = (argc > 9 && strcmp(argv[9], "paired") == 0);
  if (argc > 9 && !paired_cancel) {
    fprintf(stderr, "optional mode must be 'paired'\n");
    return 1;
  }
  if (paired_cancel && (wx != wr1 || wy != wr2)) {
    fprintf(stderr, "paired mode requires wr1=wx and wr2=wy\n");
    return 1;
  }
  if (trials <= 0 || wx < 0 || wy < 0 || wr1 < 0 || wr2 < 0 || we < 0) {
    fprintf(stderr, "invalid trials/vector weights\n");
    return 1;
  }
  st ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL;
  for (int i = 0; i < 10; i++)
    rnd64();
  int64_t Draw = (int64_t)wx * wr2 + (int64_t)wr1 * wy + we;
  /* XOR前の発生回数。実効誤り重みとは異なる。 */
  fprintf(stderr, "[main] initializing N=%d, R=%d...\n", TARGET_N, R);
  fflush(stderr);
  setup();
  if (wx > N || wy > N || wr1 > N || wr2 > N || we > N) {
    fprintf(stderr, "vector weights must not exceed n=%d\n", N);
    return 1;
  }
  printf("p=%d  n=%d (素数, pはnの原始根)  r=%d  k=n-r=%d  t=r/2=%d\n"
         "weights: wx=%d wy=%d wr1=%d wr2=%d we=%d  raw-events=%lld  mode=%s\n",
         P, N, R, K, R / 2, wx, wy, wr1, wr2, we, (long long)Draw,
         paired_cancel ? "paired-cancel" : "independent");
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
  int *f = malloc(sizeof(int) * K);
  int *c = malloc(sizeof(int) * N);
  int *wv = malloc(sizeof(int) * N), *S = malloc(sizeof(int) * R);
  /* D' は実測。保証半径 t を超える試行ではBMを呼ばない。 */
  int *sig = malloc(sizeof(int) * (R + 1));
  int *mult = malloc(sizeof(int) * N), *cc = malloc(sizeof(int) * N),
      *cnt = malloc(sizeof(int) * N);

  if (wx > N || wy > N || wr1 > N || wr2 > N || we > N) {
    fprintf(stderr, "vector weights must not exceed n=%d\n", N);
    return 1;
  }
  /* 線形性により、全試行で同じ符号語を使っても誤り訂正性能は変わらない。
     メッセージ生成と O(NK) の素朴な符号化は一度だけ行う。 */
  for (int i = 0; i < K; i++)
    f[i] = (int)(rnd64() % P);
  encode(f, c);

  for (int t = 0; t < trials; t++) {
    if (t == 0 || (t + 1) % 10 == 0 || t + 1 == trials) {
      fprintf(stderr, "[trial] %d/%d\n", t + 1, trials);
      fflush(stderr);
    }
    mkerr(X, wx);
    mkerr(Y, wy);
    if (paired_cancel) {
      /* r1=x, r2=y として x*r2 と r1*y を同一畳み込みにする。
         2つの項はXORで完全に相殺され、残る誤りは e のみ。 */
      memcpy(R1, X, sizeof(int) * wx);
      memcpy(R2, Y, sizeof(int) * wy);
    } else {
      mkerr(R1, wr1);
      mkerr(R2, wr2);
    }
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

    int dr = recover_message(wv, c, cnt, Dp, S, sig, mult, cc);
    if (dr == 1) {
      amb++;
    } else if (dr != 0) {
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
  free(c);
  free(wv);
  free(S);
  free(sig);
  free(mult);
  free(cc);
  free(cnt);
  free(G);
  free(L);
  free(GV);
  free(GVI);
  free(LI);
  return 0;
}
