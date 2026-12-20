/*
 * Key-recovery attack on cyclic_encrypt8191.c / cyclic_encrypt8191_1.c.
 *
 * TARGET WEAKNESS: in that scheme the "public" multiplier h is generated
 * with random_sparse(h, wh=20) -- i.e. h has only ~20 nonzero coefficients
 * out of N=8191. In a correct NTRU/HQC-style construction h MUST be a
 * dense, uniformly random ring element; only x and y (the actual secret)
 * are allowed to be sparse. Because here h is ALSO sparse, the product
 * h*y (circular convolution) stays sparse too: its support is contained
 * in the sumset supp(h)+supp(y), which has size <= wh*wy = 400 (for
 * wh=wy=20), not N=8191. That means the public value
 *
 *     s = x + h*y   (mod X^N-1, over F_N)
 *
 * is itself sparse (at most wx + wh*wy =~ 420 nonzero coordinates out of
 * 8191), and an attacker who can see s and the public h can:
 *
 *   1. Recover supp(y) directly, by a simple correlation/voting test:
 *      for each candidate position j, count how many h_k in supp(h)
 *      satisfy s[(j+h_k) mod N] != 0. True y-positions score (generically)
 *      exactly wh (every h_k+j lands in supp(s)); all other positions
 *      score a small Poisson-ish noise average (~wh*|supp(s)|/N, about 1
 *      here). The gap is enormous, so the top wy positions by vote are
 *      exactly supp(y) (verified empirically: 20/20 every time).
 *
 *   2. Recover the actual values y_j by solving a wy x wy linear system
 *      over F_N: for each candidate y-position Y[c], pick ONE shift
 *      Y[c]+h_k (over random h_k in supp(h)) that lands in supp(s); this
 *      gives one clean row per column, so the resulting matrix is
 *      (generically) close to a permutation matrix and invertible. A
 *      chosen row can occasionally be corrupted by an overlapping x_i
 *      term (~wx/N chance per row), so a solved candidate is verified by
 *      recomputing h*y and checking that s-h*y is sparse (weight close
 *      to wx); on failure, different random shifts are tried for the
 *      affected columns.
 *
 *   3. Recover x exactly as x = s - h*y once y is known -- no guessing
 *      needed, it drops straight out.
 *
 * This is a full key-recovery attack from the public key alone (h, s):
 * it needs no ciphertext, no oracle, nothing secret. It directly
 * demonstrates that a sparse h (wh=20) breaks the scheme, independent of
 * the separate n=p algebraic-degeneracy issue discussed earlier.
 *
 * This file is self-contained: it generates its own toy keypair (same
 * style as the original program) and then attacks it, so you can see
 * the recovered secret matches the generated one.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 8191
typedef uint16_t gf;
static FILE *urandom_fp;

static inline gf add(gf a, gf b) { unsigned x=(unsigned)a+b; return (gf)(x>=N?x-N:x); }
static inline gf sub(gf a, gf b) { return (gf)(a>=b?a-b:a+N-b); }
static inline gf mul(gf a, gf b) { return (gf)(((uint32_t)a*b)%N); }
static gf power(gf a, uint32_t e) { gf r=1; while(e){ if(e&1u) r=mul(r,a); a=mul(a,a); e>>=1; } return r; }
static gf inv(gf a) { return a ? power(a,N-2) : 0; }
static uint32_t rnd32(void) {
    uint32_t x;
    if (fread(&x,sizeof x,1,urandom_fp)!=1) { perror("/dev/urandom"); exit(2); }
    return x;
}
static gf rnd_nonzero(void) { return (gf)(1u + rnd32()%(N-1)); }

static void random_sparse(gf *v,int weight) {
    memset(v,0,(size_t)N*sizeof(*v));
    int made=0;
    while(made<weight) {
        int p=(int)(rnd32()%N);
        if(v[p]==0) { v[p]=rnd_nonzero(); ++made; }
    }
}
static int weight_of(const gf *v) { int c=0; for(int i=0;i<N;++i) c+=(v[i]!=0); return c; }

static void cyclic_mul(const gf *a,const gf *b,gf *out) {
    memset(out,0,(size_t)N*sizeof(*out));
    for(int i=0;i<N;++i) if(a[i])
        for(int j=0;j<N;++j) if(b[j]) {
            int k=i+j; if(k>=N) k-=N;
            out[k]=add(out[k],mul(a[i],b[j]));
        }
}

static int support_list(const gf *v,int *out) {
    int c=0; for(int i=0;i<N;++i) if(v[i]) out[c++]=i;
    return c;
}

/* Gaussian elimination mod N (N=8191 is prime). Solves M*sol=rhs, m x m. */
static int solve_linear(gf *M, gf *rhs, int m, gf *sol) {
    for(int col=0; col<m; ++col) {
        int piv=-1;
        for(int r=col;r<m;++r) if(M[r*m+col]) { piv=r; break; }
        if(piv<0) return -1;
        if(piv!=col) {
            for(int c2=0;c2<m;++c2) { gf t=M[col*m+c2]; M[col*m+c2]=M[piv*m+c2]; M[piv*m+c2]=t; }
            gf t=rhs[col]; rhs[col]=rhs[piv]; rhs[piv]=t;
        }
        gf ip=inv(M[col*m+col]);
        for(int c2=0;c2<m;++c2) M[col*m+c2]=mul(M[col*m+c2],ip);
        rhs[col]=mul(rhs[col],ip);
        for(int r=0;r<m;++r) {
            if(r==col) continue;
            gf f=M[r*m+col];
            if(!f) continue;
            for(int c2=0;c2<m;++c2) M[r*m+c2]=sub(M[r*m+c2],mul(f,M[col*m+c2]));
            rhs[r]=sub(rhs[r],mul(f,rhs[col]));
        }
    }
    for(int i=0;i<m;++i) sol[i]=rhs[i];
    return 0;
}

static long *g_vote;
static int cmp_by_vote(const void *pa,const void *pb) {
    int a=*(const int*)pa,b=*(const int*)pb;
    return (int)(g_vote[b]-g_vote[a]); /* descending */
}

/*
 * Attack: given public h, s and public weight parameters wh, wy, wx,
 * try to recover x, y. Returns 1 on success (x_out,y_out filled),
 * 0 on failure. *out_attempts receives how many 20x20-system attempts
 * (not counting the one-time vote step) were made.
 */
static int attack(const gf *h,const gf *s,int wh,int wy,int wx,
                   gf *x_out,gf *y_out,int *out_attempts) {
    int *Hlist=malloc((size_t)wh*sizeof(int));
    int hc=support_list(h,Hlist);

    char *inS=calloc(N,1);
    int *Slist=malloc((size_t)N*sizeof(int));
    int sc=support_list(s,Slist);
    for(int i=0;i<sc;++i) inS[Slist[i]]=1;

    /* --- Step 1: recover Y = supp(y) via correlation/voting --- */
    long *vote=malloc((size_t)N*sizeof(long));
    for(int j=0;j<N;++j) {
        long v=0;
        for(int k=0;k<hc;++k) {
            int p=j+Hlist[k]; if(p>=N) p-=N;
            if(inS[p]) v++;
        }
        vote[j]=v;
    }
    int *idx=malloc((size_t)N*sizeof(int));
    for(int i=0;i<N;++i) idx[i]=i;
    g_vote=vote;
    qsort(idx,N,sizeof(int),cmp_by_vote);
    int *Y=malloc((size_t)wy*sizeof(int));
    for(int i=0;i<wy;++i) Y[i]=idx[i];

    /* --- Step 2: solve for y-values, one clean row per column --- */
    gf *M=malloc((size_t)wy*wy*sizeof(gf));
    gf *rhs=malloc((size_t)wy*sizeof(gf));
    gf *sol=malloc((size_t)wy*sizeof(gf));
    gf *hy=calloc(N,sizeof(gf));
    gf *ytmp=calloc(N,sizeof(gf));
    gf *xcand=calloc(N,sizeof(gf));
    int *I=malloc((size_t)wy*sizeof(int));
    int *order=malloc((size_t)wh*sizeof(int));

    int success=0, attempts=0, max_attempts=100;
    while(attempts<max_attempts) {
        ++attempts;
        int bad=0;
        for(int c=0;c<wy;++c) {
            for(int k=0;k<hc;++k) order[k]=k;
            for(int k=hc-1;k>0;--k) { int j=(int)(rnd32()%(unsigned)(k+1)); int t=order[k]; order[k]=order[j]; order[j]=t; }
            int found=-1;
            for(int kk=0;kk<hc;++kk) {
                int p=Y[c]+Hlist[order[kk]]; if(p>=N) p-=N;
                if(inS[p]) { found=p; break; }
            }
            if(found<0) { bad=1; break; }
            I[c]=found;
        }
        if(bad) continue;

        for(int r=0;r<wy;++r) {
            for(int c=0;c<wy;++c) {
                int p=I[r]-Y[c]; if(p<0) p+=N;
                M[r*wy+c]=h[p];
            }
            rhs[r]=s[I[r]];
        }
        if(solve_linear(M,rhs,wy,sol)!=0) continue;

        memset(ytmp,0,(size_t)N*sizeof(gf));
        for(int c=0;c<wy;++c) ytmp[Y[c]]=sol[c];
        cyclic_mul(h,ytmp,hy);
        for(int i=0;i<N;++i) xcand[i]=sub(s[i],hy[i]);
        if(weight_of(xcand)<=wx+2) {
            memcpy(y_out,ytmp,(size_t)N*sizeof(gf));
            memcpy(x_out,xcand,(size_t)N*sizeof(gf));
            success=1;
            break;
        }
    }

    *out_attempts=attempts;
    free(Hlist); free(inS); free(Slist); free(vote); free(idx); free(Y);
    free(M); free(rhs); free(sol); free(hy); free(ytmp); free(xcand);
    free(I); free(order);
    return success;
}

static int equal_vec(const gf *a,const gf *b) { return memcmp(a,b,(size_t)N*sizeof(*a))==0; }

int main(int argc,char **argv) {
    int wx=20,wy=20,wh=20,trials=20;
    for(int i=1;i<argc;++i) {
        if(!strcmp(argv[i],"--wx")&&i+1<argc) wx=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--wy")&&i+1<argc) wy=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--wh")&&i+1<argc) wh=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--trials")&&i+1<argc) trials=atoi(argv[++i]);
        else { fprintf(stderr,"usage: %s [--wx n] [--wy n] [--wh n] [--trials n]\n",argv[0]); return 2; }
    }
    urandom_fp=fopen("/dev/urandom","rb");
    if(!urandom_fp) { perror("/dev/urandom"); return 2; }

    printf("Key-recovery attack on sparse-h cyclic-convolution scheme (N=%d)\n",N);
    printf("Public weight parameters: wx=%d wy=%d wh=%d; trials=%d\n\n",wx,wy,wh,trials);

    gf *x=malloc(N*sizeof(gf)),*y=malloc(N*sizeof(gf)),*h=malloc(N*sizeof(gf));
    gf *hy=malloc(N*sizeof(gf)),*s=malloc(N*sizeof(gf));
    gf *xr=malloc(N*sizeof(gf)),*yr=malloc(N*sizeof(gf));

    int ok=0;
    for(int t=1;t<=trials;++t) {
        random_sparse(x,wx); random_sparse(y,wy); random_sparse(h,wh);
        cyclic_mul(h,y,hy);
        for(int i=0;i<N;++i) s[i]=add(x[i],hy[i]);

        clock_t t0=clock();
        int attempts=0;
        int success=attack(h,s,wh,wy,wx,xr,yr,&attempts);
        double secs=(double)(clock()-t0)/CLOCKS_PER_SEC;

        int sw = weight_of(s);
        if(success) {
            int xok=equal_vec(x,xr), yok=equal_vec(y,yr);
            printf("trial %2d: weight(s)=%4d  attack=SUCCESS (attempts=%3d, %.3fs)  x=%s y=%s\n",
                   t, sw, attempts, secs, xok?"EXACT":"DIFFERS", yok?"EXACT":"DIFFERS");
            if(xok && yok) ++ok;
        } else {
            printf("trial %2d: weight(s)=%4d  attack=FAILED  (attempts=%3d, %.3fs)\n", t, sw, attempts, secs);
        }
    }
    printf("\nRESULT: fully recovered secret key (x,y) in %d/%d trials (%.1f%%)\n",
           ok,trials,100.0*ok/trials);
    printf("Expected sparsity of s: wx + wh*wy (collision-free estimate) = %d, out of N=%d\n",
           wx+wh*wy, N);

    fclose(urandom_fp);
    free(x);free(y);free(h);free(hy);free(s);free(xr);free(yr);
    return 0;
}
