/* su2_spectrum.c -- SU(2) pure-gauge glueball spectroscopy.
 *
 * Companion to su2_lgt.c (left untouched).  Same Wilson action, same staple
 * convention, so plaquettes are directly comparable.
 *
 * UPDATES
 *   Kennedy-Pendleton exact heatbath + overrelaxation.  The sampler is an
 *   exact rejection sampler (derivation in hb_sample).  Checkerboard
 *   parallelised: for a fixed direction, links on sites of one parity share
 *   no plaquette, so they update concurrently.
 *
 * OPERATORS
 *   NLEV APE smearing levels x 3 loop shapes (1x1, 2x2, 4x4) in the three
 *   spatial planes, summed over each time slice -> NOPS = 3*NLEV correlators
 *   for a GEVP.
 *
 *   v7: anisotropic.  Two couplings, BETA (spatial) and BETAT (temporal);
 *       a staple term gets BETAT when either index is the time direction.
 *       -betat sets BETAT; omitting it makes BETAT=BETA and v7 is then
 *       bit-identical to v5 for the same seed (checked against v5 directly).
 *       The record header carries MAGIC4 and BOTH couplings, so v7 files
 *       cannot be mistaken for v5 ones.
 *
 *   v5: the shape set is 1x1, 2x2, 4x4 -- sizes a factor two apart -- in place
 *   of v4's 1x1, (1x2 + 2x1), 2x2.  At every coupling the v4 set produced a
 *   normalised C(t=1) with six of nine eigenvalues below 1e-3 of the largest
 *   and a negative one, i.e. an operator basis that is effectively rank one:
 *   the shapes were too similar to carry independent information once APE
 *   smeared.  NOPS and the file format are unchanged, so v4 and v5 files are
 *   indistinguishable by header -- keep them in separate run directories.
 *   The trailing 'shapes=2' field in the summary line identifies v5 output.
 *
 * POTENTIAL + FLOW (v2)
 *   W[R][T] for R,T = 1..8 in the (mu,3) planes on spatially APE-smeared
 *   links -- the static potential, hence the string tension.  Only spatial
 *   links are smeared: the temporal sides of the loop are static-quark
 *   propagators and smearing them changes the energy being measured.
 *   Plus the gradient flow (RK3, Luescher) giving t^2<E>(t) and t0.
 *
 * OUTPUT (binary, read by gevp.py / analyse3.py)
 *   v2: int32 hdr[7] = MAGIC2, ncfg, NT, NOPS, LS, LT, NW
 *       double beta, int32 nft, double ftime[nft]
 *       records: double plaq, double op[NT][NOPS], double W[NW][NW],
 *                double E[nft]  (E = -1 when this config was not flowed)
 *
 * BUILD  gcc -O3 -march=native -fopenmp su2_spectrum.c -o su2_spectrum -lm
 * RUN    ./su2_spectrum -Ls 12 -Lt 16 -beta 2.4 -ncfg 2000 -nskip 10
 * TEST   ./su2_spectrum -selftest
 */

#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAGIC  0x53553231   /* v1: W[4][4], no flow   */
#define MAGIC2 0x53553232   /* v2: W[NW][NW], flow    */
#define MAGIC3 0x53553233   /* v3: W[NLS][NW][NW]     */
#define MAGIC4 0x53553234   /* v7: anisotropic, two betas */
#define MAGIC5 0x53553235   /* v8: + Polyakov/torelon block */
#define MAGIC6 0x53553236   /* v9: + spatial-spatial loop planes (Coulomb xi) */
#define PMAX  24            /* max Polyakov separation */
#define NW  16              /* largest Wilson loop    */
#define NFT  8              /* flow times recorded    */
#define NLSMAX 4            /* loop-smearing levels   */

typedef struct { double ar, ai, br, bi, cr, ci, dr, di; } su2;

static int LN[4], LS, LT, VOLS, VOL, NLINK;
static int NOPS, NLEV, NSMEAR, NOVER, LOOPLV;
static int LOOPSMEAR = 15, FLOWEVERY = 20, FLOWNSTEP;
static int ASMEAR = 3;   /* 4D APE steps for the anisotropy (six-plane) block */
static int NLS = 1, LSMEAR[NLSMAX];   /* loop smearing levels, increasing */
static double BETA, BETAT, FLOW_EPS = 0.05, FLOW_TMAX = 3.0;   /* BETA=spatial, BETAT=temporal */
static const double ALPHA = 0.5;
static int *NBR, *PAR[2], NPAR[2];
static su2 *U, *SB, *SAVE, *FLW, *FZ;

/* ------------------------------------------------------------------ */
static inline su2 mul(su2 A, su2 B)
{
    su2 C;
    C.ar = A.ar*B.ar - A.ai*B.ai + A.br*B.cr - A.bi*B.ci;
    C.ai = A.ar*B.ai + A.ai*B.ar + A.br*B.ci + A.bi*B.cr;
    C.br = A.ar*B.br - A.ai*B.bi + A.br*B.dr - A.bi*B.di;
    C.bi = A.ar*B.bi + A.ai*B.br + A.br*B.di + A.bi*B.dr;
    C.cr = A.cr*B.ar - A.ci*B.ai + A.dr*B.cr - A.di*B.ci;
    C.ci = A.cr*B.ai + A.ci*B.ar + A.dr*B.ci + A.di*B.cr;
    C.dr = A.cr*B.br - A.ci*B.bi + A.dr*B.dr - A.di*B.di;
    C.di = A.cr*B.bi + A.ci*B.br + A.dr*B.di + A.di*B.dr;
    return C;
}
static inline su2 dag(su2 A)
{
    su2 C;
    C.ar = A.ar;  C.ai = -A.ai;
    C.br = A.cr;  C.bi = -A.ci;
    C.cr = A.br;  C.ci = -A.bi;
    C.dr = A.dr;  C.di = -A.di;
    return C;
}
static inline su2 z2(void){ su2 z={0,0,0,0,0,0,0,0}; return z; }
static inline su2 u2(void){ su2 u={1,0,0,0,0,0,1,0}; return u; }
static inline su2 add2(su2 A, su2 B)
{
    su2 C;
    C.ar=A.ar+B.ar; C.ai=A.ai+B.ai; C.br=A.br+B.br; C.bi=A.bi+B.bi;
    C.cr=A.cr+B.cr; C.ci=A.ci+B.ci; C.dr=A.dr+B.dr; C.di=A.di+B.di;
    return C;
}
static inline double ht(su2 A){ return 0.5*(A.ar + A.dr); }
static inline su2 scale2(double a, su2 A){
    su2 C; C.ar=a*A.ar; C.ai=a*A.ai; C.br=a*A.br; C.bi=a*A.bi;
    C.cr=a*A.cr; C.ci=a*A.ci; C.dr=a*A.dr; C.di=a*A.di; return C; }

/* M = a*I + i b.sigma has det = |a|^2 + |b|^2, so M/sqrt(det) is in SU(2) */
static su2 project(su2 A)
{
    double n2 = A.ar*A.ar + A.ai*A.ai + A.br*A.br + A.bi*A.bi;
    if (n2 < 1e-30) return u2();
    double s = 1.0/sqrt(n2);
    su2 C;
    C.ar=A.ar*s; C.ai=A.ai*s; C.br=A.br*s; C.bi=A.bi*s;
    C.cr=A.cr*s; C.ci=A.ci*s; C.dr=A.dr*s; C.di=A.di*s;
    return C;
}

/* ------------------------------------------------------------------ */
/* thread-local: every OpenMP thread needs its own stream */
static __thread uint64_t rng[4];
static inline uint64_t rotl64(uint64_t x,int k){ return (x<<k)|(x>>(64-k)); }
static inline uint64_t nextr(void)
{
    const uint64_t r = rotl64(rng[1]*5,7)*9;
    const uint64_t t = rng[1] << 17;
    rng[2]^=rng[0]; rng[3]^=rng[1]; rng[1]^=rng[2]; rng[0]^=rng[3];
    rng[2]^=t; rng[3]=rotl64(rng[3],45);
    return r;
}
static inline double rnd(void){ return (double)(nextr()>>11) * 0x1.0p-53; }

static void seed_local(uint64_t seed)
{
    uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
    for (int i=0;i<4;i++){
        z += 0x9E3779B97F4A7C15ULL;
        uint64_t x = z;
        x = (x ^ (x>>30)) * 0xBF58476D1CE4E5B9ULL;
        x = (x ^ (x>>27)) * 0x94D049BB133111EBULL;
        rng[i] = x ^ (x>>31);
    }
}

/* seed every thread, master included */
static void seed_rng(uint64_t seed)
{
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        seed_local(seed + 0xD1B54A32D192ED03ULL*(uint64_t)(tid+1));
    }
}

/* ------------------------------------------------------------------ */
static inline int site(int x,int y,int z,int t){ return x + LS*(y + LS*(z + LS*t)); }
static inline int lnk(int s,int mu){ return s*4+mu; }
static inline int nbf(int s,int mu){ return NBR[s*8+2*mu+1]; }
static inline int nbb(int s,int mu){ return NBR[s*8+2*mu+0]; }

static void setup_lattice(void)
{
    VOLS=LS*LS*LS; VOL=VOLS*LT; NLINK=VOL*4;
    NBR=(int*)malloc(sizeof(int)*(size_t)VOL*8);
    for (int t=0;t<LT;t++) for (int z=0;z<LS;z++) for (int y=0;y<LS;y++) for (int x=0;x<LS;x++){
        int c[4]={x,y,z,t}, s=site(x,y,z,t);
        for (int mu=0;mu<4;mu++){
            int cp[4],cm[4];
            for(int i=0;i<4;i++){cp[i]=c[i];cm[i]=c[i];}
            cp[mu]=(cp[mu]+1)%LN[mu];
            cm[mu]=(cm[mu]-1+LN[mu])%LN[mu];
            NBR[s*8+2*mu+1]=site(cp[0],cp[1],cp[2],cp[3]);
            NBR[s*8+2*mu+0]=site(cm[0],cm[1],cm[2],cm[3]);
        }
    }
    for(int p=0;p<2;p++) PAR[p]=(int*)malloc(sizeof(int)*(size_t)VOL);
    NPAR[0]=NPAR[1]=0;
    for (int t=0;t<LT;t++) for (int z=0;z<LS;z++) for (int y=0;y<LS;y++) for (int x=0;x<LS;x++){
        int s=site(x,y,z,t), p=(x+y+z+t)&1;
        PAR[p][NPAR[p]++]=s;
    }
}

/* A = U(x+mu,nu) U(x+nu,mu)^dag U(x,nu)^dag
 * B = U(x-nu+mu,nu)^dag U(x-nu,mu)^dag U(x-nu,nu)   */
static su2 staple(int s,int mu)
{
    su2 K=z2();
    for (int nu=0;nu<4;nu++){
        if (nu==mu) continue;
        su2 A = mul(mul(U[lnk(nbf(s,mu),nu)], dag(U[lnk(nbf(s,nu),mu)])),
                    dag(U[lnk(s,nu)]));
        int cm=nbb(s,nu);
        su2 B = mul(mul(dag(U[lnk(nbf(cm,mu),nu)]), dag(U[lnk(cm,mu)])),
                    U[lnk(cm,nu)]);
        K = add2(K, add2(A,B));
    }
    return K;
}

/* v7: the same sum with the anisotropic couplings folded in, used by the
 * update kernel.  A plaquette touching the time direction carries BETAT.
 * The *smearing* kernels keep the plain unweighted staple() so that APE
 * smearing stays coupling-independent, exactly as in v5. */
static su2 staple_w(int s,int mu)
{
    su2 K=z2();
    for (int nu=0;nu<4;nu++){
        if (nu==mu) continue;
        su2 A = mul(mul(U[lnk(nbf(s,mu),nu)], dag(U[lnk(nbf(s,nu),mu)])),
                    dag(U[lnk(s,nu)]));
        int cm=nbb(s,nu);
        su2 B = mul(mul(dag(U[lnk(nbf(cm,mu),nu)]), dag(U[lnk(cm,mu)])),
                    U[lnk(cm,nu)]);
        double w = (mu==3 || nu==3) ? BETAT : BETA;
        K = add2(K, scale2(w, add2(A,B)));
    }
    return K;
}

/* x in [-1,1] with density f(x) ~ sqrt(1-x^2) exp(kappa x).
 *
 * NOTE the power: on S^3 with x = cos(theta) the volume element is
 * sin^2(theta) dtheta = sqrt(1-x^2) dx, so the x-density carries
 * sqrt(1-x^2), NOT (1-x^2).  Getting this wrong biases the whole chain. */
static double hb_sample(double kappa)
{
    if (kappa < 2.0){
        /* flat rejection; f <= e^kappa on [-1,1], efficiency ~0.79 at k=0 */
        double env = exp(kappa > 0 ? kappa : 0.0);
        for(;;){
            double x = 2.0*rnd()-1.0;
            if (rnd()*env < sqrt(1.0-x*x)*exp(kappa*x)) return x;
        }
    }
    /* x = 1 - y/kappa with y ~ Gamma(3/2); the proposal density is
     * kappa^{3/2}(1-x)^{1/2} e^{-kappa(1-x)}/Gamma(3/2), the ratio
     * f/g = Gamma(3/2) sqrt(1+x) e^kappa / kappa^{3/2}, maximal at x=1.
     * Acceptance is sqrt((1+x)/2).                                   */
    for(;;){
        double u1=rnd(), u2=rnd(), u3=rnd();
        double z  = sqrt(-2.0*log(u1))*cos(2.0*M_PI*u2);   /* N(0,1) */
        double y  = -log(u3) + 0.5*z*z;                    /* Gamma(3/2) */
        double x  = 1.0 - y/kappa;
        if (x < -1.0) continue;
        if (rnd() < sqrt(0.5*(1.0+x))) return x;
    }
}

/* v7: when BETAT==BETA fall back to the v5 arithmetic exactly (unweighted
 * staple, kappa = BETA|K|), so v7 is bit-identical to v5 in that limit and
 * the whole update path can be validated against v5 configuration by
 * configuration.  Only the genuinely anisotropic case uses staple_w(). */
static inline su2 upd_staple(int s,int mu)
{
    return (BETAT==BETA) ? staple(s,mu) : staple_w(s,mu);
}

static void heatbath_link(int s,int mu)
{
    su2 K = upd_staple(s,mu);
    double k0=K.ar, k1=K.bi, k2=K.br, k3=K.ai;   /* K = k0 I + i k.sigma */
    double d2 = k0*k0 + k1*k1 + k2*k2 + k3*k3;
    if (d2 < 1e-30) return;
    double sq=sqrt(d2), kap=(BETAT==BETA)?BETA*sq:sq, inv=1.0/sq;   /* v7: staple already carries beta */

    su2 W;                                        /* W = K/sqrt(det) in SU(2) */
    W.ar= k0*inv; W.ai= k3*inv; W.br= k2*inv; W.bi= k1*inv;
    W.cr=-k2*inv; W.ci= k1*inv; W.dr= k0*inv; W.di=-k3*inv;

    double v0 = hb_sample(kap);
    double rr = sqrt(fabs(1.0-v0*v0));
    double ct = 2.0*rnd()-1.0, st = sqrt(fabs(1.0-ct*ct)), ph = 2.0*M_PI*rnd();
    double v3=rr*ct, v1=rr*st*cos(ph), v2=rr*st*sin(ph);

    su2 V;
    V.ar=v0;  V.ai=v3;
    V.br=v2;  V.bi=v1;
    V.cr=-v2; V.ci=v1;
    V.dr=v0;  V.di=-v3;

    U[lnk(s,mu)] = mul(dag(W), V);
}

/* U -> W^dag U^dag W^dag with W = K/sqrt(det): 0.5 Tr(UK) preserved exactly */
static void overrelax_link(int s,int mu)
{
    su2 Kd = dag(upd_staple(s,mu));
    U[lnk(s,mu)] = project(mul(mul(Kd, dag(U[lnk(s,mu)])), Kd));
}

static void sweep(void)
{
    for (int mu=0;mu<4;mu++)
        for (int pass=0;pass<2;pass++){
            int p=(mu*2+pass)&1;
            #pragma omp parallel for schedule(static)
            for (int i=0;i<NPAR[p];i++) heatbath_link(PAR[p][i],mu);
        }
    for (int r=0;r<NOVER;r++)
        for (int mu=0;mu<4;mu++)
            for (int pass=0;pass<2;pass++){
                int p=(mu*2+pass)&1;
                #pragma omp parallel for schedule(static)
                for (int i=0;i<NPAR[p];i++) overrelax_link(PAR[p][i],mu);
            }
}

/* ------------------------------------------------------------------ */
/* Multilevel (slab) noise reduction.
 *
 * Time slices whose index is a multiple of SLABL are held fixed; the links
 * strictly between them are re-sampled with the ordinary heatbath+
 * overrelaxation kernel.  The blocks are independent given the frozen
 * slices, and re-sampling an interior from its conditional distribution is a
 * Gibbs step, so the chain stays in the correct ensemble.
 *
 * The loop is then averaged over the rounds.  This is the joint-average form:
 * it reduces the variance of W by ~1/n, not the n^(k-1) of the fully
 * factorised Luscher-Weisz scheme, which would need the colour tensor of each
 * block kept separately.  It is unbiased, which is the property that matters.
 * SLABL=1 makes every slice a boundary, so slab_sweep() is the identity --
 * -selftest uses that to check the averaging path changes nothing. */
static int SLABL = 4, SLABSW = 1;

static inline int interior(int s){ return (s/VOLS) % SLABL != 0; }

static void slab_sweep(void)
{
    for (int mu=0;mu<4;mu++)
        for (int pass=0;pass<2;pass++){
            int p=(mu*2+pass)&1;
            #pragma omp parallel for schedule(static)
            for (int i=0;i<NPAR[p];i++){
                int s=PAR[p][i];
                if (interior(s)) heatbath_link(s,mu);
            }
        }
    for (int r=0;r<NOVER;r++)
        for (int mu=0;mu<4;mu++)
            for (int pass=0;pass<2;pass++){
                int p=(mu*2+pass)&1;
                #pragma omp parallel for schedule(static)
                for (int i=0;i<NPAR[p];i++){
                    int s=PAR[p][i];
                    if (interior(s)) overrelax_link(s,mu);
                }
            }
}

/* ------------------------------------------------------------------ */
static void ape_smear(void)
{
    #pragma omp parallel for schedule(static)
    for (int s=0;s<VOL;s++){
        for (int mu=0;mu<4;mu++){
            /* NOTE: in this convention 0.5 Tr(U K) is maximised at U = K^dag/|K|
             * (the vector parts are anti-parallel), so the APE sum needs K^dag. */
            su2 K=dag(staple(s,mu)), u=U[lnk(s,mu)], w;
            double b=1.0-ALPHA, a=ALPHA/6.0;
            w.ar=b*u.ar+a*K.ar; w.ai=b*u.ai+a*K.ai;
            w.br=b*u.br+a*K.br; w.bi=b*u.bi+a*K.bi;
            w.cr=b*u.cr+a*K.cr; w.ci=b*u.ci+a*K.ci;
            w.dr=b*u.dr+a*K.dr; w.di=b*u.di+a*K.di;
            SB[lnk(s,mu)] = project(w);
        }
    }
    su2 *t=U; U=SB; SB=t;
}

static double plaquette_at(int s,int mu,int nu)
{
    su2 P = mul(mul(U[lnk(s,mu)], U[lnk(nbf(s,mu),nu)]),
                mul(dag(U[lnk(nbf(s,nu),mu)]), dag(U[lnk(s,nu)])));
    return ht(P);
}
static double PLAQS_G=0.0, PLAQT_G=0.0;   /* v7: spatial and temporal averages */
static double measure_plaquette(void)
{
    double sum=0.0, ss=0.0, st=0.0;
    #pragma omp parallel for schedule(static) reduction(+:sum,ss,st)
    for (int s=0;s<VOL;s++)
        for (int mu=0;mu<3;mu++)
            for (int nu=mu+1;nu<4;nu++){
                double v = plaquette_at(s,mu,nu);
                sum += v;
                if (nu==3) st += v; else ss += v;
            }
    PLAQS_G = ss/(double)(VOL*3);     /* 3 spatial planes per site */
    PLAQT_G = st/(double)(VOL*3);     /* 3 mu x time   planes per site */
    return sum/(double)(VOL*6);
}
static double rect_at(int s,int mu,int nu,int lm,int nn)
{
    su2 A=u2(); int a=s;
    for(int i=0;i<lm;i++){ A=mul(A,U[lnk(a,mu)]); a=nbf(a,mu); }
    for(int i=0;i<nn;i++){ A=mul(A,U[lnk(a,nu)]); a=nbf(a,nu); }
    for(int i=0;i<lm;i++){ a=nbb(a,mu); A=mul(A,dag(U[lnk(a,mu)])); }
    for(int i=0;i<nn;i++){ a=nbb(a,nu); A=mul(A,dag(U[lnk(a,nu)])); }
    return ht(A);
}

/* ops[t*NOPS + lv*3 + shape] for the current smearing level lv */
static void measure_ops_level(double *ops,int lv)
{
    static const int PL[3][2]={{0,1},{0,2},{1,2}};
    #pragma omp parallel
    {
        double *loc=(double*)calloc((size_t)LT*3,sizeof(double));
        #pragma omp for schedule(static)
        for (int s=0;s<VOL;s++){
            int t=s/VOLS;
            for (int p=0;p<3;p++){
                int mu=PL[p][0], nu=PL[p][1];
                loc[t*3+0] += rect_at(s,mu,nu,1,1);
                loc[t*3+1] += rect_at(s,mu,nu,2,2);
                loc[t*3+2] += rect_at(s,mu,nu,4,4);
            }
        }
        #pragma omp critical
        for(int t=0;t<LT;t++) for(int sh=0;sh<3;sh++)
            ops[t*NOPS+lv*3+sh] += loc[t*3+sh];
        free(loc);
    }
    for(int t=0;t<LT;t++)
        for(int sh=0;sh<3;sh++)
            ops[t*NOPS+lv*3+sh]/=3.0*VOLS;
}

/* v1 kernel, kept for reference; v2 measures the (mu,3) potential instead.
 * Not used by the current measurement path. */
static void measure_loops(double W[4][4]) __attribute__((unused));
static void measure_loops(double W[4][4])
{
    static const int PL[3][2]={{0,1},{0,2},{1,2}};
    memset(W,0,sizeof(double)*16);
    #pragma omp parallel
    {
        double loc[4][4]; memset(loc,0,sizeof(loc));
        #pragma omp for schedule(static)
        for (int s=0;s<VOL;s++)
            for (int p=0;p<3;p++)
                for (int R=1;R<=4;R++)
                    for (int T=1;T<=4;T++)
                        loc[R-1][T-1]+=rect_at(s,PL[p][0],PL[p][1],R,T);
        #pragma omp critical
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) W[i][j]+=loc[i][j];
    }
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) W[i][j]/=(3.0*VOL);
}

/* ------------------------------------------------------------------ */
/* APE smearing restricted to spatial links.  Same kernel and convention as
 * ape_smear(), but mu=3 is passed through untouched. */
static void smear_spatial(int n)
{
    for (int k=0;k<n;k++){
        #pragma omp parallel for schedule(static)
        for (int s=0;s<VOL;s++){
            for (int mu=0;mu<3;mu++){
                su2 K=dag(staple(s,mu)), u=U[lnk(s,mu)], w;
                double b=1.0-ALPHA, a=ALPHA/6.0;
                w.ar=b*u.ar+a*K.ar; w.ai=b*u.ai+a*K.ai;
                w.br=b*u.br+a*K.br; w.bi=b*u.bi+a*K.bi;
                w.cr=b*u.cr+a*K.cr; w.ci=b*u.ci+a*K.ci;
                w.dr=b*u.dr+a*K.dr; w.di=b*u.di+a*K.di;
                SB[lnk(s,mu)] = project(w);
            }
            SB[lnk(s,3)] = U[lnk(s,3)];
        }
        su2 *sw=U; U=SB; SB=sw;
    }
}

/* W[R-1][T-1] = <W(R,T)>, R along a spatial axis, T along time, averaged over
 * the three spatial directions and all sites.
 *
 * Naive evaluation is O(NW^3) per plane; this is O(NW^2) by building the
 * four sides once each.  The loop is
 *   W(R,T) = Tr[ A_R * Bp[R][T] * Ap[T][R]^dag * B_T^dag ]
 * with A the mu-path from s, B the nu-path from s, Bp[R][t] the nu-path from
 * s+R mu, and Ap[T][r] the mu-path from s+T nu.  -selftest compares every
 * (R,T) against the naive rect_at(). */
static void measure_potential(double W[NW][NW], int PMU, int PNU)
{
    memset(W,0,sizeof(double)*NW*NW);
    #pragma omp parallel
    {
        double loc[NW][NW]; memset(loc,0,sizeof(loc));
        su2 A[NW+1], B[NW+1];
        su2 Bp[(NW+1)*(NW+1)], Ap[(NW+1)*(NW+1)];
        const int K1 = NW+1;
        #pragma omp for schedule(static)
        for (int s=0;s<VOL;s++){
            for (int mu=PMU;mu<=PMU;mu++){
                const int nu=PNU;
                int q, t, r;
                A[0]=u2();
                for (r=1;r<=NW;r++){
                    q=s; for(int i=0;i<r-1;i++) q=nbf(q,mu);
                    A[r]=mul(A[r-1],U[lnk(q,mu)]);
                }
                B[0]=u2();
                for (t=1;t<=NW;t++){
                    q=s; for(int i=0;i<t-1;i++) q=nbf(q,nu);
                    B[t]=mul(B[t-1],U[lnk(q,nu)]);
                }
                for (r=1;r<=NW;r++){
                    q=s; for(int i=0;i<r;i++) q=nbf(q,mu);
                    Bp[r*K1+0]=u2();
                    for (t=1;t<=NW;t++){
                        Bp[r*K1+t]=mul(Bp[r*K1+t-1],U[lnk(q,nu)]);
                        q=nbf(q,nu);
                    }
                }
                for (t=1;t<=NW;t++){
                    q=s; for(int i=0;i<t;i++) q=nbf(q,nu);
                    Ap[t*K1+0]=u2();
                    for (r=1;r<=NW;r++){
                        Ap[t*K1+r]=mul(Ap[t*K1+r-1],U[lnk(q,mu)]);
                        q=nbf(q,mu);
                    }
                }
                for (r=1;r<=NW;r++)
                    for (t=1;t<=NW;t++){
                        su2 P=mul(mul(A[r],Bp[r*K1+t]),
                                  mul(dag(Ap[t*K1+r]),dag(B[t])));
                        loc[r-1][t-1]+=ht(P);
                    }
            }
        }
        #pragma omp critical
        for(int i=0;i<NW;i++) for(int j=0;j<NW;j++) W[i][j]+=loc[i][j];
    }
    for(int i=0;i<NW;i++) for(int j=0;j<NW;j++) W[i][j]/=(3.0*VOL);
}

/* ------------------------------------------------------------------ */
/* Polyakov loops and torelon correlators, all four directions (v8).
 *
 * P_mu(x) = (1/2) Tr prod_{i<LN[mu]} U_mu(x+i mu)  -- real for SU(2),
 * because every product of SU(2) links is in SU(2).
 * C_mu(r) = <P(x) P(x + r nu)> - <P>^2, averaged over the three nu != mu.
 *
 * This is the only observable here that breaks the R<->T symmetry of the
 * Wilson loop: a spatial torelon wraps L_s at cost sigma L_s a_s, a temporal
 * one wraps L_t at sigma L_t a_t, so
 *      m_s / m_t = (L_s/L_t) * (a_s/a_t) = (L_s/L_t) * xi
 * with no perturbative coefficient anywhere. */
static int RMAX;
static void measure_polyakov(double C[4][PMAX], double mean[4])
{
    double *P = (double*)malloc(sizeof(double)*VOL);
    for (int mu=0;mu<4;mu++){
        double acc=0.0;
        #pragma omp parallel for schedule(static) reduction(+:acc)
        for (int s=0;s<VOL;s++){
            su2 A=u2(); int a=s;
            for(int i=0;i<LN[mu];i++){ A=mul(A,U[lnk(a,mu)]); a=nbf(a,mu); }
            double v=ht(A);
            P[s]=v; acc+=v;
        }
        mean[mu]=acc/(double)VOL;
        double m2=mean[mu]*mean[mu];
        for (int r=1;r<=RMAX;r++){
            double sum=0.0; long cnt=0;
            for (int nu=0;nu<4;nu++){
                if (nu==mu) continue;
                #pragma omp parallel for schedule(static) reduction(+:sum,cnt)
                for (int s=0;s<VOL;s++){
                    int a=s; for(int i=0;i<r;i++) a=nbf(a,nu);
                    sum += P[s]*P[a]; cnt++;
                }
            }
            C[mu][r-1] = sum/(double)cnt - m2;
        }
    }
    free(P);
}

/* ------------------------------------------------------------------ */
/* Gradient flow.  E(t) is the action density; t0 solves t^2 E(t) = 0.3. */
static double measure_E(void)
{
    double sum=0.0;
    #pragma omp parallel for schedule(static) reduction(+:sum)
    for (int s=0;s<VOL;s++)
        for (int mu=0;mu<3;mu++)
            for (int nu=mu+1;nu<4;nu++)
                sum += 1.0 - plaquette_at(s,mu,nu);
    return sum/(double)VOL;
}

/* Z = -(U K - K^dag U^dag)/2 -- the direction that lowers  -beta/2 Re Tr(UK).
 * Z is traceless anti-hermitian, so Z = i n.sigma with
 *   n1 = Im Z01 = Z.bi,  n2 = Re Z01 = Z.br,  n3 = Im Z00 = Z.ai. */
static void flow_force(su2 *V, su2 *Z)
{
    su2 *keep=U; U=V;
    #pragma omp parallel for schedule(static)
    for (int s=0;s<VOL;s++)
        for (int mu=0;mu<4;mu++){
            /* v7: flow force keeps the UNWEIGHTED staple, exactly as v5 -- the
             * flow is not used for the mass and its step convention absorbs beta. */
            su2 K=staple(s,mu), u=V[lnk(s,mu)], A=mul(u,K), Ad=dag(A), z;
            z.ar=0.5*(Ad.ar-A.ar); z.ai=0.5*(Ad.ai-A.ai);
            z.br=0.5*(Ad.br-A.br); z.bi=0.5*(Ad.bi-A.bi);
            z.cr=0.5*(Ad.cr-A.cr); z.ci=0.5*(Ad.ci-A.ci);
            z.dr=0.5*(Ad.dr-A.dr); z.di=0.5*(Ad.di-A.di);
            Z[lnk(s,mu)]=z;
        }
    U=keep;
}

/* exp(c Z) for Z = i n.sigma */
static inline su2 expZ(su2 Z, double c)
{
    double n1=Z.bi, n2=Z.br, n3=Z.ai;
    double sn=sqrt(n1*n1+n2*n2+n3*n3);
    su2 E;
    if (sn < 1e-14){ E=u2(); return E; }
    double th=c*sn, s=sin(th)/sn, co=cos(th);
    /* exp(th * i n.sigma/sn) = cos(th) I + (sin th/sn) * [[i n3, i n1+n2],
     *                                                    [i n1-n2, -i n3]] */
    E.ar=co;      E.ai= s*n3;
    E.br= s*n2;   E.bi= s*n1;
    E.cr=-s*n2;   E.ci= s*n1;
    E.dr=co;      E.di=-s*n3;
    return E;
}

/* V[i] = exp(c*Z[i]) V[i], in place (Z precomputed from V) */
static void flow_stage(su2 *V, su2 *Z, double c)
{
    #pragma omp parallel for schedule(static)
    for (int i=0;i<NLINK;i++) V[i]=mul(expZ(Z[i],c),V[i]);
}

/* one midpoint step: two half-steps whose lengths sum to exactly eps.
 * (An RK3 with stage lengths 1/4, 8/9, 3/4 integrates 1.889*eps per step --
 * the free-field test catches that: E/E0 must equal exp(-2 k^2 t).) */
static void flow_step(su2 *V, su2 *Z, double eps)
{
    flow_force(V,Z); flow_stage(V,Z,0.5*eps);
    flow_force(V,Z); flow_stage(V,Z,0.5*eps);
}

static double FTIME[NFT];

/* flow the current U to FLOW_TMAX, filling E[k] at the fixed times FTIME[k].
 * Returns nothing; U is left at the largest flow time, the caller restores. */
static void run_flow(double E[NFT])
{
    int n=FLOWNSTEP;
    double eps=FLOW_TMAX/n;
    for(int k=0;k<NFT;k++) E[k]=-1.0;
    memcpy(FLW,U,sizeof(su2)*NLINK);
    int next=0;
    for(int i=1;i<=n;i++){
        flow_step(FLW,FZ,eps);
        double t=i*eps;
        while(next<NFT && t >= FTIME[next]-1e-9){
            memcpy(U,FLW,sizeof(su2)*NLINK);
            E[next]=measure_E();
            next++;
        }
    }
}

static double total_action(void)
{
    double sum=0.0;
    for (int s=0;s<VOL;s++)
        for (int mu=0;mu<3;mu++)
            for (int nu=mu+1;nu<4;nu++)
                sum += ((nu==3)?BETAT:BETA) * (1.0 - plaquette_at(s,mu,nu));
    return sum;
}

static void hot_start(void)
{
    for (int i=0;i<NLINK;i++){
        double p0,p1,p2,p3,m;
        do{
            p0=rnd()*2-1; p1=rnd()*2-1; p2=rnd()*2-1; p3=rnd()*2-1;
            m=sqrt(p0*p0+p1*p1+p2*p2+p3*p3);
        } while (m<1e-6);
        p0/=m; p1/=m; p2/=m; p3/=m;
        U[i].ar= p0; U[i].ai= p3;
        U[i].br= p2; U[i].bi= p1;
        U[i].cr=-p2; U[i].ci= p1;
        U[i].dr= p0; U[i].di=-p3;
    }
}
static void cold_start(void){ for (int i=0;i<NLINK;i++) U[i]=u2(); }

/* ------------------------------------------------------------------ */
static int selftest(void)
{
    int bad=0;

    LS=6; LT=8; LN[0]=LN[1]=LN[2]=LS; LN[3]=LT;
    NLEV=1; NOPS=3; NSMEAR=1; NOVER=0; LOOPLV=0; BETA=2.4; BETAT=BETA;  /* selftest runs in the isotropic limit */
    setup_lattice();
    U   =(su2*)malloc(sizeof(su2)*NLINK);
    SB  =(su2*)malloc(sizeof(su2)*NLINK);
    SAVE=(su2*)malloc(sizeof(su2)*NLINK);
    FLW =(su2*)malloc(sizeof(su2)*NLINK);
    FZ  =(su2*)malloc(sizeof(su2)*NLINK);
    seed_rng(12345);
    hot_start();

    /* 1. staple gives the right dS vs brute force */
    for (int trial=0;trial<20;trial++){
        int s=(int)(rnd()*VOL), mu=(int)(rnd()*4);
        su2 K=upd_staple(s,mu), P=mul(U[lnk(s,mu)],K);
        double Qold=0.5*(P.ar+P.dr), S0=total_action();
        su2 R;
        double r1=0.3,r2=-0.2,r3=0.15, nrm=1.0/sqrt(1+r1*r1+r2*r2+r3*r3);
        R.ar=nrm; R.ai=r3*nrm; R.br=r2*nrm; R.bi=r1*nrm;
        R.cr=-r2*nrm; R.ci=r1*nrm; R.dr=nrm; R.di=-r3*nrm;
        su2 uo=U[lnk(s,mu)];
        U[lnk(s,mu)]=mul(R,uo);
        double S1=total_action();
        su2 P2=mul(U[lnk(s,mu)],upd_staple(s,mu));
        double Qnew=0.5*(P2.ar+P2.dr);
        double pred=(BETAT==BETA)?-BETA*(Qnew-Qold):-(Qnew-Qold);
        double rel=fabs((S1-S0)-pred)/(fabs(S1-S0)+1e-12);
        if(rel>1e-9) bad++;
        U[lnk(s,mu)]=uo;
    }
    printf("staple / dS          : %2d/20 wrong   %s\n",bad,bad?"FAIL":"PASS");

    /* 2. overrelaxation preserves 0.5 Tr(UK) exactly */
    int bado=0;
    for (int trial=0;trial<500;trial++){
        int s=(int)(rnd()*VOL), mu=(int)(rnd()*4);
        su2 K=upd_staple(s,mu), P=mul(U[lnk(s,mu)],K); double a0=0.5*(P.ar+P.dr);
        overrelax_link(s,mu);
        su2 P2=mul(U[lnk(s,mu)],K); double a1=0.5*(P2.ar+P2.dr);
        if(fabs(a1-a0)>1e-9) bado++;
    }
    printf("overrelax preserves  : %2d/500 wrong  %s\n",bado,bado?"FAIL":"PASS");
    bad|=bado;

    /* 3. heatbath sampler mean vs exact coth(k)-1/k */
    {
        double kap=8.0, acc=0.0; int N=4000000;
        for(int i=0;i<N;i++) acc+=hb_sample(kap);
        acc/=N;
        double nu=0,de=0; int M=400000;
        for(int i=0;i<=M;i++){ double x=-1.0+2.0*i/M, w=(i==0||i==M)?1:(i%2?4:2);
            double g=sqrt(1-x*x)*exp(kap*x); de+=w*g; nu+=w*x*g; }
        double ex=nu/de;
        int ok=fabs(acc-ex)<2e-3;
        printf("hb sampler k=8       : <v>=%.5f exact=%.5f  %s\n",acc,ex,ok?"PASS":"FAIL");
        bad|=!ok;
    }

    /* 4. heatbath reproduces the known plaquette */
    {
        BETA=2.4; BETAT=BETA; cold_start();
        for(int i=0;i<600;i++) sweep();
        double p=measure_plaquette();
        int ok=fabs(p-0.629)<0.02;
        printf("plaquette b=2.4 6^3x8: %.4f (expect ~0.629)  %s\n",p,ok?"PASS":"FAIL");
        bad|=!ok;
    }
    /* 5. single-link conditional distribution, checked against exact integral */
    {
        int s=(int)(rnd()*VOL), mu=(int)(rnd()*4);
        su2 K=upd_staple(s,mu);
        double k0=K.ar,k1=K.bi,k2=K.br,k3=K.ai;
        double d2=k0*k0+k1*k1+k2*k2+k3*k3, sq=sqrt(d2), kap=(BETAT==BETA)?BETA*sq:sq;
        int N=200000; double acc=0.0;
        for(int i=0;i<N;i++){
            heatbath_link(s,mu);
            su2 P=mul(U[lnk(s,mu)],K);
            acc += 0.5*(P.ar+P.dr);
        }
        acc/=N;
        /* exact <v0> = int x(1-x^2)e^{kx} / int (1-x^2)e^{kx}, Simpson */
        double num=0,den=0; int M=400000;
        for(int i=0;i<=M;i++){ double x=-1.0+2.0*i/M, w=(i==0||i==M)?1:(i%2?4:2);
            double f=sqrt(1-x*x)*exp(kap*x); den+=w*f; num+=w*x*f; }
        double target=sq*num/den;
        int ok=fabs(acc-target)/target<2e-3;
        printf("single-link <0.5TrUK>: %.5f target %.5f (kap=%.3f) %s\n",acc,target,kap,ok?"PASS":"FAIL");
        bad|=!ok;
    }

    /* 6. unitarity after sweeps */
    {
        double mx=0.0;
        for(int i=0;i<NLINK;i++){
            su2 M=mul(U[i],dag(U[i]));
            mx=fmax(mx,fabs(M.ar-1)); mx=fmax(mx,fabs(M.dr-1));
            mx=fmax(mx,fabs(M.ai)); mx=fmax(mx,fabs(M.bi));
            mx=fmax(mx,fabs(M.cr)); mx=fmax(mx,fabs(M.di));
            mx=fmax(mx,fabs(M.br));
        }
        printf("unitarity          : max|U U^dag - 1| = %.2e %s\n",mx,mx<1e-12?"PASS":"FAIL");
        bad|=!(mx<1e-12);
    }

    /* 7. fast Wilson-loop kernel vs naive rect_at, every (R,T) */
    {
        double W[NW][NW], Wk[NW][NW], mx2=0.0;
        memset(W,0,sizeof(W));
        for(int pm=0;pm<3;pm++){
            memset(Wk,0,sizeof(Wk));
            measure_potential(Wk,pm,3);
            for(int a=0;a<NW;a++) for(int b=0;b<NW;b++) W[a][b]+=Wk[a][b];
        }
        for(int R=1;R<=NW;R++) for(int T=1;T<=NW;T++){
            double s2=0.0;
            for(int s=0;s<VOL;s++) for(int mu=0;mu<3;mu++)
                s2+=rect_at(s,mu,3,R,T);
            s2/=(3.0*VOL);
            mx2=fmax(mx2,fabs(W[R-1][T-1]-s2));
        }
        printf("loop kernel        : max|fast-naive| = %.2e %s\n",mx2,mx2<1e-9?"PASS":"FAIL");
        bad|=!(mx2<1e-9);
    }

    /* 8. exp(Z) is unitary */
    {
        su2 Z; Z.ar=0; Z.ai=0.13; Z.br=-0.27; Z.bi=0.41;
        Z.cr=0.27; Z.ci=0.41; Z.dr=0; Z.di=-0.13;
        double m1=0.0;
        for(int k=0;k<5;k++){
            su2 G=expZ(Z,0.1*(k+1)), P=mul(G,dag(G));
            m1=fmax(m1,fabs(P.ar-1)); m1=fmax(m1,fabs(P.dr-1));
            m1=fmax(m1,fabs(P.ai)); m1=fmax(m1,fabs(P.bi));
            m1=fmax(m1,fabs(P.cr)); m1=fmax(m1,fabs(P.di));
            m1=fmax(m1,fabs(P.br));
        }
        printf("flow exp(Z) unitary: max|E E^dag - 1| = %.2e %s\n",m1,m1<1e-13?"PASS":"FAIL");
        bad|=!(m1<1e-13);
    }

    /* 9. the flow lowers the action at every step, E falls, t^2 E rises */
    {
        int nst=40, mono=1, monoE=1;
        double eps=0.05, prev=total_action(), E0=measure_E(), E1, Ehalf=E0;
        memcpy(FLW,U,sizeof(su2)*NLINK);
        for(int i=0;i<nst;i++){
            double Eprev=measure_E();
            flow_step(FLW,FZ,eps);
            memcpy(U,FLW,sizeof(su2)*NLINK);
            double S=total_action(), E=measure_E();
            if(S>prev+1e-10) mono=0;
            if(E>Eprev+1e-12) monoE=0;
            prev=S; E1=E;
            if(i==nst/2-1) Ehalf=E;
        }
        double th2=nst/2*eps, t2=nst*eps;
        printf("flow lowers action : %d steps monotone      %s\n",nst,mono?"PASS":"FAIL");
        printf("flow E falls       : %.4f -> %.4f      %s\n",E0,E1,monoE?"PASS":"FAIL");
        printf("flow t^2 E rises   : %.4f (t=%.1f) -> %.4f (t=%.1f)  %s\n",
               th2*th2*Ehalf,th2,t2*t2*E1,t2, (t2*t2*E1 > th2*th2*Ehalf)?"PASS":"FAIL");
        bad|=!mono; bad|=!monoE; bad|=!(t2*t2*E1 > th2*th2*Ehalf);
    }

    /* 10. free-field check: a weak plane wave must decay as exp(-2 k^2 t).
     * This fixes the flow-time normalisation with no conventions involved:
     * the ratio E(t)/E(0) is normalisation-free. */
    {
        cold_start();
        double eps=0.02, k2=4.0*sin(M_PI/LS)*sin(M_PI/LS);
        for (int s=0;s<VOL;s++){
            int x=s%LS;
            double th=eps*cos(2.0*M_PI*x/LS);
            su2 P; P.ar=cos(th); P.ai=sin(th);
            P.br=0; P.bi=0; P.cr=0; P.ci=0;
            P.dr=cos(th); P.di=-sin(th);
            U[lnk(s,2)]=P;
        }
        double E0=measure_E();
        memcpy(FLW,U,sizeof(su2)*NLINK);
        int nst=30; double e2=0.02;
        for(int i=0;i<nst;i++) flow_step(FLW,FZ,e2);
        memcpy(U,FLW,sizeof(su2)*NLINK);
        double E1=measure_E();
        double tt=nst*e2, pred=exp(-2.0*k2*tt), got=E1/E0;
        double rel=fabs(got-pred)/pred;
        printf("flow free-field    : E/E0=%.5f expect %.5f (t=%.2f) %s\n",
               got,pred,tt,rel<0.05?"PASS":"FAIL");
        bad|=!(rel<0.05);
        cold_start();
    }

    /* 11. the multilevel averaging path must change nothing when SLABL=1
     * (every slice is a boundary, so slab_sweep() is the identity).  This
     * checks the nesting/restore logic, which is where a bug would hide. */
    {
        double Wp[NW][NW], Wm[NW][NW], Wk[NW][NW];
        int saveL=SLABL, saveS=SLABSW;
        SLABL=1; SLABSW=3;
        memcpy(SAVE,U,sizeof(su2)*NLINK);
        measure_potential(Wp,0,3);
        memset(Wm,0,sizeof(Wm));
        for(int r=0;r<SLABSW;r++){
            if(r>0){
                slab_sweep();
                memcpy(SAVE,U,sizeof(su2)*NLINK);
            }
            memset(Wk,0,sizeof(Wk));
            for(int j=0;j<3;j++) smear_spatial(1);
            measure_potential(Wk,0,3);
            for(int a=0;a<NW;a++) for(int b=0;b<NW;b++) Wm[a][b]+=Wk[a][b];
            memcpy(U,SAVE,sizeof(su2)*NLINK);
        }
        double mx3=0.0;
        for(int a=0;a<NW;a++) for(int b=0;b<NW;b++)
            mx3=fmax(mx3,fabs(Wm[a][b]/SLABSW - Wp[a][b]));
        printf("multilevel identity: max|avg-plain| = %.2e %s\n",mx3,mx3<1e-15?"PASS":"FAIL");
        bad|=!(mx3<1e-15);
        SLABL=saveL; SLABSW=saveS;
    }

    printf("SELFTEST %s\n", bad?"FAIL":"PASS");
    return bad?1:0;
}

/* ------------------------------------------------------------------ */
int main(int argc,char**argv)
{
    int Ls=12, Lt=16, therm=500, ncfg=1000, nskip=10, nlev=5, nsmear=8, nover=3, lvloop=2;
    double beta=2.4, betat=-1.0, feps=0.05, ftmax=3.0;
    int lsmear=15, fevery=20;
    int slabL=4, slabsw=1;
    int lsmear_list[NLSMAX]; int nls=0;
    uint64_t seed=20241111ULL;
    char out[256]="spec.bin";

    if (argc>1 && !strcmp(argv[1],"-selftest")) return selftest();

    for (int i=1;i<argc;i++){
        if(!strcmp(argv[i],"-Ls")) Ls=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-Lt")) Lt=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-beta")) beta=atof(argv[++i]);
        else if(!strcmp(argv[i],"-betat")) betat=atof(argv[++i]);
        else if(!strcmp(argv[i],"-therm")) therm=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-ncfg")) ncfg=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nskip")) nskip=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nlev")) nlev=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nsmear")) nsmear=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nover")) nover=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-lvloop")) lvloop=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-lsmear")) lsmear=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-lsmears")){
            /* comma list, e.g. 4,15,30 -- loop smearing levels */
            char *p=argv[++i]; nls=0;
            while(*p && nls<NLSMAX){
                lsmear_list[nls++]=atoi(p);
                while(*p && *p!=',') p++;
                if(*p==',') p++;
            }
        }
        else if(!strcmp(argv[i],"-flow_eps")) feps=atof(argv[++i]);
        else if(!strcmp(argv[i],"-flow_tmax")) ftmax=atof(argv[++i]);
        else if(!strcmp(argv[i],"-flow_every")) fevery=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-slab")) slabL=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-slabsw")) slabsw=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-seed")) seed=strtoull(argv[++i],0,10);
        else if(!strcmp(argv[i],"-out")) snprintf(out,sizeof(out),"%s",argv[++i]);
        else { fprintf(stderr,"unknown arg %s\n",argv[i]); return 1; }
    }

    LS=Ls; LT=Lt; LN[0]=LN[1]=LN[2]=LS; LN[3]=LT;
    RMAX=(LS<LT?LS:LT)/2 - 1; if(RMAX>PMAX) RMAX=PMAX; if(RMAX<1) RMAX=1;
    BETA=beta; BETAT=(betat>0.0)?betat:beta; NLEV=nlev; NSMEAR=nsmear; NOVER=nover;
    NOPS=3*NLEV; LOOPLV=lvloop; if(LOOPLV>=NLEV) LOOPLV=NLEV-1;
    LOOPSMEAR=lsmear; FLOWEVERY=fevery; FLOW_EPS=feps; FLOW_TMAX=ftmax;
    /* loop smearing levels: from -lsmears if given, else the single -lsmear */    NLS=0;
    if(nls>0){
        int tmp[NLSMAX];
        for(int i=0;i<nls;i++) tmp[i]=lsmear_list[i];
        for(int i=1;i<nls;i++) for(int j=0;j<nls-i;j++) if(tmp[j]>tmp[j+1]){
            int t=tmp[j]; tmp[j]=tmp[j+1]; tmp[j+1]=t; }
        for(int i=0;i<nls;i++) if(tmp[i]>0 && (NLS==0||tmp[i]!=LSMEAR[NLS-1]))
            LSMEAR[NLS++]=tmp[i];
    }
    if(NLS==0) LSMEAR[NLS++]=LOOPSMEAR>0?LOOPSMEAR:15;
    LOOPSMEAR=LSMEAR[NLS-1];
    SLABL=slabL>0?slabL:1; SLABSW=slabsw>0?slabsw:1;
    if(LT%SLABL) fprintf(stderr,"warning: SLABL=%d does not divide Lt=%d\n",SLABL,LT);
    FLOWNSTEP=(int)(FLOW_TMAX/FLOW_EPS+0.5);
    if(FLOWNSTEP<4) FLOWNSTEP=4;
    for(int k=0;k<NFT;k++) FTIME[k]=FLOW_TMAX*(k+1)/NFT;

    setup_lattice();
    U   =(su2*)malloc(sizeof(su2)*NLINK);
    SB  =(su2*)malloc(sizeof(su2)*NLINK);
    SAVE=(su2*)malloc(sizeof(su2)*NLINK);
    FLW =(su2*)malloc(sizeof(su2)*NLINK);
    FZ  =(su2*)malloc(sizeof(su2)*NLINK);
    seed_rng(seed);
    cold_start();

    double t0=omp_get_wtime();
    for(int i=0;i<therm;i++) sweep();
    double t1=omp_get_wtime();

    FILE *f=fopen(out,"wb");
    if(!f){ fprintf(stderr,"cannot open %s\n",out); return 1; }
    int32_t hdr[10]={MAGIC6,ncfg,LT,NOPS,LS,LT,NW,NLS,RMAX,6};
    fwrite(hdr,sizeof(int32_t),10,f);
    fwrite(&BETA,sizeof(double),1,f);
    fwrite(&BETAT,sizeof(double),1,f);
    int32_t nft=NFT; fwrite(&nft,sizeof(int32_t),1,f);
    fwrite(FTIME,sizeof(double),NFT,f);
    for(int k=0;k<NLS;k++){ int32_t v=LSMEAR[k]; fwrite(&v,sizeof(int32_t),1,f); }
    for(int k=NLS;k<NLSMAX;k++){ int32_t v=-1; fwrite(&v,sizeof(int32_t),1,f); }
    if(getenv("SU2_VERBOSE"))
        fprintf(stderr,"loop smearing levels:");
    for(int k=0;k<NLS;k++) if(getenv("SU2_VERBOSE")) fprintf(stderr," %d",LSMEAR[k]);

    double *ops=(double*)malloc(sizeof(double)*(size_t)LT*NOPS);
    double W[NLSMAX][NW][NW], WA[6][NW][NW], E[NFT];
    double plq_acc=0.0;

    for (int m=0;m<ncfg;m++){
        for(int k=0;k<nskip;k++) sweep();
        double plq=measure_plaquette();
        plq_acc+=plq;
        double PC[4][PMAX], PM[4];
        memset(PC,0,sizeof(PC));
        measure_polyakov(PC,PM);

        memcpy(SAVE,U,sizeof(su2)*NLINK);
        memset(ops,0,sizeof(double)*(size_t)LT*NOPS);
        memset(W,0,sizeof(W));
        memset(WA,0,sizeof(WA));
        for (int lv=0; lv<NLEV; lv++){
            measure_ops_level(ops,lv);
            if(lv<NLEV-1) for(int k=0;k<NSMEAR;k++) ape_smear();
        }
        memcpy(U,SAVE,sizeof(su2)*NLINK);

        /* potential: spatial-only smearing, loops in the (mu,3) planes.
         * Levels are nested -- smear once per step and measure at each.
         * Rounds > 1 is the multilevel average: re-sample the slab interior,
         * re-measure, accumulate.  Unbiased; see slab_sweep(). */
        {
            for(int r=0;r<SLABSW;r++){
                if(r>0){
                    slab_sweep();
                    memcpy(SAVE,U,sizeof(su2)*NLINK);
                }
                int done=0;
                for(int k=0;k<NLS;k++){
                    for(int j=done;j<LSMEAR[k];j++) smear_spatial(1);
                    done=LSMEAR[k];
                    double Wk[NW][NW];
                    /* temporal planes (mu,3): area a_s a_t, Coulomb c/xi */
                    for(int pm=0;pm<3;pm++){
                        memset(Wk,0,sizeof(Wk));
                        measure_potential(Wk,pm,3);
                        for(int a=0;a<NW;a++) for(int b=0;b<NW;b++) W[k][a][b]+=Wk[a][b];
                    }
                    (void)0;
                }
                memcpy(U,SAVE,sizeof(su2)*NLINK);
            }
            for(int k=0;k<NLS;k++) for(int a=0;a<NW;a++) for(int b=0;b<NW;b++)
                W[k][a][b]/=(double)SLABSW;
            /* anisotropy block: six planes, all measured on links that have
             * had ASMEAR steps of 4D APE, so a spatial-spatial plane and a
             * spatial-temporal plane are treated identically.  With spatial-only
             * smearing the two families are not comparable and the isotropic
             * control returns xi = 0.23 instead of 1. */
            {
                static const int PX[6]={0,1,2,0,0,1}, PY[6]={3,3,3,1,2,2};
                memcpy(U,SAVE,sizeof(su2)*NLINK);
                for(int j=0;j<ASMEAR;j++) ape_smear();
                for(int pl=0;pl<6;pl++){
                    double Wq[NW][NW];
                    memset(Wq,0,sizeof(Wq));
                    measure_potential(Wq,PX[pl],PY[pl]);
                    for(int a=0;a<NW;a++) for(int b=0;b<NW;b++) WA[pl][a][b]+=Wq[a][b];
                }
                for(int pl=0;pl<6;pl++) for(int a=0;a<NW;a++) for(int b=0;b<NW;b++)
                    WA[pl][a][b]/=(double)SLABSW;
                memcpy(U,SAVE,sizeof(su2)*NLINK);
            }
        }
        memcpy(U,SAVE,sizeof(su2)*NLINK);

        /* gradient flow, every FLOWEVERY-th config */
        if(FLOWEVERY>0 && (m%FLOWEVERY)==0) run_flow(E);
        else for(int k=0;k<NFT;k++) E[k]=-1.0;
        memcpy(U,SAVE,sizeof(su2)*NLINK);

        fwrite(&plq,sizeof(double),1,f);
        fwrite(&PLAQS_G,sizeof(double),1,f);
        fwrite(&PLAQT_G,sizeof(double),1,f);
        fwrite(ops,sizeof(double),(size_t)LT*NOPS,f);
        fwrite(W,sizeof(double),(size_t)NW*NW*NLS,f);
        fwrite(WA,sizeof(double),(size_t)6*NW*NW,f);
        fwrite(PM,sizeof(double),4,f);
        for(int k=0;k<4;k++) fwrite(PC[k],sizeof(double),(size_t)RMAX,f);
        fwrite(E,sizeof(double),NFT,f);

        if((m+1)%500==0){
            double el=omp_get_wtime()-t1;
            fprintf(stderr,"  %5d/%d  plaq=%.5f  %.0f s  (%.3f s/cfg)\n",
                    m+1,ncfg,plq_acc/(m+1),el,el/(m+1));
        }
    }
    fclose(f);
    free(ops);
    printf("beta=%.3f betat=%.3f Ls=%d Lt=%d ncfg=%d NOPS=%d plaq=%.6f ps=%.6f pt=%.6f therm=%.1fs total=%.1fs shapes=2\n",
           BETA,BETAT,LS,LT,ncfg,NOPS,plq_acc/ncfg,PLAQS_G,PLAQT_G,t1-t0,omp_get_wtime()-t0);
    return 0;
}
