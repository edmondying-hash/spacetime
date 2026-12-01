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
 *   NLEV APE smearing levels x 3 loop shapes (1x1, 1x2, 2x2) in the three
 *   spatial planes, summed over each time slice -> NOPS = 3*NLEV correlators
 *   for a GEVP.
 *
 * OUTPUT (binary, read by gevp.py)
 *   int32  hdr[6] = MAGIC, ncfg, NT, NOPS, LS, LT
 *   double beta
 *   ncfg records: double plaq, double op[NT][NOPS], double W[4][4]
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

#define MAGIC 0x53553231

typedef struct { double ar, ai, br, bi, cr, ci, dr, di; } su2;

static int LN[4], LS, LT, VOLS, VOL, NLINK;
static int NOPS, NLEV, NSMEAR, NOVER, LOOPLV;
static double BETA;
static const double ALPHA = 0.5;
static int *NBR, *PAR[2], NPAR[2];
static su2 *U, *SB, *SAVE;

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

static void heatbath_link(int s,int mu)
{
    su2 K = staple(s,mu);
    double k0=K.ar, k1=K.bi, k2=K.br, k3=K.ai;   /* K = k0 I + i k.sigma */
    double d2 = k0*k0 + k1*k1 + k2*k2 + k3*k3;
    if (d2 < 1e-30) return;
    double sq=sqrt(d2), kap=BETA*sq, inv=1.0/sq;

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
    su2 Kd = dag(staple(s,mu));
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
static double measure_plaquette(void)
{
    double sum=0.0;
    #pragma omp parallel for schedule(static) reduction(+:sum)
    for (int s=0;s<VOL;s++)
        for (int mu=0;mu<3;mu++)
            for (int nu=mu+1;nu<4;nu++)
                sum += plaquette_at(s,mu,nu);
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
                loc[t*3+1] += rect_at(s,mu,nu,1,2)+rect_at(s,mu,nu,2,1);
                loc[t*3+2] += rect_at(s,mu,nu,2,2);
            }
        }
        #pragma omp critical
        for(int t=0;t<LT;t++) for(int sh=0;sh<3;sh++)
            ops[t*NOPS+lv*3+sh] += loc[t*3+sh];
        free(loc);
    }
    for(int t=0;t<LT;t++){
        ops[t*NOPS+lv*3+0]/=3.0*VOLS;
        ops[t*NOPS+lv*3+1]/=6.0*VOLS;
        ops[t*NOPS+lv*3+2]/=3.0*VOLS;
    }
}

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

static double total_action(void)
{
    double sum=0.0;
    for (int s=0;s<VOL;s++)
        for (int mu=0;mu<3;mu++)
            for (int nu=mu+1;nu<4;nu++)
                sum += 1.0 - plaquette_at(s,mu,nu);
    return BETA*sum;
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
    NLEV=1; NOPS=3; NSMEAR=1; NOVER=0; LOOPLV=0; BETA=2.4;
    setup_lattice();
    U   =(su2*)malloc(sizeof(su2)*NLINK);
    SB  =(su2*)malloc(sizeof(su2)*NLINK);
    SAVE=(su2*)malloc(sizeof(su2)*NLINK);
    seed_rng(12345);
    hot_start();

    /* 1. staple gives the right dS vs brute force */
    for (int trial=0;trial<20;trial++){
        int s=(int)(rnd()*VOL), mu=(int)(rnd()*4);
        su2 K=staple(s,mu), P=mul(U[lnk(s,mu)],K);
        double Qold=0.5*(P.ar+P.dr), S0=total_action();
        su2 R;
        double r1=0.3,r2=-0.2,r3=0.15, nrm=1.0/sqrt(1+r1*r1+r2*r2+r3*r3);
        R.ar=nrm; R.ai=r3*nrm; R.br=r2*nrm; R.bi=r1*nrm;
        R.cr=-r2*nrm; R.ci=r1*nrm; R.dr=nrm; R.di=-r3*nrm;
        su2 uo=U[lnk(s,mu)];
        U[lnk(s,mu)]=mul(R,uo);
        double S1=total_action();
        su2 P2=mul(U[lnk(s,mu)],staple(s,mu));
        double Qnew=0.5*(P2.ar+P2.dr), pred=-BETA*(Qnew-Qold);
        double rel=fabs((S1-S0)-pred)/(fabs(S1-S0)+1e-12);
        if(rel>1e-9) bad++;
        U[lnk(s,mu)]=uo;
    }
    printf("staple / dS          : %2d/20 wrong   %s\n",bad,bad?"FAIL":"PASS");

    /* 2. overrelaxation preserves 0.5 Tr(UK) exactly */
    int bado=0;
    for (int trial=0;trial<500;trial++){
        int s=(int)(rnd()*VOL), mu=(int)(rnd()*4);
        su2 K=staple(s,mu), P=mul(U[lnk(s,mu)],K); double a0=0.5*(P.ar+P.dr);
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
        BETA=2.4; cold_start();
        for(int i=0;i<600;i++) sweep();
        double p=measure_plaquette();
        int ok=fabs(p-0.629)<0.02;
        printf("plaquette b=2.4 6^3x8: %.4f (expect ~0.629)  %s\n",p,ok?"PASS":"FAIL");
        bad|=!ok;
    }
    /* 5. single-link conditional distribution, checked against exact integral */
    {
        int s=(int)(rnd()*VOL), mu=(int)(rnd()*4);
        su2 K=staple(s,mu);
        double k0=K.ar,k1=K.bi,k2=K.br,k3=K.ai;
        double d2=k0*k0+k1*k1+k2*k2+k3*k3, sq=sqrt(d2), kap=BETA*sq;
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

    printf("SELFTEST %s\n", bad?"FAIL":"PASS");
    return bad?1:0;
}

/* ------------------------------------------------------------------ */
int main(int argc,char**argv)
{
    int Ls=12, Lt=16, therm=500, ncfg=1000, nskip=10, nlev=5, nsmear=8, nover=3, lvloop=2;
    double beta=2.4;
    uint64_t seed=20241111ULL;
    char out[256]="spec.bin";

    if (argc>1 && !strcmp(argv[1],"-selftest")) return selftest();

    for (int i=1;i<argc;i++){
        if(!strcmp(argv[i],"-Ls")) Ls=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-Lt")) Lt=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-beta")) beta=atof(argv[++i]);
        else if(!strcmp(argv[i],"-therm")) therm=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-ncfg")) ncfg=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nskip")) nskip=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nlev")) nlev=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nsmear")) nsmear=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-nover")) nover=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-lvloop")) lvloop=atoi(argv[++i]);
        else if(!strcmp(argv[i],"-seed")) seed=strtoull(argv[++i],0,10);
        else if(!strcmp(argv[i],"-out")) snprintf(out,sizeof(out),"%s",argv[++i]);
        else { fprintf(stderr,"unknown arg %s\n",argv[i]); return 1; }
    }

    LS=Ls; LT=Lt; LN[0]=LN[1]=LN[2]=LS; LN[3]=LT;
    BETA=beta; NLEV=nlev; NSMEAR=nsmear; NOVER=nover;
    NOPS=3*NLEV; LOOPLV=lvloop; if(LOOPLV>=NLEV) LOOPLV=NLEV-1;

    setup_lattice();
    U   =(su2*)malloc(sizeof(su2)*NLINK);
    SB  =(su2*)malloc(sizeof(su2)*NLINK);
    SAVE=(su2*)malloc(sizeof(su2)*NLINK);
    seed_rng(seed);
    cold_start();

    double t0=omp_get_wtime();
    for(int i=0;i<therm;i++) sweep();
    double t1=omp_get_wtime();

    FILE *f=fopen(out,"wb");
    if(!f){ fprintf(stderr,"cannot open %s\n",out); return 1; }
    int32_t hdr[6]={MAGIC,ncfg,LT,NOPS,LS,LT};
    fwrite(hdr,sizeof(int32_t),6,f);
    fwrite(&BETA,sizeof(double),1,f);

    double *ops=(double*)malloc(sizeof(double)*(size_t)LT*NOPS);
    double W[4][4];
    double plq_acc=0.0;

    for (int m=0;m<ncfg;m++){
        for(int k=0;k<nskip;k++) sweep();
        double plq=measure_plaquette();
        plq_acc+=plq;

        memcpy(SAVE,U,sizeof(su2)*NLINK);
        memset(ops,0,sizeof(double)*(size_t)LT*NOPS);
        memset(W,0,sizeof(W));
        for (int lv=0; lv<NLEV; lv++){
            measure_ops_level(ops,lv);
            if(lv==LOOPLV) measure_loops(W);
            if(lv<NLEV-1) for(int k=0;k<NSMEAR;k++) ape_smear();
        }
        memcpy(U,SAVE,sizeof(su2)*NLINK);

        fwrite(&plq,sizeof(double),1,f);
        fwrite(ops,sizeof(double),(size_t)LT*NOPS,f);
        fwrite(W,sizeof(double),16,f);

        if((m+1)%500==0){
            double el=omp_get_wtime()-t1;
            fprintf(stderr,"  %5d/%d  plaq=%.5f  %.0f s  (%.3f s/cfg)\n",
                    m+1,ncfg,plq_acc/(m+1),el,el/(m+1));
        }
    }
    fclose(f);
    free(ops);
    printf("beta=%.3f Ls=%d Lt=%d ncfg=%d NOPS=%d plaq=%.6f therm=%.1fs total=%.1fs\n",
           BETA,LS,LT,ncfg,NOPS,plq_acc/ncfg,t1-t0,omp_get_wtime()-t0);
    return 0;
}
