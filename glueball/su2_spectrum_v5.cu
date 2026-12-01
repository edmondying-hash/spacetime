/* su2_spectrum_v5.cu -- CUDA port of su2_spectrum_v5.c (3D-smeared SU(2) glueball + potential).
 *
 * Uses quaternion SU(2) representation U = a0*I + i*(a1*s1 + a2*s2 + a3*s3) in
 * SoA-by-direction layout U[mu * VOL + s], stateless Philox-4x32-10 PRNG,
 * checkerboard heatbath + overrelaxation, strictly 3D spatial APE smearing,
 * 2D-grid time-slice operator reductions, and O(NW) line-marching Wilson loops.
 *
 * Produces bit-compatible MAGIC3 binary files readable by volume_ladder.py and
 * analyze_3d_ladder.py, with identical CLI flags to su2_spectrum_v5.c.
 *
 * BUILD (FP64, default):
 *   nvcc -O3 -arch=sm_121 --use_fast_math=false su2_spectrum_v5.cu -o su2_v5_cuda
 * BUILD (FP32 links + FP64 reductions):
 *   nvcc -O3 -arch=sm_121 -DUSE_FP32 su2_spectrum_v5.cu -o su2_v5_cuda_f32
 * TEST:
 *   ./su2_v5_cuda -selftest
 */

#include <cuda_runtime.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MAGIC3 0x53553233   /* v3: W[NLS][NW][NW]     */
#define NW     16           /* largest Wilson loop    */
#define NFT    8            /* flow times recorded    */
#define NLSMAX 4            /* loop-smearing levels   */

#ifdef USE_FP32
typedef float real;
struct alignas(16) q4 { float x, y, z, w; };
#define R_SQRT(x)  sqrtf(x)
#define R_RSQRT(x) rsqrtf(x)
#define R_FABS(x)  fabsf(x)
#define R_SIN(x)   sinf(x)
#define R_COS(x)   cosf(x)
#define R_EPS_NORM 1e-20f
#define R_EPS_EXP  1e-7f
#else
typedef double real;
struct alignas(16) q4 { double x, y, z, w; };
#define R_SQRT(x)  sqrt(x)
#define R_RSQRT(x) rsqrt(x)
#define R_FABS(x)  fabs(x)
#define R_SIN(x)   sin(x)
#define R_COS(x)   cos(x)
#define R_EPS_NORM 1e-30
#define R_EPS_EXP  1e-14
#endif

#define CUDA_CHECK(call) do {                                             \
    cudaError_t err__ = (call);                                           \
    if (err__ != cudaSuccess) {                                           \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__,     \
                cudaGetErrorString(err__));                               \
        exit(1);                                                          \
    }                                                                     \
} while (0)

static double wall_time(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ------------------------------------------------------------------ */
/* Quaternion SU(2) algebra: q = (x, y, z, w) = (a0, a1, a2, a3)      */
/*   U = a0*I + i*(a1*sigma_1 + a2*sigma_2 + a3*sigma_3)              */
/* Note: (i*sigma_j)(i*sigma_k) = -delta_jk*I - i*eps_jkl*sigma_l     */
/* ------------------------------------------------------------------ */
__host__ __device__ static __forceinline__ q4 qmake(real a0, real a1, real a2, real a3)
{
    q4 q; q.x = a0; q.y = a1; q.z = a2; q.w = a3; return q;
}
__host__ __device__ static __forceinline__ q4 qzero(void) { return qmake(0, 0, 0, 0); }
__host__ __device__ static __forceinline__ q4 qunit(void) { return qmake(1, 0, 0, 0); }
__host__ __device__ static __forceinline__ q4 qdag(q4 a)  { return qmake(a.x, -a.y, -a.z, -a.w); }

__host__ __device__ static __forceinline__ q4 qadd(q4 a, q4 b)
{
    return qmake(a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w);
}

__host__ __device__ static __forceinline__ q4 qmul(q4 a, q4 b)
{
    return qmake(
        a.x*b.x - a.y*b.y - a.z*b.z - a.w*b.w,
        a.x*b.y + a.y*b.x - a.z*b.w + a.w*b.z,
        a.x*b.z + a.z*b.x - a.w*b.y + a.y*b.w,
        a.x*b.w + a.w*b.x - a.y*b.z + a.z*b.y
    );
}

__host__ __device__ static __forceinline__ q4 qproject(q4 a)
{
    real n2 = a.x*a.x + a.y*a.y + a.z*a.z + a.w*a.w;
    if (n2 < R_EPS_NORM) return qunit();
    real s = (real)1.0 / R_SQRT(n2);
    return qmake(a.x*s, a.y*s, a.z*s, a.w*s);
}

__host__ __device__ static __forceinline__ double qht(q4 a) { return (double)a.x; }

__host__ __device__ static __forceinline__ q4 qexpZ(q4 z, real c)
{
    /* z = (0, n1, n2, n3) */
    real sn = R_SQRT(z.y*z.y + z.z*z.z + z.w*z.w);
    if (sn < R_EPS_EXP) return qunit();
    real th = c * sn;
    real s = R_SIN(th) / sn;
    real co = R_COS(th);
    return qmake(co, s*z.y, s*z.z, s*z.w);
}

/* ------------------------------------------------------------------ */
/* Stateless Philox-4x32-10 PRNG (Salmon et al. SC11)                 */
/* ------------------------------------------------------------------ */
struct Philox {
    uint32_t c0, c1, c2, c3;
    uint32_t k0, k1;
    uint32_t buf[4];
    int idx;
};

__host__ __device__ static __forceinline__ void philox_bump(Philox &p)
{
    uint32_t x0 = p.c0, x1 = p.c1, x2 = p.c2, x3 = p.c3;
    uint32_t k0 = p.k0, k1 = p.k1;
    const uint32_t M0 = 0xD2511F53u;
    const uint32_t M1 = 0xCD9E8D57u;
    const uint32_t W0 = 0x9E3779B9u;
    const uint32_t W1 = 0xBB67AE85u;
    #pragma unroll
    for (int r = 0; r < 10; r++) {
        uint64_t p0 = (uint64_t)M0 * (uint64_t)x0;
        uint64_t p1 = (uint64_t)M1 * (uint64_t)x2;
        uint32_t hi0 = (uint32_t)(p0 >> 32), lo0 = (uint32_t)p0;
        uint32_t hi1 = (uint32_t)(p1 >> 32), lo1 = (uint32_t)p1;
        x0 = hi1 ^ x1 ^ k0;
        x1 = lo1;
        x2 = hi0 ^ x3 ^ k1;
        x3 = lo0;
        k0 += W0;
        k1 += W1;
    }
    p.buf[0] = x0; p.buf[1] = x1; p.buf[2] = x2; p.buf[3] = x3;
    p.c0++;
    p.idx = 0;
}

__host__ __device__ static __forceinline__ void philox_init(
    Philox &p, uint64_t seed, uint32_t s1, uint32_t s2, uint32_t s3)
{
    p.c0 = 0; p.c1 = s1; p.c2 = s2; p.c3 = s3;
    p.k0 = (uint32_t)(seed & 0xFFFFFFFFULL);
    p.k1 = (uint32_t)(seed >> 32);
    p.idx = 4;
}

/* Uniform double in (0, 1) with full 53-bit precision, never returning 0.0 */
__host__ __device__ static __forceinline__ double philox_rnd(Philox &p)
{
    if (p.idx >= 4) philox_bump(p);
    uint32_t a = p.buf[p.idx++];
    uint32_t b = p.buf[p.idx++];
    uint64_t u53 = (((uint64_t)a << 21) ^ (uint64_t)(b >> 11)) & ((1ULL << 53) - 1ULL);
    return ((double)u53 + 0.5) * 0x1.0p-53;
}

/* Exact Kennedy-Pendleton / Gamma(3/2) rejection sampler on S^3 */
__host__ __device__ static __forceinline__ double hb_sample_dev(double kappa, Philox &rng)
{
    if (kappa < 2.0) {
        double env = exp(kappa > 0.0 ? kappa : 0.0);
        for (;;) {
            double x = 2.0 * philox_rnd(rng) - 1.0;
            if (philox_rnd(rng) * env < sqrt(fmax(0.0, 1.0 - x*x)) * exp(kappa * x))
                return x;
        }
    }
    for (;;) {
        double u1 = philox_rnd(rng);
        double u2 = philox_rnd(rng);
        double u3 = philox_rnd(rng);
        double z  = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        double y  = -log(u3) + 0.5 * z * z;
        double x  = 1.0 - y / kappa;
        if (x < -1.0) continue;
        if (philox_rnd(rng) < sqrt(0.5 * (1.0 + x))) return x;
    }
}

/* ------------------------------------------------------------------ */
/* Geometry helpers (no NBR table needed)                             */
/* ------------------------------------------------------------------ */
struct Lat {
    int LS, LT, VOLS, VOL;
};

__host__ __device__ static __forceinline__ int lat_site(const Lat &L, int x, int y, int z, int t)
{
    return x + L.LS * (y + L.LS * (z + L.LS * t));
}

__host__ __device__ static __forceinline__ void lat_coords(
    const Lat &L, int s, int &x, int &y, int &z, int &t)
{
    int tmp = s;
    x = tmp % L.LS; tmp /= L.LS;
    y = tmp % L.LS; tmp /= L.LS;
    z = tmp % L.LS;
    t = tmp / L.LS;
}

__host__ __device__ static __forceinline__ int lat_step(
    const Lat &L, int x, int y, int z, int t, int mu, int dir)
{
    if (mu == 0) {
        x += dir; if (x >= L.LS) x -= L.LS; else if (x < 0) x += L.LS;
    } else if (mu == 1) {
        y += dir; if (y >= L.LS) y -= L.LS; else if (y < 0) y += L.LS;
    } else if (mu == 2) {
        z += dir; if (z >= L.LS) z -= L.LS; else if (z < 0) z += L.LS;
    } else {
        t += dir; if (t >= L.LT) t -= L.LT; else if (t < 0) t += L.LT;
    }
    return lat_site(L, x, y, z, t);
}

__device__ static __forceinline__ q4 ldg_q4(const q4 *p)
{
#ifdef USE_FP32
    float4 v = __ldg(reinterpret_cast<const float4 *>(p));
    return qmake(v.x, v.y, v.z, v.w);
#else
    const double2 *p2 = reinterpret_cast<const double2 *>(p);
    double2 lo = __ldg(p2);
    double2 hi = __ldg(p2 + 1);
    return qmake(lo.x, lo.y, hi.x, hi.y);
#endif
}

__device__ static __forceinline__ q4 load_link(const q4 * __restrict__ U, int VOL, int s, int mu)
{
    return ldg_q4(&U[(size_t)mu * VOL + s]);
}

/* 4D staple sum for link (s, mu) */
__device__ static __forceinline__ q4 dev_staple4(
    const q4 * __restrict__ U, const Lat &L, int s, int x, int y, int z, int t, int mu)
{
    q4 K = qzero();
    int s_pmu = lat_step(L, x, y, z, t, mu, +1);
    #pragma unroll
    for (int nu = 0; nu < 4; nu++) {
        if (nu == mu) continue;
        int s_pnu = lat_step(L, x, y, z, t, nu, +1);
        q4 A = qmul(qmul(load_link(U, L.VOL, s_pmu, nu),
                         qdag(load_link(U, L.VOL, s_pnu, mu))),
                    qdag(load_link(U, L.VOL, s, nu)));

        int cm = lat_step(L, x, y, z, t, nu, -1);
        int cx, cy, cz, ct;
        lat_coords(L, cm, cx, cy, cz, ct);
        int cm_pmu = lat_step(L, cx, cy, cz, ct, mu, +1);
        q4 B = qmul(qmul(qdag(load_link(U, L.VOL, cm_pmu, nu)),
                         qdag(load_link(U, L.VOL, cm, mu))),
                    load_link(U, L.VOL, cm, nu));
        K = qadd(K, qadd(A, B));
    }
    return K;
}

/* Strictly 3D spatial staple sum (nu in {0,1,2}, nu != mu) */
__device__ static __forceinline__ q4 dev_staple3(
    const q4 * __restrict__ U, const Lat &L, int s, int x, int y, int z, int t, int mu)
{
    q4 K = qzero();
    int s_pmu = lat_step(L, x, y, z, t, mu, +1);
    #pragma unroll
    for (int nu = 0; nu < 3; nu++) {
        if (nu == mu) continue;
        int s_pnu = lat_step(L, x, y, z, t, nu, +1);
        q4 A = qmul(qmul(load_link(U, L.VOL, s_pmu, nu),
                         qdag(load_link(U, L.VOL, s_pnu, mu))),
                    qdag(load_link(U, L.VOL, s, nu)));

        int cm = lat_step(L, x, y, z, t, nu, -1);
        int cx, cy, cz, ct;
        lat_coords(L, cm, cx, cy, cz, ct);
        int cm_pmu = lat_step(L, cx, cy, cz, ct, mu, +1);
        q4 B = qmul(qmul(qdag(load_link(U, L.VOL, cm_pmu, nu)),
                         qdag(load_link(U, L.VOL, cm, mu))),
                    load_link(U, L.VOL, cm, nu));
        K = qadd(K, qadd(A, B));
    }
    return K;
}

/* ------------------------------------------------------------------ */
/* Device kernels                                                     */
/* ------------------------------------------------------------------ */
__global__ void cold_start_kernel(q4 *U, int NLINK)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < NLINK) U[i] = qunit();
}

__global__ void hot_start_kernel(q4 *U, int NLINK, uint64_t seed)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= NLINK) return;
    Philox rng;
    philox_init(rng, seed, (uint32_t)i, 0xA5A5A5A5u, 0x12345678u);
    double p0, p1, p2, p3, m;
    do {
        p0 = philox_rnd(rng)*2.0 - 1.0;
        p1 = philox_rnd(rng)*2.0 - 1.0;
        p2 = philox_rnd(rng)*2.0 - 1.0;
        p3 = philox_rnd(rng)*2.0 - 1.0;
        m = sqrt(p0*p0 + p1*p1 + p2*p2 + p3*p3);
    } while (m < 1e-6 || m > 1.0);
    double inv = 1.0 / m;
    U[i] = qmake((real)(p0*inv), (real)(p1*inv), (real)(p2*inv), (real)(p3*inv));
}

__global__ void heatbath_kernel(
    q4 *U, Lat L, int mu, int parity, double beta,
    uint64_t seed, uint32_t sweep_id, int slabL)
{
    int half = L.VOL >> 1;
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= half) return;

    int half_x = L.LS >> 1;
    int tmp = idx;
    int x2 = tmp % half_x; tmp /= half_x;
    int y  = tmp % L.LS;   tmp /= L.LS;
    int z  = tmp % L.LS;
    int t  = tmp / L.LS;
    if (slabL > 0 && (t % slabL) == 0) return;

    int x = 2 * x2 + ((y + z + t + parity) & 1);
    int s = lat_site(L, x, y, z, t);

    q4 K = dev_staple4(U, L, s, x, y, z, t, mu);
    double k0 = K.x, k1 = K.y, k2 = K.z, k3 = K.w;
    double d2 = k0*k0 + k1*k1 + k2*k2 + k3*k3;
    if (d2 < 1e-30) return;
    double sq = sqrt(d2);
    double inv = 1.0 / sq;
    double kap = beta * sq;

    Philox rng;
    philox_init(rng, seed, (uint32_t)s, sweep_id, (uint32_t)((mu << 1) | parity));

    double v0 = hb_sample_dev(kap, rng);
    double rr = sqrt(fabs(1.0 - v0*v0));
    double ct = 2.0 * philox_rnd(rng) - 1.0;
    double st = sqrt(fabs(1.0 - ct*ct));
    double ph = 2.0 * M_PI * philox_rnd(rng);
    double v1 = rr * st * cos(ph);
    double v2 = rr * st * sin(ph);
    double v3 = rr * ct;

    q4 Wd = qmake((real)(k0*inv), (real)(-k1*inv), (real)(-k2*inv), (real)(-k3*inv));
    q4 V  = qmake((real)v0, (real)v1, (real)v2, (real)v3);
    U[(size_t)mu * L.VOL + s] = qproject(qmul(Wd, V));
}

__global__ void overrelax_kernel(
    q4 *U, Lat L, int mu, int parity, int slabL)
{
    int half = L.VOL >> 1;
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= half) return;

    int half_x = L.LS >> 1;
    int tmp = idx;
    int x2 = tmp % half_x; tmp /= half_x;
    int y  = tmp % L.LS;   tmp /= L.LS;
    int z  = tmp % L.LS;
    int t  = tmp / L.LS;
    if (slabL > 0 && (t % slabL) == 0) return;

    int x = 2 * x2 + ((y + z + t + parity) & 1);
    int s = lat_site(L, x, y, z, t);

    q4 K = dev_staple4(U, L, s, x, y, z, t, mu);
    q4 Kd = qdag(K);
    q4 u = U[(size_t)mu * L.VOL + s];
    U[(size_t)mu * L.VOL + s] = qproject(qmul(qmul(Kd, qdag(u)), Kd));
}

__global__ void ape_smear_kernel(const q4 * __restrict__ U, q4 * __restrict__ SB, Lat L, real alpha)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= L.VOL) return;

    int x, y, z, t;
    lat_coords(L, s, x, y, z, t);

    const real b = (real)1.0 - alpha;
    const real a = alpha * (real)0.25;
    #pragma unroll
    for (int mu = 0; mu < 3; mu++) {
        q4 Kd = qdag(dev_staple3(U, L, s, x, y, z, t, mu));
        q4 u = load_link(U, L.VOL, s, mu);
        q4 w = qmake(b*u.x + a*Kd.x, b*u.y + a*Kd.y, b*u.z + a*Kd.z, b*u.w + a*Kd.w);
        SB[(size_t)mu * L.VOL + s] = qproject(w);
    }
    SB[(size_t)3 * L.VOL + s] = load_link(U, L.VOL, s, 3);
}

/* Warp & block reduction helper for double */
__device__ static __forceinline__ double warp_reduce_sum(double val)
{
    for (int off = 16; off > 0; off >>= 1)
        val += __shfl_down_sync(0xFFFFFFFFu, val, off);
    return val;
}

__device__ static __forceinline__ double block_reduce_sum(double val, double *smem)
{
    int lane = threadIdx.x & 31;
    int wid  = threadIdx.x >> 5;
    val = warp_reduce_sum(val);
    if (lane == 0) smem[wid] = val;
    __syncthreads();
    int nwarps = (blockDim.x + 31) >> 5;
    val = (threadIdx.x < nwarps) ? smem[threadIdx.x] : 0.0;
    if (wid == 0) val = warp_reduce_sum(val);
    return val;
}

__global__ void plaquette_kernel(const q4 * __restrict__ U, Lat L, double *out_sum)
{
    __shared__ double smem[32];
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    double acc = 0.0;
    if (s < L.VOL) {
        int x, y, z, t;
        lat_coords(L, s, x, y, z, t);
        #pragma unroll
        for (int mu = 0; mu < 3; mu++) {
            int s_pmu = lat_step(L, x, y, z, t, mu, +1);
            q4 umu = load_link(U, L.VOL, s, mu);
            #pragma unroll
            for (int nu = 1; nu < 4; nu++) {
                if (nu <= mu) continue;
                int s_pnu = lat_step(L, x, y, z, t, nu, +1);
                q4 P = qmul(qmul(umu, load_link(U, L.VOL, s_pmu, nu)),
                            qmul(qdag(load_link(U, L.VOL, s_pnu, mu)),
                                 qdag(load_link(U, L.VOL, s, nu))));
                acc += qht(P);
            }
        }
    }
    double bsum = block_reduce_sum(acc, smem);
    if (threadIdx.x == 0) atomicAdd(out_sum, bsum);
}

__device__ static __forceinline__ double dev_rect_at(
    const q4 * __restrict__ U, const Lat &L, int x0, int y0, int z0, int t0,
    int mu, int nu, int lm, int nn)
{
    q4 A = qunit();
    int c[4] = {x0, y0, z0, t0};
    int lim[4] = {L.LS, L.LS, L.LS, L.LT};
    for (int i = 0; i < lm; i++) {
        int s = lat_site(L, c[0], c[1], c[2], c[3]);
        A = qmul(A, load_link(U, L.VOL, s, mu));
        c[mu]++; if (c[mu] == lim[mu]) c[mu] = 0;
    }
    for (int i = 0; i < nn; i++) {
        int s = lat_site(L, c[0], c[1], c[2], c[3]);
        A = qmul(A, load_link(U, L.VOL, s, nu));
        c[nu]++; if (c[nu] == lim[nu]) c[nu] = 0;
    }
    for (int i = 0; i < lm; i++) {
        c[mu]--; if (c[mu] < 0) c[mu] = lim[mu] - 1;
        int s = lat_site(L, c[0], c[1], c[2], c[3]);
        A = qmul(A, qdag(load_link(U, L.VOL, s, mu)));
    }
    for (int i = 0; i < nn; i++) {
        c[nu]--; if (c[nu] < 0) c[nu] = lim[nu] - 1;
        int s = lat_site(L, c[0], c[1], c[2], c[3]);
        A = qmul(A, qdag(load_link(U, L.VOL, s, nu)));
    }
    return qht(A);
}

/* 2D grid: blockIdx.y = time slice t, blockIdx.x covers s3 in [0, VOLS) */
__global__ void measure_ops_kernel(
    const q4 * __restrict__ U, Lat L, int lv, int NOPS, double *d_ops)
{
    __shared__ double smem[32];
    int t  = blockIdx.y;
    int s3 = blockIdx.x * blockDim.x + threadIdx.x;
    double a0 = 0.0, a1 = 0.0, a2 = 0.0;
    if (s3 < L.VOLS) {
        int tmp = s3;
        int x = tmp % L.LS; tmp /= L.LS;
        int y = tmp % L.LS;
        int z = tmp / L.LS;
        const int PL[3][2] = {{0, 1}, {0, 2}, {1, 2}};
        #pragma unroll
        for (int p = 0; p < 3; p++) {
            int mu = PL[p][0], nu = PL[p][1];
            a0 += dev_rect_at(U, L, x, y, z, t, mu, nu, 1, 1);
            a1 += dev_rect_at(U, L, x, y, z, t, mu, nu, 2, 2);
            a2 += dev_rect_at(U, L, x, y, z, t, mu, nu, 4, 4);
        }
    }
    double s0 = block_reduce_sum(a0, smem);
    __syncthreads();
    double s1 = block_reduce_sum(a1, smem);
    __syncthreads();
    double s2 = block_reduce_sum(a2, smem);
    if (threadIdx.x == 0) {
        int base = t * NOPS + lv * 3;
        atomicAdd(&d_ops[base + 0], s0);
        atomicAdd(&d_ops[base + 1], s1);
        atomicAdd(&d_ops[base + 2], s2);
    }
}

/* Wilson loop helpers: step temporal line length t once across all mu=0,1,2 */
__global__ void init_tline_kernel(q4 *Tcur, int VOL)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s < VOL) Tcur[s] = qunit();
}

__global__ void step_tline_kernel(
    const q4 * __restrict__ U, q4 * __restrict__ Tcur, Lat L, int t_prev)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= L.VOL) return;
    int t0 = s / L.VOLS;
    int s3 = s - t0 * L.VOLS;
    int tq = (t0 + t_prev) % L.LT;
    int q = tq * L.VOLS + s3;
    Tcur[s] = qmul(Tcur[s], load_link(U, L.VOL, q, 3));
}

/* Given Tcur[s] = temporal line of length t along mu=3 starting at s,
 * accumulate all W(r, t) for r=1..NW (summed over mu=0,1,2) into d_W[(r-1)*NW + (t-1)]. */
__global__ void accum_wloop_t_kernel(
    const q4 * __restrict__ U, const q4 * __restrict__ Tcur, Lat L, int tlen, double *d_W)
{
    __shared__ double smem[NW * 32];
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    int lane = threadIdx.x & 31;
    int wid  = threadIdx.x >> 5;
    int nwarps = (blockDim.x + 31) >> 5;

    double loc[NW];
    #pragma unroll
    for (int k = 0; k < NW; k++) loc[k] = 0.0;

    if (s < L.VOL) {
        int x, y, z, t;
        lat_coords(L, s, x, y, z, t);
        int t_hi = (t + tlen) % L.LT;
        int s_hi = lat_site(L, x, y, z, t_hi);
        q4 Bd = qdag(ldg_q4(&Tcur[s]));

        #pragma unroll
        for (int mu = 0; mu < 3; mu++) {
            q4 A  = qunit();
            q4 At = qunit();
            int c[3] = {x, y, z};
            int stride = (mu == 0) ? 1 : (mu == 1 ? L.LS : L.LS * L.LS);
            int wrap   = stride * (L.LS - 1);
            int qr = s, qrt = s_hi;
            #pragma unroll
            for (int rr = 0; rr < NW; rr++) {
                A  = qmul(A,  load_link(U, L.VOL, qr,  mu));
                At = qmul(At, load_link(U, L.VOL, qrt, mu));
                c[mu]++;
                if (c[mu] == L.LS) {
                    c[mu] = 0;
                    qr  -= wrap;
                    qrt -= wrap;
                } else {
                    qr  += stride;
                    qrt += stride;
                }
                q4 Bp = ldg_q4(&Tcur[qr]);
                q4 P  = qmul(qmul(A, Bp), qmul(qdag(At), Bd));
                loc[rr] += qht(P);
            }
        }
    }

    #pragma unroll
    for (int rr = 0; rr < NW; rr++) {
        double v = warp_reduce_sum(loc[rr]);
        if (lane == 0) smem[rr * 32 + wid] = v;
    }
    __syncthreads();

    if (wid == 0) {
        #pragma unroll
        for (int rr = 0; rr < NW; rr++) {
            double v = (lane < nwarps) ? smem[rr * 32 + lane] : 0.0;
            v = warp_reduce_sum(v);
            if (lane == 0) atomicAdd(&d_W[rr * NW + (tlen - 1)], v);
        }
    }
}

/* Gradient flow kernels */
__global__ void flow_force_kernel(const q4 * __restrict__ V, q4 * __restrict__ Z, Lat L)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= L.VOL) return;
    int x, y, z, t;
    lat_coords(L, s, x, y, z, t);
    #pragma unroll
    for (int mu = 0; mu < 4; mu++) {
        q4 K = dev_staple4(V, L, s, x, y, z, t, mu);
        q4 u = load_link(V, L.VOL, s, mu);
        q4 A = qmul(u, K);
        /* Z = 0.5*(A^dag - A) = (0, -A.y, -A.z, -A.w) */
        Z[(size_t)mu * L.VOL + s] = qmake(0, -A.y, -A.z, -A.w);
    }
}

__global__ void flow_stage_kernel(q4 * __restrict__ V, const q4 * __restrict__ Z, int NLINK, real c)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < NLINK) V[i] = qproject(qmul(qexpZ(Z[i], c), V[i]));
}

/* ------------------------------------------------------------------ */
/* Host driver state                                                  */
/* ------------------------------------------------------------------ */
static Lat LAT;
static int NLINK, NOPS, NLEV, NSMEAR, NOVER, LOOPLV;
static int LOOPSMEAR = 15, FLOWEVERY = 20, FLOWNSTEP;
static int NLS = 1, LSMEAR[NLSMAX];
static int SLABL = 4, SLABSW = 1;
static double BETA, FLOW_EPS = 0.05, FLOW_TMAX = 3.0;
static double ALPHA = 0.5;
static double FTIME[NFT];
static uint64_t G_SEED = 20241111ULL;
static uint32_t G_SWEEP_CTR = 1;

static q4 *d_U = NULL, *d_SB = NULL, *d_SAVE = NULL, *d_Scur = NULL;
static q4 *d_FLW = NULL, *d_FZ = NULL;
static double *d_scalar = NULL, *d_ops = NULL, *d_W = NULL;

static void alloc_gpu(int Ls, int Lt, int nops, int need_flow)
{
    if (Ls & 1) {
        fprintf(stderr, "ERROR: CUDA checkerboard requires even Ls (got %d)\n", Ls);
        exit(1);
    }
    LAT.LS = Ls; LAT.LT = Lt; LAT.VOLS = Ls * Ls * Ls; LAT.VOL = LAT.VOLS * Lt;
    NLINK = LAT.VOL * 4;

    if (d_U)      cudaFree(d_U);
    if (d_SB)     cudaFree(d_SB);
    if (d_SAVE)   cudaFree(d_SAVE);
    if (d_Scur)   cudaFree(d_Scur);
    if (d_FLW)    cudaFree(d_FLW);
    if (d_FZ)     cudaFree(d_FZ);
    if (d_scalar) cudaFree(d_scalar);
    if (d_ops)    cudaFree(d_ops);
    if (d_W)      cudaFree(d_W);
    d_FLW = d_FZ = NULL;

    CUDA_CHECK(cudaMalloc(&d_U,      sizeof(q4) * (size_t)NLINK));
    CUDA_CHECK(cudaMalloc(&d_SB,     sizeof(q4) * (size_t)NLINK));
    CUDA_CHECK(cudaMalloc(&d_SAVE,   sizeof(q4) * (size_t)NLINK));
    CUDA_CHECK(cudaMalloc(&d_Scur,   sizeof(q4) * (size_t)LAT.VOL));
    if (need_flow) {
        CUDA_CHECK(cudaMalloc(&d_FLW, sizeof(q4) * (size_t)NLINK));
        CUDA_CHECK(cudaMalloc(&d_FZ,  sizeof(q4) * (size_t)NLINK));
    }
    CUDA_CHECK(cudaMalloc(&d_scalar, sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_ops,    sizeof(double) * (size_t)Lt * nops));
    CUDA_CHECK(cudaMalloc(&d_W,      sizeof(double) * (size_t)(NW * NW)));
}

static void gpu_cold_start(void)
{
    int blk = 256, grd = (NLINK + blk - 1) / blk;
    cold_start_kernel<<<grd, blk>>>(d_U, NLINK);
    CUDA_CHECK(cudaGetLastError());
}

static void gpu_hot_start(uint64_t seed)
{
    int blk = 256, grd = (NLINK + blk - 1) / blk;
    hot_start_kernel<<<grd, blk>>>(d_U, NLINK, seed);
    CUDA_CHECK(cudaGetLastError());
}

static void gpu_sweep_impl(int slabL)
{
    int half = LAT.VOL >> 1;
    int blk = 256, grd = (half + blk - 1) / blk;
    uint32_t sid = G_SWEEP_CTR++;
    for (int mu = 0; mu < 4; mu++) {
        for (int pass = 0; pass < 2; pass++) {
            int p = (mu * 2 + pass) & 1;
            heatbath_kernel<<<grd, blk>>>(d_U, LAT, mu, p, BETA, G_SEED, sid, slabL);
        }
    }
    for (int r = 0; r < NOVER; r++) {
        for (int mu = 0; mu < 4; mu++) {
            for (int pass = 0; pass < 2; pass++) {
                int p = (mu * 2 + pass) & 1;
                overrelax_kernel<<<grd, blk>>>(d_U, LAT, mu, p, slabL);
            }
        }
    }
}

static void gpu_sweep(void)      { gpu_sweep_impl(0); }
static void gpu_slab_sweep(void) { gpu_sweep_impl(SLABL); }

static void gpu_ape_smear(int n)
{
    int blk = 256, grd = (LAT.VOL + blk - 1) / blk;
    for (int k = 0; k < n; k++) {
        ape_smear_kernel<<<grd, blk>>>(d_U, d_SB, LAT, (real)ALPHA);
        q4 *tmp = d_U; d_U = d_SB; d_SB = tmp;
    }
}

static double gpu_measure_plaquette(const q4 *Uptr)
{
    double zero = 0.0, sum = 0.0;
    CUDA_CHECK(cudaMemcpy(d_scalar, &zero, sizeof(double), cudaMemcpyHostToDevice));
    int blk = 256, grd = (LAT.VOL + blk - 1) / blk;
    plaquette_kernel<<<grd, blk>>>(Uptr, LAT, d_scalar);
    CUDA_CHECK(cudaMemcpy(&sum, d_scalar, sizeof(double), cudaMemcpyDeviceToHost));
    return sum / (double)(LAT.VOL * 6);
}

static double gpu_measure_E(const q4 *Uptr)
{
    double p = gpu_measure_plaquette(Uptr);
    return 6.0 * (1.0 - p);
}

static void gpu_measure_ops_all(double *h_ops)
{
    CUDA_CHECK(cudaMemset(d_ops, 0, sizeof(double) * (size_t)LAT.LT * NOPS));
    int blk = 256;
    dim3 grd((LAT.VOLS + blk - 1) / blk, LAT.LT);
    for (int lv = 0; lv < NLEV; lv++) {
        measure_ops_kernel<<<grd, blk>>>(d_U, LAT, lv, NOPS, d_ops);
        if (lv < NLEV - 1) gpu_ape_smear(NSMEAR);
    }
    CUDA_CHECK(cudaMemcpy(h_ops, d_ops, sizeof(double) * (size_t)LAT.LT * NOPS,
                          cudaMemcpyDeviceToHost));
    double norm = 1.0 / (3.0 * (double)LAT.VOLS);
    for (int i = 0; i < LAT.LT * NOPS; i++) h_ops[i] *= norm;
}

static void gpu_measure_potential(double W[NW][NW])
{
    CUDA_CHECK(cudaMemset(d_W, 0, sizeof(double) * (size_t)(NW * NW)));
    int blk = 256, grd = (LAT.VOL + blk - 1) / blk;
    init_tline_kernel<<<grd, blk>>>(d_Scur, LAT.VOL);
    for (int tlen = 1; tlen <= NW; tlen++) {
        step_tline_kernel<<<grd, blk>>>(d_U, d_Scur, LAT, tlen - 1);
        accum_wloop_t_kernel<<<grd, blk>>>(d_U, d_Scur, LAT, tlen, d_W);
    }
    CUDA_CHECK(cudaMemcpy(W, d_W, sizeof(double) * (size_t)(NW * NW), cudaMemcpyDeviceToHost));
    double norm = 1.0 / (3.0 * (double)LAT.VOL);
    for (int i = 0; i < NW; i++)
        for (int j = 0; j < NW; j++)
            W[i][j] *= norm;
}

static void gpu_flow_step(q4 *V, q4 *Z, double eps)
{
    int blk = 256;
    int grdV = (LAT.VOL + blk - 1) / blk;
    int grdL = (NLINK + blk - 1) / blk;
    flow_force_kernel<<<grdV, blk>>>(V, Z, LAT);
    flow_stage_kernel<<<grdL, blk>>>(V, Z, NLINK, (real)(0.5 * eps));
    flow_force_kernel<<<grdV, blk>>>(V, Z, LAT);
    flow_stage_kernel<<<grdL, blk>>>(V, Z, NLINK, (real)(0.5 * eps));
}

static void gpu_run_flow(double E[NFT])
{
    int n = FLOWNSTEP;
    double eps = FLOW_TMAX / n;
    for (int k = 0; k < NFT; k++) E[k] = -1.0;
    CUDA_CHECK(cudaMemcpy(d_FLW, d_U, sizeof(q4) * (size_t)NLINK, cudaMemcpyDeviceToDevice));
    int next = 0;
    for (int i = 1; i <= n; i++) {
        gpu_flow_step(d_FLW, d_FZ, eps);
        double t = i * eps;
        while (next < NFT && t >= FTIME[next] - 1e-9) {
            E[next] = gpu_measure_E(d_FLW);
            next++;
        }
    }
}

/* ------------------------------------------------------------------ */
/* Host reference helpers for -selftest                               */
/* ------------------------------------------------------------------ */
static q4 host_staple4(const q4 *hU, const Lat &L, int s, int mu)
{
    int x, y, z, t;
    lat_coords(L, s, x, y, z, t);
    q4 K = qzero();
    int s_pmu = lat_step(L, x, y, z, t, mu, +1);
    for (int nu = 0; nu < 4; nu++) {
        if (nu == mu) continue;
        int s_pnu = lat_step(L, x, y, z, t, nu, +1);
        q4 A = qmul(qmul(hU[(size_t)nu*L.VOL + s_pmu], qdag(hU[(size_t)mu*L.VOL + s_pnu])),
                    qdag(hU[(size_t)nu*L.VOL + s]));
        int cm = lat_step(L, x, y, z, t, nu, -1);
        int cx, cy, cz, ct; lat_coords(L, cm, cx, cy, cz, ct);
        int cm_pmu = lat_step(L, cx, cy, cz, ct, mu, +1);
        q4 B = qmul(qmul(qdag(hU[(size_t)nu*L.VOL + cm_pmu]), qdag(hU[(size_t)mu*L.VOL + cm])),
                    hU[(size_t)nu*L.VOL + cm]);
        K = qadd(K, qadd(A, B));
    }
    return K;
}

static double host_rect_at(const q4 *hU, const Lat &L, int s, int mu, int nu, int lm, int nn)
{
    int c[4], lim[4] = {L.LS, L.LS, L.LS, L.LT};
    lat_coords(L, s, c[0], c[1], c[2], c[3]);
    q4 A = qunit();
    for (int i = 0; i < lm; i++) {
        A = qmul(A, hU[(size_t)mu*L.VOL + lat_site(L, c[0], c[1], c[2], c[3])]);
        c[mu] = (c[mu] + 1) % lim[mu];
    }
    for (int i = 0; i < nn; i++) {
        A = qmul(A, hU[(size_t)nu*L.VOL + lat_site(L, c[0], c[1], c[2], c[3])]);
        c[nu] = (c[nu] + 1) % lim[nu];
    }
    for (int i = 0; i < lm; i++) {
        c[mu] = (c[mu] - 1 + lim[mu]) % lim[mu];
        A = qmul(A, qdag(hU[(size_t)mu*L.VOL + lat_site(L, c[0], c[1], c[2], c[3])]));
    }
    for (int i = 0; i < nn; i++) {
        c[nu] = (c[nu] - 1 + lim[nu]) % lim[nu];
        A = qmul(A, qdag(hU[(size_t)nu*L.VOL + lat_site(L, c[0], c[1], c[2], c[3])]));
    }
    return qht(A);
}

static double host_total_action(const q4 *hU, const Lat &L, double beta)
{
    double sum = 0.0;
    for (int s = 0; s < L.VOL; s++)
        for (int mu = 0; mu < 3; mu++)
            for (int nu = mu + 1; nu < 4; nu++)
                sum += 1.0 - host_rect_at(hU, L, s, mu, nu, 1, 1);
    return beta * sum;
}

static int selftest(void)
{
    int bad = 0;
#ifdef USE_FP32
    const double tol_u = 1e-5, tol_w = 1e-5, tol_o = 1e-5, tol_id = 1e-6;
    printf("=== su2_v5_cuda SELFTEST (FP32 links + FP64 reductions) ===\n");
#else
    const double tol_u = 1e-12, tol_w = 1e-9, tol_o = 1e-9, tol_id = 1e-14;
    printf("=== su2_v5_cuda SELFTEST (FP64) ===\n");
#endif

    NLEV = 1; NOPS = 3; NSMEAR = 1; NOVER = 0; LOOPLV = 0; BETA = 2.4; ALPHA = 0.5;
    G_SEED = 12345ULL; G_SWEEP_CTR = 1;
    alloc_gpu(6, 8, NOPS, 1);
    gpu_hot_start(12345ULL);
    CUDA_CHECK(cudaDeviceSynchronize());

    q4 *hU = (q4*)malloc(sizeof(q4) * (size_t)NLINK);
    q4 *hU2 = (q4*)malloc(sizeof(q4) * (size_t)NLINK);
    CUDA_CHECK(cudaMemcpy(hU, d_U, sizeof(q4) * (size_t)NLINK, cudaMemcpyDeviceToHost));

    /* 1. staple gives the right dS vs brute force */
    Philox hrng; philox_init(hrng, 99999ULL, 1, 2, 3);
    int bad1 = 0;
    for (int trial = 0; trial < 20; trial++) {
        int s = (int)(philox_rnd(hrng) * LAT.VOL);
        int mu = (int)(philox_rnd(hrng) * 4);
        q4 K = host_staple4(hU, LAT, s, mu);
        double Qold = qht(qmul(hU[(size_t)mu*LAT.VOL + s], K));
        double S0 = host_total_action(hU, LAT, BETA);
        q4 R = qproject(qmake(1.0, 0.15, -0.2, 0.3));
        q4 uo = hU[(size_t)mu*LAT.VOL + s];
        hU[(size_t)mu*LAT.VOL + s] = qmul(R, uo);
        double S1 = host_total_action(hU, LAT, BETA);
        double Qnew = qht(qmul(hU[(size_t)mu*LAT.VOL + s], host_staple4(hU, LAT, s, mu)));
        double pred = -BETA * (Qnew - Qold);
        double rel = fabs((S1 - S0) - pred) / (fabs(S1 - S0) + 1e-12);
        if (rel > tol_o) bad1++;
        hU[(size_t)mu*LAT.VOL + s] = uo;
    }
    printf("1. staple / dS          : %2d/20 wrong   %s\n", bad1, bad1 ? "FAIL" : "PASS");
    bad |= bad1;

    /* 2. GPU overrelaxation preserves total action exactly */
    {
        double S0 = host_total_action(hU, LAT, BETA);
        NOVER = 2;
        int half = LAT.VOL >> 1, blk = 256, grd = (half + blk - 1) / blk;
        for (int mu = 0; mu < 4; mu++)
            for (int p = 0; p < 2; p++)
                overrelax_kernel<<<grd, blk>>>(d_U, LAT, mu, p, 0);
        CUDA_CHECK(cudaMemcpy(hU2, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToHost));
        double S1 = host_total_action(hU2, LAT, BETA);
        double rel = fabs(S1 - S0) / (fabs(S0) + 1e-12);
        int ok = rel < tol_o;
        printf("2. GPU overrelax dS     : |dS/S|=%.2e    %s\n", rel, ok ? "PASS" : "FAIL");
        bad |= !ok;
        NOVER = 0;
    }

    /* 3. heatbath sampler mean vs exact I_2(k)/I_1(k) on S^3 */
    {
        double kap = 8.0, acc = 0.0; int N = 2000000;
        Philox pr; philox_init(pr, 424242ULL, 7, 8, 9);
        for (int i = 0; i < N; i++) acc += hb_sample_dev(kap, pr);
        acc /= N;
        double nu = 0, de = 0; int M = 400000;
        for (int i = 0; i <= M; i++) {
            double x = -1.0 + 2.0 * i / M;
            double w = (i == 0 || i == M) ? 1 : (i % 2 ? 4 : 2);
            double g = sqrt(fmax(0.0, 1.0 - x*x)) * exp(kap * x);
            de += w * g; nu += w * x * g;
        }
        double ex = nu / de;
        int ok = fabs(acc - ex) < 2e-3;
        printf("3. hb sampler k=8       : <v>=%.5f exact=%.5f  %s\n", acc, ex, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    /* 4. GPU heatbath reproduces known beta=2.4 plaquette */
    {
        BETA = 2.4; NOVER = 3;
        gpu_cold_start();
        for (int i = 0; i < 600; i++) gpu_sweep();
        double p = gpu_measure_plaquette(d_U);
        int ok = fabs(p - 0.629) < 0.02;
        printf("4. plaquette b=2.4 6^3x8: %.4f (expect ~0.629)  %s\n", p, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    /* 5. GPU vs CPU plaquette & unitarity */
    {
        CUDA_CHECK(cudaMemcpy(hU, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToHost));
        double mx = 0.0;
        for (int i = 0; i < NLINK; i++) {
            double n2 = (double)hU[i].x*hU[i].x + (double)hU[i].y*hU[i].y
                      + (double)hU[i].z*hU[i].z + (double)hU[i].w*hU[i].w;
            mx = fmax(mx, fabs(n2 - 1.0));
        }
        int ok = mx < tol_u;
        printf("5. unitarity            : max|q^2 - 1| = %.2e %s\n", mx, ok ? "PASS" : "FAIL");
        bad |= !ok;

        double pg = gpu_measure_plaquette(d_U);
        double pc = 1.0 - host_total_action(hU, LAT, 1.0) / (6.0 * LAT.VOL);
        int okp = fabs(pg - pc) < tol_w;
        printf("6. GPU vs CPU plaquette : |diff| = %.2e        %s\n", fabs(pg - pc), okp ? "PASS" : "FAIL");
        bad |= !okp;
    }

    /* 7. GPU Wilson-loop kernel vs naive CPU host_rect_at, every (R,T) */
    {
        double W[NW][NW], mx2 = 0.0;
        gpu_measure_potential(W);
        for (int R = 1; R <= NW; R++) for (int T = 1; T <= NW; T++) {
            double s2 = 0.0;
            for (int s = 0; s < LAT.VOL; s++)
                for (int mu = 0; mu < 3; mu++)
                    s2 += host_rect_at(hU, LAT, s, mu, 3, R, T);
            s2 /= (3.0 * LAT.VOL);
            mx2 = fmax(mx2, fabs(W[R-1][T-1] - s2));
        }
        int ok = mx2 < tol_w;
        printf("7. GPU loop vs naive CPU: max|diff| = %.2e     %s\n", mx2, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    /* 8. GPU glueball ops vs naive CPU host_rect_at */
    {
        double *ops_g = (double*)malloc(sizeof(double) * (size_t)LAT.LT * NOPS);
        gpu_measure_ops_all(ops_g);
        const int PL[3][2] = {{0,1},{0,2},{1,2}};
        const int SH[3] = {1, 2, 4};
        double mxo = 0.0;
        for (int t = 0; t < LAT.LT; t++) {
            for (int sh = 0; sh < 3; sh++) {
                double acc = 0.0;
                for (int s3 = 0; s3 < LAT.VOLS; s3++)
                    for (int p = 0; p < 3; p++)
                        acc += host_rect_at(hU, LAT, t*LAT.VOLS + s3, PL[p][0], PL[p][1], SH[sh], SH[sh]);
                acc /= (3.0 * LAT.VOLS);
                mxo = fmax(mxo, fabs(ops_g[t*NOPS + sh] - acc));
            }
        }
        free(ops_g);
        int ok = mxo < tol_w;
        printf("8. GPU ops vs naive CPU : max|diff| = %.2e     %s\n", mxo, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    /* 9. flow lowers action monotonically, E falls, t^2 E rises */
    {
        int nst = 20, mono = 1, monoE = 1;
        double eps = 0.05;
        double E0 = gpu_measure_E(d_U), E1 = E0, Ehalf = E0;
        double prevS = BETA * LAT.VOL * E0;
        CUDA_CHECK(cudaMemcpy(d_FLW, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        for (int i = 0; i < nst; i++) {
            double Eprev = gpu_measure_E(d_FLW);
            gpu_flow_step(d_FLW, d_FZ, eps);
            double E = gpu_measure_E(d_FLW);
            double S = BETA * LAT.VOL * E;
            if (S > prevS + 1e-5) mono = 0;
            if (E > Eprev + 1e-6) monoE = 0;
            prevS = S; E1 = E;
            if (i == nst/2 - 1) Ehalf = E;
        }
        double th2 = (nst/2)*eps, t2 = nst*eps;
        int ok = mono && monoE && (t2*t2*E1 > th2*th2*Ehalf);
        printf("9. flow mono + t^2 E    : E %.4f->%.4f  t^2E %.4f->%.4f %s\n",
               E0, E1, th2*th2*Ehalf, t2*t2*E1, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    /* 10. flow free-field plane wave decay exp(-2 k^2 t) */
    {
        for (int i = 0; i < NLINK; i++) hU[i] = qunit();
        double eps = 0.02, k2 = 4.0 * sin(M_PI / LAT.LS) * sin(M_PI / LAT.LS);
        for (int s = 0; s < LAT.VOL; s++) {
            int x = s % LAT.LS;
            double th = eps * cos(2.0 * M_PI * x / LAT.LS);
            hU[(size_t)2*LAT.VOL + s] = qmake((real)cos(th), 0, 0, (real)sin(th));
        }
        CUDA_CHECK(cudaMemcpy(d_FLW, hU, sizeof(q4)*(size_t)NLINK, cudaMemcpyHostToDevice));
        double E0 = gpu_measure_E(d_FLW);
        int nst = 30; double e2 = 0.02;
        for (int i = 0; i < nst; i++) gpu_flow_step(d_FLW, d_FZ, e2);
        double E1 = gpu_measure_E(d_FLW);
        double tt = nst * e2, pred = exp(-2.0 * k2 * tt), got = E1 / E0;
        int ok = fabs(got - pred) / pred < 0.05;
        printf("10. flow free-field     : E/E0=%.5f expect %.5f %s\n", got, pred, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    /* 11. multilevel identity when SLABL=1 on thermalized lattice */
    {
        double Wp[NW][NW], Wm[NW][NW], Wk[NW][NW];
        int saveL = SLABL, saveS = SLABSW;
        BETA = 2.4; gpu_hot_start(54321ULL);
        for (int i = 0; i < 20; i++) gpu_sweep();
        SLABL = 1; SLABSW = 3;
        CUDA_CHECK(cudaMemcpy(d_SAVE, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        gpu_ape_smear(3);
        gpu_measure_potential(Wp);
        CUDA_CHECK(cudaMemcpy(d_U, d_SAVE, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        memset(Wm, 0, sizeof(Wm));
        for (int r = 0; r < SLABSW; r++) {
            if (r > 0) {
                gpu_slab_sweep();
                CUDA_CHECK(cudaMemcpy(d_SAVE, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
            }
            gpu_ape_smear(3);
            gpu_measure_potential(Wk);
            for (int a = 0; a < NW; a++) for (int b = 0; b < NW; b++) Wm[a][b] += Wk[a][b];
            CUDA_CHECK(cudaMemcpy(d_U, d_SAVE, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        }
        double mx3 = 0.0;
        for (int a = 0; a < NW; a++) for (int b = 0; b < NW; b++)
            mx3 = fmax(mx3, fabs(Wm[a][b] / SLABSW - Wp[a][b]));
        int ok = mx3 < tol_id;
        printf("11. multilevel identity : max|avg-plain| = %.2e %s\n", mx3, ok ? "PASS" : "FAIL");
        bad |= !ok;
        SLABL = saveL; SLABSW = saveS;
    }

    /* 12. 3D smearing locality: perturbing t=0 must NOT affect t!=0 or mu=3 */
    {
        CUDA_CHECK(cudaMemcpy(d_SAVE, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        gpu_ape_smear(3);
        CUDA_CHECK(cudaMemcpy(hU, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToHost)); /* unperturbed */

        CUDA_CHECK(cudaMemcpy(d_U, d_SAVE, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        q4 u0;
        CUDA_CHECK(cudaMemcpy(&u0, d_U, sizeof(q4), cudaMemcpyDeviceToHost));
        q4 R = qproject(qmake(1.0, 0.2, -0.3, 0.4));
        q4 u0p = qmul(R, u0);
        CUDA_CHECK(cudaMemcpy(d_U, &u0p, sizeof(q4), cudaMemcpyHostToDevice));
        gpu_ape_smear(3);
        CUDA_CHECK(cudaMemcpy(hU2, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToHost)); /* perturbed */

        double diff_other_t = 0.0, diff_tlink = 0.0, diff_t0_sp = 0.0;
        for (int s = 0; s < LAT.VOL; s++) {
            int t = s / LAT.VOLS;
            for (int mu = 0; mu < 4; mu++) {
                q4 a = hU2[(size_t)mu*LAT.VOL + s], b = hU[(size_t)mu*LAT.VOL + s];
                double d = fmax(fmax(fabs((double)a.x - b.x), fabs((double)a.y - b.y)),
                                fmax(fabs((double)a.z - b.z), fabs((double)a.w - b.w)));
                if (mu == 3) diff_tlink = fmax(diff_tlink, d);
                else if (t != 0) diff_other_t = fmax(diff_other_t, d);
                else diff_t0_sp = fmax(diff_t0_sp, d);
            }
        }
        int ok = (diff_other_t == 0.0 && diff_tlink == 0.0 && diff_t0_sp > 1e-3);
        printf("12. 3D smear locality   : t!=0 %.1e  mu=3 %.1e  t=0 %.2e %s\n",
               diff_other_t, diff_tlink, diff_t0_sp, ok ? "PASS" : "FAIL");
        bad |= !ok;
    }

    free(hU); free(hU2);
    printf("SELFTEST %s\n", bad ? "FAIL" : "PASS");
    return bad ? 1 : 0;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv)
{
    int Ls = 12, Lt = 16, therm = 500, ncfg = 1000, nskip = 10, nlev = 5, nsmear = 8, nover = 3, lvloop = 2;
    double beta = 2.4, feps = 0.05, ftmax = 3.0;
    int lsmear = 15, fevery = 20;
    int slabL = 4, slabsw = 1;
    int lsmear_list[NLSMAX]; int nls = 0;
    uint64_t seed = 20241111ULL;
    char out[256] = "spec.bin";

    if (argc > 1 && !strcmp(argv[1], "-selftest")) return selftest();

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-Ls")) Ls = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-Lt")) Lt = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-beta")) beta = atof(argv[++i]);
        else if (!strcmp(argv[i], "-therm")) therm = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-ncfg")) ncfg = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nskip")) nskip = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nlev")) nlev = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nsmear")) nsmear = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-alpha")) ALPHA = atof(argv[++i]);
        else if (!strcmp(argv[i], "-nover")) nover = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-lvloop")) lvloop = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-lsmear")) lsmear = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-lsmears")) {
            char *p = argv[++i]; nls = 0;
            while (*p && nls < NLSMAX) {
                lsmear_list[nls++] = atoi(p);
                while (*p && *p != ',') p++;
                if (*p == ',') p++;
            }
        }
        else if (!strcmp(argv[i], "-flow_eps")) feps = atof(argv[++i]);
        else if (!strcmp(argv[i], "-flow_tmax")) ftmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "-flow_every")) fevery = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-slab")) slabL = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-slabsw")) slabsw = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-seed")) seed = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-out")) snprintf(out, sizeof(out), "%s", argv[++i]);
        else { fprintf(stderr, "unknown arg %s\n", argv[i]); return 1; }
    }

    BETA = beta; NLEV = nlev; NSMEAR = nsmear; NOVER = nover;
    NOPS = 3 * NLEV; LOOPLV = lvloop; if (LOOPLV >= NLEV) LOOPLV = NLEV - 1;
    LOOPSMEAR = lsmear; FLOWEVERY = fevery; FLOW_EPS = feps; FLOW_TMAX = ftmax;
    G_SEED = seed; G_SWEEP_CTR = 1;

    NLS = 0;
    if (nls > 0) {
        int tmp[NLSMAX];
        for (int i = 0; i < nls; i++) tmp[i] = lsmear_list[i];
        for (int i = 1; i < nls; i++) for (int j = 0; j < nls - i; j++)
            if (tmp[j] > tmp[j+1]) { int t = tmp[j]; tmp[j] = tmp[j+1]; tmp[j+1] = t; }
        for (int i = 0; i < nls; i++)
            if (tmp[i] > 0 && (NLS == 0 || tmp[i] != LSMEAR[NLS-1]))
                LSMEAR[NLS++] = tmp[i];
    }
    if (NLS == 0) LSMEAR[NLS++] = LOOPSMEAR > 0 ? LOOPSMEAR : 15;
    LOOPSMEAR = LSMEAR[NLS - 1];
    SLABL = slabL > 0 ? slabL : 1;
    SLABSW = slabsw > 0 ? slabsw : 1;
    if (Lt % SLABL) fprintf(stderr, "warning: SLABL=%d does not divide Lt=%d\n", SLABL, Lt);
    FLOWNSTEP = (int)(FLOW_TMAX / FLOW_EPS + 0.5);
    if (FLOWNSTEP < 4) FLOWNSTEP = 4;
    for (int k = 0; k < NFT; k++) FTIME[k] = FLOW_TMAX * (k + 1) / NFT;

    alloc_gpu(Ls, Lt, NOPS, FLOWEVERY > 0 ? 1 : 0);
    gpu_cold_start();

    double t0 = wall_time();
    for (int i = 0; i < therm; i++) gpu_sweep();
    CUDA_CHECK(cudaDeviceSynchronize());
    double t1 = wall_time();

    FILE *f = fopen(out, "wb");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    int32_t hdr[8] = {MAGIC3, ncfg, Lt, NOPS, Ls, Lt, NW, NLS};
    fwrite(hdr, sizeof(int32_t), 8, f);
    fwrite(&BETA, sizeof(double), 1, f);
    int32_t nft = NFT; fwrite(&nft, sizeof(int32_t), 1, f);
    fwrite(FTIME, sizeof(double), NFT, f);
    for (int k = 0; k < NLS; k++) { int32_t v = LSMEAR[k]; fwrite(&v, sizeof(int32_t), 1, f); }
    for (int k = NLS; k < NLSMAX; k++) { int32_t v = -1; fwrite(&v, sizeof(int32_t), 1, f); }

    double *ops = (double*)malloc(sizeof(double) * (size_t)Lt * NOPS);
    double W[NLSMAX][NW][NW], Wk[NW][NW], E[NFT];
    double plq_acc = 0.0;

    for (int m = 0; m < ncfg; m++) {
        for (int k = 0; k < nskip; k++) gpu_sweep();
        double plq = gpu_measure_plaquette(d_U);
        plq_acc += plq;

        CUDA_CHECK(cudaMemcpy(d_SAVE, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        gpu_measure_ops_all(ops);
        CUDA_CHECK(cudaMemcpy(d_U, d_SAVE, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));

        memset(W, 0, sizeof(W));
        for (int r = 0; r < SLABSW; r++) {
            if (r > 0) {
                gpu_slab_sweep();
                CUDA_CHECK(cudaMemcpy(d_SAVE, d_U, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
            }
            int done = 0;
            for (int k = 0; k < NLS; k++) {
                if (LSMEAR[k] > done) {
                    gpu_ape_smear(LSMEAR[k] - done);
                    done = LSMEAR[k];
                }
                gpu_measure_potential(Wk);
                for (int a = 0; a < NW; a++)
                    for (int b = 0; b < NW; b++)
                        W[k][a][b] += Wk[a][b];
            }
            CUDA_CHECK(cudaMemcpy(d_U, d_SAVE, sizeof(q4)*(size_t)NLINK, cudaMemcpyDeviceToDevice));
        }
        if (SLABSW > 1) {
            double invs = 1.0 / (double)SLABSW;
            for (int k = 0; k < NLS; k++)
                for (int a = 0; a < NW; a++)
                    for (int b = 0; b < NW; b++)
                        W[k][a][b] *= invs;
        }

        if (FLOWEVERY > 0 && (m % FLOWEVERY) == 0) gpu_run_flow(E);
        else for (int k = 0; k < NFT; k++) E[k] = -1.0;

        fwrite(&plq, sizeof(double), 1, f);
        fwrite(ops, sizeof(double), (size_t)Lt * NOPS, f);
        fwrite(W, sizeof(double), (size_t)NW * NW * NLS, f);
        fwrite(E, sizeof(double), NFT, f);

        if ((m + 1) % 500 == 0) {
            double el = wall_time() - t1;
            fprintf(stderr, "  %5d/%d  plaq=%.5f  %.1f s  (%.3f s/cfg)\n",
                    m + 1, ncfg, plq_acc / (m + 1), el, el / (m + 1));
        }
    }
    fclose(f);
    free(ops);
#ifdef USE_FP32
    const char *prec = "cuda_f32";
#else
    const char *prec = "cuda_f64";
#endif
    printf("beta=%.3f Ls=%d Lt=%d ncfg=%d NOPS=%d plaq=%.6f therm=%.1fs total=%.1fs shapes=2 backend=%s\n",
           BETA, Ls, Lt, ncfg, NOPS, plq_acc / ncfg, t1 - t0, wall_time() - t0, prec);
    return 0;
}
