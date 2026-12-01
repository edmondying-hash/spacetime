/*
 * su3_spectrum_v2.cu -- High-throughput 4D SU(3) pure-gauge CUDA engine with:
 *   - Strictly 3D APE smearing + recursive 3D Teper spatial blocking (strides d = 1, 2, 4, 8)
 *   - 0++ (A1++) & 2++ (E++, T2++) glueballs (squares, 1x2 rects, 6-link chairs up to 16a)
 *   - Variational 3D-blocked spatial torelon (Polyakov loop) for unbiased Nambu-Goto sigma*a^2
 *   - 3D-smeared Wilson loops W(R, T) up to NW = 16 as an independent static-potential check
 *
 * Build (Blackwell sm_121):
 *   nvcc -O3 -arch=sm_121 su3_spectrum_v2.cu -o su3_v2_cuda                 # pure FP64
 *   nvcc -O3 -arch=sm_121 -DUSE_FP32 su3_spectrum_v2.cu -o su3_v2_cuda_f32  # FP32 links + FP64 HB/reductions
 *
 * Channels per level (NCH = 21, default NLEV = 8 -> NOPS = 168 per time slice):
 *   ch  0.. 2 : A1++ (1x1 sq, 2x2 sq, sym 1x2 rect at level stride d)
 *   ch  3.. 5 : E1++ (1x1 sq, 2x2 sq, sym 1x2 rect at level stride d)
 *   ch  6.. 8 : E2++ (1x1 sq, 2x2 sq, sym 1x2 rect at level stride d)
 *   ch  9..11 : T2++ (l=1 chair xy, xz, yz at level stride d)
 *   ch 12..14 : T2++ (l=2 chair xy, xz, yz at level stride d)
 *   ch 15..20 : Spatial torelon Re/Im P_x, Re/Im P_y, Re/Im P_z (winding around Ls at stride d)
 */

#include <cuda_runtime.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef USE_FP32
typedef float real;
typedef float2 cpx;
#define MAKE_CPX(r, i) make_float2((r), (i))
#define RSQRT_REAL(x)  rsqrtf(x)
#define SQRT_REAL(x)   sqrtf(x)
#define REAL_NAME "FP32 links + FP64 HB/reductions"
#define BACKEND_TAG "cuda_f32"
#else
typedef double real;
typedef double2 cpx;
#define MAKE_CPX(r, i) make_double2((r), (i))
#define RSQRT_REAL(x)  (1.0 / sqrt(x))
#define SQRT_REAL(x)   sqrt(x)
#define REAL_NAME "FP64"
#define BACKEND_TAG "cuda_f64"
#endif

#define MAGIC3 0x53553233
#define NW     16
#define NCH    21
#define NLSMAX 4

#define CUDA_CHECK(call) do {                                                 \
    cudaError_t _e = (call);                                                  \
    if (_e != cudaSuccess) {                                                  \
        fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__,         \
                cudaGetErrorString(_e));                                      \
        exit(1);                                                              \
    }                                                                         \
} while (0)

struct Lat {
    int LS, LT, VOL, VOLS;
};

/* Register-local 3x3 complex matrix */
struct m3 {
    real re[9];
    real im[9];
};

struct q4r {
    real a, b, c, d;
};

/* =========================================================================
 * Stateless Philox-4x32-10 PRNG
 * ========================================================================= */
__device__ __host__ static __forceinline__ void philox4x32_10(
    uint32_t c0, uint32_t c1, uint32_t c2, uint32_t c3,
    uint32_t k0, uint32_t k1, uint32_t out[4])
{
    const uint32_t M0 = 0xD2511F53u, M1 = 0xCD9E8D57u;
    const uint32_t W0 = 0x9E3779B9u, W1 = 0xBB67AE85u;
    #pragma unroll
    for (int r = 0; r < 10; r++) {
        uint64_t p0 = (uint64_t)M0 * (uint64_t)c0;
        uint64_t p1 = (uint64_t)M1 * (uint64_t)c2;
        uint32_t hi0 = (uint32_t)(p0 >> 32), lo0 = (uint32_t)p0;
        uint32_t hi1 = (uint32_t)(p1 >> 32), lo1 = (uint32_t)p1;
        c0 = hi1 ^ c1 ^ k0;
        c1 = lo1;
        c2 = hi0 ^ c3 ^ k1;
        c3 = lo0;
        k0 += W0;
        k1 += W1;
    }
    out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;
}

struct PhiloxStream {
    uint32_t site, tag, k0, k1, ctr;
    uint32_t buf[4];
    int idx;

    __device__ __host__ __forceinline__ void init(uint64_t seed, uint32_t s, uint32_t t) {
        site = s; tag = t;
        k0 = (uint32_t)(seed & 0xffffffffULL);
        k1 = (uint32_t)(seed >> 32);
        ctr = 0; idx = 4;
    }
    __device__ __host__ __forceinline__ uint32_t next_u32() {
        if (idx == 4) {
            philox4x32_10(site, tag, ctr++, 0xA5A55A5Au, k0, k1, buf);
            idx = 0;
        }
        return buf[idx++];
    }
    __device__ __host__ __forceinline__ double next_u01() {
        uint32_t a = next_u32() >> 5;
        uint32_t b = next_u32() >> 6;
        return ((double)a * 67108864.0 + (double)b + 0.5) * (1.0 / 9007199254740992.0);
    }
    __device__ __host__ __forceinline__ float next_u01_f32() {
        return ((float)(next_u32() >> 8) + 0.5f) * (1.0f / 16777216.0f);
    }
};

/* =========================================================================
 * SU(3) Matrix Algebra (pure `real` for max throughput on sm_121)
 * ========================================================================= */
__device__ __host__ static __forceinline__ m3 m3_zero() {
    m3 Z;
    #pragma unroll
    for (int i = 0; i < 9; i++) { Z.re[i] = (real)0.0; Z.im[i] = (real)0.0; }
    return Z;
}

__device__ __host__ static __forceinline__ m3 m3_unit() {
    m3 I = m3_zero();
    I.re[0] = (real)1.0; I.re[4] = (real)1.0; I.re[8] = (real)1.0;
    return I;
}

__device__ __host__ static __forceinline__ m3 m3_add(const m3 &A, const m3 &B) {
    m3 C;
    #pragma unroll
    for (int i = 0; i < 9; i++) {
        C.re[i] = A.re[i] + B.re[i];
        C.im[i] = A.im[i] + B.im[i];
    }
    return C;
}

__device__ __host__ static __forceinline__ m3 m3_scale_add(const m3 &A, real alpha, const m3 &B) {
    m3 C;
    #pragma unroll
    for (int i = 0; i < 9; i++) {
        C.re[i] = A.re[i] + alpha * B.re[i];
        C.im[i] = A.im[i] + alpha * B.im[i];
    }
    return C;
}

__device__ __host__ static __forceinline__ m3 m3_dag(const m3 &A) {
    m3 C;
    #pragma unroll
    for (int r = 0; r < 3; r++) {
        #pragma unroll
        for (int c = 0; c < 3; c++) {
            C.re[r * 3 + c] =  A.re[c * 3 + r];
            C.im[r * 3 + c] = -A.im[c * 3 + r];
        }
    }
    return C;
}

__device__ __host__ static __forceinline__ m3 m3_mul(const m3 &A, const m3 &B) {
    m3 C;
    #pragma unroll
    for (int r = 0; r < 3; r++) {
        #pragma unroll
        for (int c = 0; c < 3; c++) {
            real sr = (real)0.0, si = (real)0.0;
            #pragma unroll
            for (int k = 0; k < 3; k++) {
                real ar = A.re[r * 3 + k], ai = A.im[r * 3 + k];
                real br = B.re[k * 3 + c], bi = B.im[k * 3 + c];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            C.re[r * 3 + c] = sr;
            C.im[r * 3 + c] = si;
        }
    }
    return C;
}

__device__ __host__ static __forceinline__ m3 m3_mul_dag(const m3 &A, const m3 &B) {
    m3 C;
    #pragma unroll
    for (int r = 0; r < 3; r++) {
        #pragma unroll
        for (int c = 0; c < 3; c++) {
            real sr = (real)0.0, si = (real)0.0;
            #pragma unroll
            for (int k = 0; k < 3; k++) {
                real ar = A.re[r * 3 + k], ai = A.im[r * 3 + k];
                real br = B.re[c * 3 + k], bi = -B.im[c * 3 + k];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            C.re[r * 3 + c] = sr;
            C.im[r * 3 + c] = si;
        }
    }
    return C;
}

__device__ __host__ static __forceinline__ m3 m3_dag_mul(const m3 &A, const m3 &B) {
    m3 C;
    #pragma unroll
    for (int r = 0; r < 3; r++) {
        #pragma unroll
        for (int c = 0; c < 3; c++) {
            real sr = (real)0.0, si = (real)0.0;
            #pragma unroll
            for (int k = 0; k < 3; k++) {
                real ar = A.re[k * 3 + r], ai = -A.im[k * 3 + r];
                real br = B.re[k * 3 + c], bi = B.im[k * 3 + c];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            C.re[r * 3 + c] = sr;
            C.im[r * 3 + c] = si;
        }
    }
    return C;
}

__device__ __host__ static __forceinline__ double m3_retr3(const m3 &A) {
    return ((double)A.re[0] + (double)A.re[4] + (double)A.re[8]) * (1.0 / 3.0);
}

__device__ __host__ static __forceinline__ double m3_retr3_mul_dag(const m3 &A, const m3 &B) {
    double s = 0.0;
    #pragma unroll
    for (int i = 0; i < 9; i++) {
        s += (double)A.re[i] * (double)B.re[i] + (double)A.im[i] * (double)B.im[i];
    }
    return s * (1.0 / 3.0);
}

__device__ __host__ static __forceinline__ real inv_sqrt_real(real x) {
#if defined(__CUDA_ARCH__) && defined(USE_FP32)
    return rsqrtf(x);
#elif defined(USE_FP32)
    return 1.0f / sqrtf(x);
#else
    return 1.0 / sqrt(x);
#endif
}

/* Gram-Schmidt reunitarization to SU(3) in native `real` precision */
__device__ __host__ static __forceinline__ m3 su3_reunit(const m3 &A) {
    real r0r[3], r0i[3], r1r[3], r1i[3];
    #pragma unroll
    for (int c = 0; c < 3; c++) {
        r0r[c] = A.re[c];     r0i[c] = A.im[c];
        r1r[c] = A.re[3 + c]; r1i[c] = A.im[3 + c];
    }
    real n0 = r0r[0]*r0r[0] + r0i[0]*r0i[0] + r0r[1]*r0r[1] + r0i[1]*r0i[1] + r0r[2]*r0r[2] + r0i[2]*r0i[2];
    if (n0 < (real)1e-24) return m3_unit();
    real inv0 = inv_sqrt_real(n0);
    #pragma unroll
    for (int c = 0; c < 3; c++) { r0r[c] *= inv0; r0i[c] *= inv0; }

    real dr = (real)0.0, di = (real)0.0;
    #pragma unroll
    for (int c = 0; c < 3; c++) {
        dr += r0r[c] * r1r[c] + r0i[c] * r1i[c];
        di += r0r[c] * r1i[c] - r0i[c] * r1r[c];
    }
    #pragma unroll
    for (int c = 0; c < 3; c++) {
        r1r[c] -= dr * r0r[c] - di * r0i[c];
        r1i[c] -= dr * r0i[c] + di * r0r[c];
    }
    real n1 = r1r[0]*r1r[0] + r1i[0]*r1i[0] + r1r[1]*r1r[1] + r1i[1]*r1i[1] + r1r[2]*r1r[2] + r1i[2]*r1i[2];
    if (n1 < (real)1e-24) return m3_unit();
    real inv1 = inv_sqrt_real(n1);
    #pragma unroll
    for (int c = 0; c < 3; c++) { r1r[c] *= inv1; r1i[c] *= inv1; }

    m3 U;
    #pragma unroll
    for (int c = 0; c < 3; c++) {
        int a = (c + 1) % 3, b = (c + 2) % 3;
        real xr = (r0r[a] * r1r[b] - r0i[a] * r1i[b]) - (r0r[b] * r1r[a] - r0i[b] * r1i[a]);
        real xi = (r0r[a] * r1i[b] + r0i[a] * r1r[b]) - (r0r[b] * r1i[a] + r0i[b] * r1r[a]);
        U.re[c]     = r0r[c]; U.im[c]     = r0i[c];
        U.re[3 + c] = r1r[c]; U.im[3 + c] = r1i[c];
        U.re[6 + c] =  xr;    U.im[6 + c] = -xi;
    }
    return U;
}

__device__ __host__ static __forceinline__ q4r extract_su2_sub(const m3 &W, int p, int q) {
    real w00r = W.re[p * 3 + p], w00i = W.im[p * 3 + p];
    real w01r = W.re[p * 3 + q], w01i = W.im[p * 3 + q];
    real w10r = W.re[q * 3 + p], w10i = W.im[q * 3 + p];
    real w11r = W.re[q * 3 + q], w11i = W.im[q * 3 + q];
    q4r a;
    a.a = (real)0.5 * (w00r + w11r);
    a.b = (real)0.5 * (w01i + w10i);
    a.c = (real)0.5 * (w01r - w10r);
    a.d = (real)0.5 * (w00i - w11i);
    return a;
}

__device__ __host__ static __forceinline__ void left_mul_su2_sub(m3 &M, int p, int q, const q4r &R) {
    real r00r =  R.a, r00i =  R.d;
    real r01r =  R.c, r01i =  R.b;
    real r10r = -R.c, r10i =  R.b;
    real r11r =  R.a, r11i = -R.d;
    #pragma unroll
    for (int c = 0; c < 3; c++) {
        real mpr = M.re[p * 3 + c], mpi = M.im[p * 3 + c];
        real mqr = M.re[q * 3 + c], mqi = M.im[q * 3 + c];
        M.re[p * 3 + c] = (r00r * mpr - r00i * mpi) + (r01r * mqr - r01i * mqi);
        M.im[p * 3 + c] = (r00r * mpi + r00i * mpr) + (r01r * mqi + r01i * mqr);
        M.re[q * 3 + c] = (r10r * mpr - r10i * mpi) + (r11r * mqr - r11i * mqi);
        M.im[q * 3 + c] = (r10r * mpi + r10i * mpr) + (r11r * mqi + r11i * mqr);
    }
}

__device__ __host__ static __forceinline__ q4r q4r_mul(q4r x, q4r y) {
    q4r z;
    z.a = x.a * y.a - x.b * y.b - x.c * y.c - x.d * y.d;
    z.b = x.a * y.b + x.b * y.a + x.c * y.d - x.d * y.c;
    z.c = x.a * y.c - x.b * y.d + x.c * y.a + x.d * y.b;
    z.d = x.a * y.d + x.b * y.c - x.c * y.b + x.d * y.a;
    return z;
}

/* Gauge-covariant & O_h-symmetric SU(3) polar projection */
__device__ __host__ static __forceinline__ m3 su3_proj(const m3 &M) {
    m3 U = su3_reunit(M);
    const int P[3] = {0, 1, 0};
    const int Q[3] = {1, 2, 2};
    m3 W = m3_mul_dag(U, M);
#ifdef USE_FP32
    const int MAX_IT = 8;
    const real CONV = 1e-11f;
#else
    const int MAX_IT = 18;
    const real CONV = 1e-28;
#endif
    for (int iter = 0; iter < MAX_IT; iter++) {
        real max_dev = (real)0.0;
        for (int sg = 0; sg < 3; sg++) {
            q4r a = extract_su2_sub(W, P[sg], Q[sg]);
            real d2 = a.a * a.a + a.b * a.b + a.c * a.c + a.d * a.d;
            if (d2 > (real)1e-24) {
                real inv = inv_sqrt_real(d2);
                real dev = (a.b * a.b + a.c * a.c + a.d * a.d) * (inv * inv);
                if (dev > max_dev) max_dev = dev;
                q4r R = { a.a * inv, -a.b * inv, -a.c * inv, -a.d * inv };
                left_mul_su2_sub(U, P[sg], Q[sg], R);
                left_mul_su2_sub(W, P[sg], Q[sg], R);
            }
        }
        if (max_dev < CONV) break;
    }
    return su3_reunit(U);
}

/* =========================================================================
 * Lattice Indexing & Fully Coalesced SoA Memory Access
 * Layout: U[((mu * 9) + k) * VOL + s]  (9 coalesced cpx arrays per direction)
 * ========================================================================= */
__device__ __host__ static __forceinline__ int lat_site(const Lat &L, int x, int y, int z, int t) {
    return ((t * L.LS + z) * L.LS + y) * L.LS + x;
}

__device__ __host__ static __forceinline__ void site_coords(const Lat &L, int s, int c[4]) {
    c[0] = s % L.LS; s /= L.LS;
    c[1] = s % L.LS; s /= L.LS;
    c[2] = s % L.LS;
    c[3] = s / L.LS;
}

/* Map checkerboard index tid in [0, VOL/2) -> site s with (x+y+z+t)&1 == parity (requires even LS) */
__device__ static __forceinline__ int cb_site(const Lat &L, int tid, int parity, int c[4]) {
    int half_ls = L.LS >> 1;
    int x2 = tid % half_ls; int rem = tid / half_ls;
    int y  = rem % L.LS;    rem /= L.LS;
    int z  = rem % L.LS;
    int t  = rem / L.LS;
    int x  = (x2 << 1) + ((y + z + t + parity) & 1);
    c[0] = x; c[1] = y; c[2] = z; c[3] = t;
    return ((t * L.LS + z) * L.LS + y) * L.LS + x;
}

__device__ __host__ static __forceinline__ int neighbor_fwd(const Lat &L, int c[4], int mu) {
    int n[4] = {c[0], c[1], c[2], c[3]};
    int lim = (mu == 3) ? L.LT : L.LS;
    n[mu] = (n[mu] + 1 == lim) ? 0 : n[mu] + 1;
    return lat_site(L, n[0], n[1], n[2], n[3]);
}

__device__ __host__ static __forceinline__ int neighbor_bwd(const Lat &L, int c[4], int mu) {
    int n[4] = {c[0], c[1], c[2], c[3]};
    int lim = (mu == 3) ? L.LT : L.LS;
    n[mu] = (n[mu] == 0) ? lim - 1 : n[mu] - 1;
    return lat_site(L, n[0], n[1], n[2], n[3]);
}

__device__ __host__ static __forceinline__ m3 load_link(const cpx * __restrict__ U, int VOL, int s, int mu) {
    m3 A;
    size_t base = (size_t)mu * 9ULL * (size_t)VOL + (size_t)s;
    #pragma unroll
    for (int k = 0; k < 9; k++) {
        cpx v = U[base + (size_t)k * (size_t)VOL];
        A.re[k] = v.x;
        A.im[k] = v.y;
    }
    return A;
}

__device__ __host__ static __forceinline__ void store_link(cpx * __restrict__ U, int VOL, int s, int mu, const m3 &A) {
    size_t base = (size_t)mu * 9ULL * (size_t)VOL + (size_t)s;
    #pragma unroll
    for (int k = 0; k < 9; k++) {
        U[base + (size_t)k * (size_t)VOL] = MAKE_CPX(A.re[k], A.im[k]);
    }
}

/* Single-matrix SoA helpers for Tcur (1 matrix per site -> 9 cpx arrays) */
__device__ static __forceinline__ m3 load_mat1(const cpx * __restrict__ T, int VOL, int s) {
    m3 A;
    #pragma unroll
    for (int k = 0; k < 9; k++) {
        cpx v = T[(size_t)k * (size_t)VOL + (size_t)s];
        A.re[k] = v.x;
        A.im[k] = v.y;
    }
    return A;
}

__device__ static __forceinline__ void store_mat1(cpx * __restrict__ T, int VOL, int s, const m3 &A) {
    #pragma unroll
    for (int k = 0; k < 9; k++) {
        T[(size_t)k * (size_t)VOL + (size_t)s] = MAKE_CPX(A.re[k], A.im[k]);
    }
}

/* =========================================================================
 * Kennedy-Pendleton SU(2) Heatbath Sampler (FP32 in -DUSE_FP32, FP64 otherwise)
 * Note: For beta ~ 5.7..6.4, k = 2*beta*d/3 ~ 12..30, so FP32 logf/cosf has ~1e-7 accuracy
 * and runs at 64x higher throughput on sm_121!
 * ========================================================================= */
__device__ static __forceinline__ q4r kp_sample_su2(real k, PhiloxStream &rng) {
#ifdef USE_FP32
    float a0;
    if (k < 1e-6f) {
        a0 = 2.0f * rng.next_u01_f32() - 1.0f;
    } else {
        float lambda = 0.0f;
        for (int tries = 0; tries < 10000; tries++) {
            float r1 = rng.next_u01_f32();
            float r2 = rng.next_u01_f32();
            float r3 = rng.next_u01_f32();
            float c = cosf(6.283185307179586f * r2);
            lambda = -(logf(r1) + c * c * logf(r3)) / (2.0f * k);
            if (lambda > 1.0f) continue;
            float r4 = rng.next_u01_f32();
            if (r4 * r4 <= 1.0f - lambda) break;
        }
        a0 = 1.0f - 2.0f * lambda;
        if (a0 < -1.0f) a0 = -1.0f;
        if (a0 >  1.0f) a0 =  1.0f;
    }
    float sin_th = sqrtf(fmaxf(0.0f, 1.0f - a0 * a0));
    float cz = 2.0f * rng.next_u01_f32() - 1.0f;
    float sz = sqrtf(fmaxf(0.0f, 1.0f - cz * cz));
    float phi = 6.283185307179586f * rng.next_u01_f32();
    q4r X = { a0, sin_th * sz * cosf(phi), sin_th * sz * sinf(phi), sin_th * cz };
    return X;
#else
    double a0;
    if (k < 1e-12) {
        a0 = 2.0 * rng.next_u01() - 1.0;
    } else {
        double lambda = 0.0;
        for (int tries = 0; tries < 10000; tries++) {
            double r1 = rng.next_u01();
            double r2 = rng.next_u01();
            double r3 = rng.next_u01();
            double c = cos(2.0 * M_PI * r2);
            lambda = -(log(r1) + c * c * log(r3)) / (2.0 * k);
            if (lambda > 1.0) continue;
            double r4 = rng.next_u01();
            if (r4 * r4 <= 1.0 - lambda) break;
        }
        a0 = 1.0 - 2.0 * lambda;
        if (a0 < -1.0) a0 = -1.0;
        if (a0 >  1.0) a0 =  1.0;
    }
    double sin_th = sqrt(fmax(0.0, 1.0 - a0 * a0));
    double cz = 2.0 * rng.next_u01() - 1.0;
    double sz = sqrt(fmax(0.0, 1.0 - cz * cz));
    double phi = 2.0 * M_PI * rng.next_u01();
    q4r X = { a0, sin_th * sz * cos(phi), sin_th * sz * sin(phi), sin_th * cz };
    return X;
#endif
}

__device__ static __forceinline__ m3 compute_staple_4d(
    const cpx * __restrict__ U, const Lat &L, int c[4], int mu)
{
    m3 V = m3_zero();
    int s_x = lat_site(L, c[0], c[1], c[2], c[3]);
    int s_xpmu = neighbor_fwd(L, c, mu);
    int c_xpmu[4] = {c[0], c[1], c[2], c[3]};
    int lim_mu = (mu == 3) ? L.LT : L.LS;
    c_xpmu[mu] = (c_xpmu[mu] + 1 == lim_mu) ? 0 : c_xpmu[mu] + 1;

    for (int nu = 0; nu < 4; nu++) {
        if (nu == mu) continue;
        int s_xpnu = neighbor_fwd(L, c, nu);
        m3 t1 = m3_mul_dag(load_link(U, L.VOL, s_xpmu, nu), load_link(U, L.VOL, s_xpnu, mu));
        m3 sf = m3_mul_dag(t1, load_link(U, L.VOL, s_x, nu));
        V = m3_add(V, sf);

        int s_xmnu   = neighbor_bwd(L, c, nu);
        int s_xpmmnu = neighbor_bwd(L, c_xpmu, nu);
        m3 t2 = m3_dag_mul(load_link(U, L.VOL, s_xpmmnu, nu), m3_dag(load_link(U, L.VOL, s_xmnu, mu)));
        m3 sb = m3_mul(t2, load_link(U, L.VOL, s_xmnu, nu));
        V = m3_add(V, sb);
    }
    return V;
}

/* =========================================================================
 * CUDA Kernels
 * ========================================================================= */
__global__ void cold_start_kernel(cpx *U, int VOL) {
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= VOL) return;
    m3 I = m3_unit();
    for (int mu = 0; mu < 4; mu++) store_link(U, VOL, s, mu, I);
}

__global__ void hot_start_kernel(cpx *U, int VOL, uint64_t seed) {
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= VOL) return;
    PhiloxStream rng;
    rng.init(seed, (uint32_t)s, 0x13579BDFu);
    const int P[3] = {0, 1, 0};
    const int Q[3] = {1, 2, 2};
    for (int mu = 0; mu < 4; mu++) {
        m3 M = m3_unit();
        for (int sg = 0; sg < 3; sg++) {
            q4r R = kp_sample_su2((real)0.0, rng);
            left_mul_su2_sub(M, P[sg], Q[sg], R);
        }
        store_link(U, VOL, s, mu, su3_reunit(M));
    }
}

__global__ void heatbath_su3_kernel(
    cpx *U, Lat L, int mu, int parity, real beta, uint64_t seed, uint32_t sweep_tag)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= (L.VOL >> 1)) return;
    int c[4];
    int s = cb_site(L, tid, parity, c);

    PhiloxStream rng;
    rng.init(seed, (uint32_t)s, (sweep_tag << 3) | (uint32_t)(mu * 2 + parity));

    m3 V = compute_staple_4d(U, L, c, mu);
    m3 Ul = load_link(U, L.VOL, s, mu);
    m3 W = m3_mul(Ul, V);

    const int P[3] = {0, 1, 0};
    const int Q[3] = {1, 2, 2};
    for (int sg = 0; sg < 3; sg++) {
        q4r a = extract_su2_sub(W, P[sg], Q[sg]);
        real d2 = a.a * a.a + a.b * a.b + a.c * a.c + a.d * a.d;
        q4r R;
        if (d2 > (real)1e-24) {
            real inv = inv_sqrt_real(d2);
            real d = d2 * inv;
            q4r ahat_dag = { a.a * inv, -a.b * inv, -a.c * inv, -a.d * inv };
            real k = ((real)(2.0 / 3.0)) * beta * d;
            q4r X = kp_sample_su2(k, rng);
            R = q4r_mul(X, ahat_dag);
        } else {
            R = kp_sample_su2((real)0.0, rng);
        }
        left_mul_su2_sub(Ul, P[sg], Q[sg], R);
        left_mul_su2_sub(W,  P[sg], Q[sg], R);
    }
    store_link(U, L.VOL, s, mu, su3_reunit(Ul));
}

__global__ void overrelax_su3_kernel(cpx *U, Lat L, int mu, int parity) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= (L.VOL >> 1)) return;
    int c[4];
    int s = cb_site(L, tid, parity, c);

    m3 V = compute_staple_4d(U, L, c, mu);
    m3 Ul = load_link(U, L.VOL, s, mu);
    m3 W = m3_mul(Ul, V);

    const int P[3] = {0, 1, 0};
    const int Q[3] = {1, 2, 2};
    for (int sg = 0; sg < 3; sg++) {
        q4r a = extract_su2_sub(W, P[sg], Q[sg]);
        real d2 = a.a * a.a + a.b * a.b + a.c * a.c + a.d * a.d;
        if (d2 > (real)1e-24) {
            real inv = inv_sqrt_real(d2);
            q4r ahat_dag = { a.a * inv, -a.b * inv, -a.c * inv, -a.d * inv };
            q4r R = q4r_mul(ahat_dag, ahat_dag);
            left_mul_su2_sub(Ul, P[sg], Q[sg], R);
            left_mul_su2_sub(W,  P[sg], Q[sg], R);
        }
    }
    store_link(U, L.VOL, s, mu, su3_reunit(Ul));
}

__device__ static __forceinline__ int shift_pbc(int x, int delta, int L) {
    int r = x + delta;
    if (r >= L) r -= L;
    else if (r < 0) r += L;
    return r;
}

__device__ static __forceinline__ int lat_shift3(const Lat &L, const int c[4], int ax1, int d1, int ax2, int d2) {
    int p[3] = {c[0], c[1], c[2]};
    if (d1 != 0) p[ax1] = shift_pbc(p[ax1], d1, L.LS);
    if (d2 != 0) p[ax2] = shift_pbc(p[ax2], d2, L.LS);
    return lat_site(L, p[0], p[1], p[2], c[3]);
}

/* Strictly 3D spatial APE smearing on stride-d superlinks (d = 1, 2, 4, 8).
 * Temporal links (mu = 3) are copied untouched; never crosses time slices. */
__global__ void ape_smear_3d_stride_su3_kernel(
    const cpx * __restrict__ src, cpx * __restrict__ dst, Lat L, real alpha, int d)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= L.VOL) return;
    int c[4];
    site_coords(L, s, c);

    store_link(dst, L.VOL, s, 3, load_link(src, L.VOL, s, 3));

    for (int i = 0; i < 3; i++) {
        m3 S = m3_zero();
        int s_xpi = lat_shift3(L, c, i, d, 0, 0);
        for (int j = 0; j < 3; j++) {
            if (j == i) continue;
            int s_xpj = lat_shift3(L, c, j, d, 0, 0);
            m3 sf = m3_mul_dag(m3_mul(load_link(src, L.VOL, s, j), load_link(src, L.VOL, s_xpj, i)),
                               load_link(src, L.VOL, s_xpi, j));
            S = m3_add(S, sf);

            int s_xmj   = lat_shift3(L, c, j, -d, 0, 0);
            int s_xpimj = lat_shift3(L, c, i,  d, j, -d);
            m3 sb = m3_mul(m3_dag_mul(load_link(src, L.VOL, s_xmj, j), load_link(src, L.VOL, s_xmj, i)),
                           load_link(src, L.VOL, s_xpimj, j));
            S = m3_add(S, sb);
        }
        m3 M = m3_scale_add(load_link(src, L.VOL, s, i), alpha, S);
        store_link(dst, L.VOL, s, i, su3_proj(M));
    }
}

/* Strictly 3D recursive Teper spatial blocking: stride d -> stride 2*d.
 * Translation-invariant overlapping superlinks at every site preserve exact O_h symmetry
 * and exact gauge covariance U_i^{(2d)}(x) -> g(x) U_i^{(2d)}(x) g(x + 2d*i_hat)^dag. */
__global__ void teper_block_3d_su3_kernel(
    const cpx * __restrict__ src, cpx * __restrict__ dst, Lat L, real alpha_blk, int d)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= L.VOL) return;
    int c[4];
    site_coords(L, s, c);

    store_link(dst, L.VOL, s, 3, load_link(src, L.VOL, s, 3));

    int d2 = 2 * d;
    for (int i = 0; i < 3; i++) {
        int s_xpi  = lat_shift3(L, c, i,  d, 0, 0);
        int s_xp2i = lat_shift3(L, c, i, d2, 0, 0);
        m3 D = m3_mul(load_link(src, L.VOL, s, i), load_link(src, L.VOL, s_xpi, i));

        m3 S = m3_zero();
        for (int j = 0; j < 3; j++) {
            if (j == i) continue;
            int s_xpj    = lat_shift3(L, c, j,  d, 0, 0);
            int s_xpj_pi = lat_shift3(L, c, j,  d, i, d);
            m3 sf = m3_mul(load_link(src, L.VOL, s, j), load_link(src, L.VOL, s_xpj, i));
            sf = m3_mul(sf, load_link(src, L.VOL, s_xpj_pi, i));
            sf = m3_mul_dag(sf, load_link(src, L.VOL, s_xp2i, j));
            S = m3_add(S, sf);

            int s_xmj     = lat_shift3(L, c, j, -d, 0,  0);
            int s_xmj_pi  = lat_shift3(L, c, j, -d, i,  d);
            int s_xmj_p2i = lat_shift3(L, c, j, -d, i, d2);
            m3 sb = m3_dag_mul(load_link(src, L.VOL, s_xmj, j), load_link(src, L.VOL, s_xmj, i));
            sb = m3_mul(sb, load_link(src, L.VOL, s_xmj_pi, i));
            sb = m3_mul(sb, load_link(src, L.VOL, s_xmj_p2i, j));
            S = m3_add(S, sb);
        }
        m3 M = m3_scale_add(D, alpha_blk, S);
        store_link(dst, L.VOL, s, i, su3_proj(M));
    }
}

__device__ static __forceinline__ double warp_reduce_sum(double v) {
    for (int off = 16; off > 0; off >>= 1)
        v += __shfl_down_sync(0xffffffffu, v, off);
    return v;
}

__global__ void plaquette_su3_kernel(const cpx * __restrict__ U, Lat L, double *d_out) {
    __shared__ double smem[32];
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    int lane = threadIdx.x & 31, wid = threadIdx.x >> 5;
    int nwarps = (blockDim.x + 31) >> 5;

    double loc = 0.0;
    if (s < L.VOL) {
        int c[4];
        site_coords(L, s, c);
        for (int mu = 0; mu < 4; mu++) {
            int s_pmu = neighbor_fwd(L, c, mu);
            m3 Umu = load_link(U, L.VOL, s, mu);
            for (int nu = mu + 1; nu < 4; nu++) {
                int s_pnu = neighbor_fwd(L, c, nu);
                m3 A = m3_mul(Umu, load_link(U, L.VOL, s_pmu, nu));
                m3 B = m3_mul(load_link(U, L.VOL, s, nu), load_link(U, L.VOL, s_pnu, mu));
                loc += m3_retr3_mul_dag(A, B);
            }
        }
    }
    double v = warp_reduce_sum(loc);
    if (lane == 0) smem[wid] = v;
    __syncthreads();
    if (wid == 0) {
        double b = (lane < nwarps) ? smem[lane] : 0.0;
        b = warp_reduce_sum(b);
        if (lane == 0) atomicAdd(d_out, b);
    }
}

/* =========================================================================
 * Spatial Glueball Operators & Torelon on Stride-d Superlinks (NCH = 21)
 * ========================================================================= */
__device__ static __forceinline__ m3 walk_leg_stride_su3(
    const cpx * __restrict__ U, const Lat &L, m3 A, int c[3], int t0, int ax, int sg, int len, int stride)
{
    if (sg > 0) {
        for (int i = 0; i < len; i++) {
            int s = lat_site(L, c[0], c[1], c[2], t0);
            A = m3_mul(A, load_link(U, L.VOL, s, ax));
            c[ax] = shift_pbc(c[ax], stride, L.LS);
        }
    } else {
        for (int i = 0; i < len; i++) {
            c[ax] = shift_pbc(c[ax], -stride, L.LS);
            int s = lat_site(L, c[0], c[1], c[2], t0);
            A = m3_mul_dag(A, load_link(U, L.VOL, s, ax));
        }
    }
    return A;
}

__device__ static __forceinline__ double dev_rect_stride_su3(
    const cpx * __restrict__ U, const Lat &L, int x0, int y0, int z0, int t0,
    int ax1, int ax2, int l1, int l2, int stride)
{
    int c[3] = {x0, y0, z0};
    m3 A = m3_unit();
    A = walk_leg_stride_su3(U, L, A, c, t0, ax1, +1, l1, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, ax2, +1, l2, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, ax1, -1, l1, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, ax2, -1, l2, stride);
    return m3_retr3(A);
}

__device__ static __forceinline__ double dev_chair_stride_su3(
    const cpx * __restrict__ U, const Lat &L, int x0, int y0, int z0, int t0,
    int sy, int sz, int len, int stride)
{
    int c[3] = {x0, y0, z0};
    m3 A = m3_unit();
    A = walk_leg_stride_su3(U, L, A, c, t0, 0, +1,  len, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, 1,  sy, len, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, 2,  sz, len, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, 0, -1,  len, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, 1, -sy, len, stride);
    A = walk_leg_stride_su3(U, L, A, c, t0, 2, -sz, len, stride);
    return m3_retr3(A);
}

/* ch 0..2: A1++ (1x1, 2x2, sym 1x2); ch 3..5: E1++; ch 6..8: E2++ */
__global__ void measure_ops_planar_su3_kernel(
    const cpx * __restrict__ U, Lat L, int lv, int stride, int NOPS, double *d_ops)
{
    __shared__ double smem[9 * 32];
    int t  = blockIdx.y;
    int s3 = blockIdx.x * blockDim.x + threadIdx.x;
    int lane = threadIdx.x & 31, wid = threadIdx.x >> 5;
    int nwarps = (blockDim.x + 31) >> 5;

    double loc[9];
    #pragma unroll
    for (int k = 0; k < 9; k++) loc[k] = 0.0;

    if (s3 < L.VOLS) {
        int tmp = s3;
        int x = tmp % L.LS; tmp /= L.LS;
        int y = tmp % L.LS;
        int z = tmp / L.LS;

        const double INV_SQRT2 = 0.70710678118654752440;
        const double INV_SQRT6 = 0.40824829046386301637;

        for (int sh = 0; sh < 3; sh++) {
            double pxy, pxz, pyz;
            if (sh < 2) {
                int sz = sh + 1;
                pxy = dev_rect_stride_su3(U, L, x, y, z, t, 0, 1, sz, sz, stride);
                pxz = dev_rect_stride_su3(U, L, x, y, z, t, 0, 2, sz, sz, stride);
                pyz = dev_rect_stride_su3(U, L, x, y, z, t, 1, 2, sz, sz, stride);
            } else {
                pxy = 0.5 * (dev_rect_stride_su3(U, L, x, y, z, t, 0, 1, 1, 2, stride)
                           + dev_rect_stride_su3(U, L, x, y, z, t, 0, 1, 2, 1, stride));
                pxz = 0.5 * (dev_rect_stride_su3(U, L, x, y, z, t, 0, 2, 1, 2, stride)
                           + dev_rect_stride_su3(U, L, x, y, z, t, 0, 2, 2, 1, stride));
                pyz = 0.5 * (dev_rect_stride_su3(U, L, x, y, z, t, 1, 2, 1, 2, stride)
                           + dev_rect_stride_su3(U, L, x, y, z, t, 1, 2, 2, 1, stride));
            }
            loc[0 + sh] = (pxy + pxz + pyz) * (1.0 / 3.0);
            loc[3 + sh] = (pxy - pxz) * INV_SQRT2;
            loc[6 + sh] = (pxy + pxz - 2.0 * pyz) * INV_SQRT6;
        }
    }

    for (int ch = 0; ch < 9; ch++) {
        double v = warp_reduce_sum(loc[ch]);
        if (lane == 0) smem[ch * 32 + wid] = v;
    }
    __syncthreads();
    if (wid == 0) {
        int out_base = t * NOPS + lv * NCH;
        for (int ch = 0; ch < 9; ch++) {
            double v = (lane < nwarps) ? smem[ch * 32 + lane] : 0.0;
            v = warp_reduce_sum(v);
            if (lane == 0) atomicAdd(&d_ops[out_base + ch], v);
        }
    }
}

/* ch 9..14: T2++ (l=1 and l=2 6-link spatial chairs at level stride d) */
__global__ void measure_ops_chairs_su3_kernel(
    const cpx * __restrict__ U, Lat L, int lv, int stride, int NOPS, double *d_ops)
{
    __shared__ double smem[6 * 32];
    int t  = blockIdx.y;
    int s3 = blockIdx.x * blockDim.x + threadIdx.x;
    int lane = threadIdx.x & 31, wid = threadIdx.x >> 5;
    int nwarps = (blockDim.x + 31) >> 5;

    double loc[6];
    #pragma unroll
    for (int k = 0; k < 6; k++) loc[k] = 0.0;

    if (s3 < L.VOLS) {
        int tmp = s3;
        int x = tmp % L.LS; tmp /= L.LS;
        int y = tmp % L.LS;
        int z = tmp / L.LS;

        for (int sc = 0; sc < 2; sc++) {
            int len = sc + 1;
            double h0 = dev_chair_stride_su3(U, L, x, y, z, t, +1, +1, len, stride);
            double h1 = dev_chair_stride_su3(U, L, x, y, z, t, +1, -1, len, stride);
            double h2 = dev_chair_stride_su3(U, L, x, y, z, t, -1, +1, len, stride);
            double h3 = dev_chair_stride_su3(U, L, x, y, z, t, -1, -1, len, stride);
            int base = sc * 3;
            loc[base + 0] = -0.25 * (h0 + h1 - h2 - h3);
            loc[base + 1] =  0.25 * (h0 - h1 + h2 - h3);
            loc[base + 2] = -0.25 * (h0 - h1 - h2 + h3);
        }
    }

    for (int ch = 0; ch < 6; ch++) {
        double v = warp_reduce_sum(loc[ch]);
        if (lane == 0) smem[ch * 32 + wid] = v;
    }
    __syncthreads();
    if (wid == 0) {
        int out_base = t * NOPS + lv * NCH + 9;
        for (int ch = 0; ch < 6; ch++) {
            double v = (lane < nwarps) ? smem[ch * 32 + lane] : 0.0;
            v = warp_reduce_sum(v);
            if (lane == 0) atomicAdd(&d_ops[out_base + ch], v);
        }
    }
}

/* ch 15..20: Fundamental spatial torelon Re/Im P_x, Re/Im P_y, Re/Im P_z.
 * Averages over all d winding cosets and all Ls^2 transverse coordinates; requires Ls % d == 0. */
__global__ void measure_torelon_su3_kernel(
    const cpx * __restrict__ U, Lat L, int lv, int stride, int NOPS, double *d_ops)
{
    __shared__ double smem[6 * 32];
    int t   = blockIdx.y;
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int lane = threadIdx.x & 31, wid = threadIdx.x >> 5;
    int nwarps = (blockDim.x + 31) >> 5;

    int nsteps = L.LS / stride;
    int nloops = stride * L.LS * L.LS;
    double loc[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    if (idx < nloops) {
        int tmp = idx;
        int c0 = tmp % stride; tmp /= stride;
        int p1 = tmp % L.LS;
        int p2 = tmp / L.LS;
        double w = (double)nsteps;

        {
            m3 A = m3_unit();
            int x = c0;
            for (int k = 0; k < nsteps; k++) {
                A = m3_mul(A, load_link(U, L.VOL, lat_site(L, x, p1, p2, t), 0));
                x += stride;
            }
            loc[0] = w * ((double)A.re[0] + (double)A.re[4] + (double)A.re[8]) * (1.0 / 3.0);
            loc[1] = w * ((double)A.im[0] + (double)A.im[4] + (double)A.im[8]) * (1.0 / 3.0);
        }
        {
            m3 A = m3_unit();
            int y = c0;
            for (int k = 0; k < nsteps; k++) {
                A = m3_mul(A, load_link(U, L.VOL, lat_site(L, p1, y, p2, t), 1));
                y += stride;
            }
            loc[2] = w * ((double)A.re[0] + (double)A.re[4] + (double)A.re[8]) * (1.0 / 3.0);
            loc[3] = w * ((double)A.im[0] + (double)A.im[4] + (double)A.im[8]) * (1.0 / 3.0);
        }
        {
            m3 A = m3_unit();
            int z = c0;
            for (int k = 0; k < nsteps; k++) {
                A = m3_mul(A, load_link(U, L.VOL, lat_site(L, p1, p2, z, t), 2));
                z += stride;
            }
            loc[4] = w * ((double)A.re[0] + (double)A.re[4] + (double)A.re[8]) * (1.0 / 3.0);
            loc[5] = w * ((double)A.im[0] + (double)A.im[4] + (double)A.im[8]) * (1.0 / 3.0);
        }
    }

    for (int ch = 0; ch < 6; ch++) {
        double v = warp_reduce_sum(loc[ch]);
        if (lane == 0) smem[ch * 32 + wid] = v;
    }
    __syncthreads();
    if (wid == 0) {
        int out_base = t * NOPS + lv * NCH + 15;
        for (int ch = 0; ch < 6; ch++) {
            double v = (lane < nwarps) ? smem[ch * 32 + lane] : 0.0;
            v = warp_reduce_sum(v);
            if (lane == 0) atomicAdd(&d_ops[out_base + ch], v);
        }
    }
}

/* =========================================================================
 * O(NW) Temporal-Line-Marching Wilson Loops W(R, T)
 * ========================================================================= */
__global__ void init_tline_su3_kernel(cpx *Tcur, int VOL) {
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s < VOL) store_mat1(Tcur, VOL, s, m3_unit());
}

__global__ void step_tline_su3_kernel(const cpx * __restrict__ U, cpx *Tcur, Lat L, int tlen) {
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= L.VOL) return;
    int c[4];
    site_coords(L, s, c);
    int tn = (c[3] + tlen - 1) % L.LT;
    int sn = lat_site(L, c[0], c[1], c[2], tn);
    m3 A = m3_mul(load_mat1(Tcur, L.VOL, s), load_link(U, L.VOL, sn, 3));
    store_mat1(Tcur, L.VOL, s, A);
}

__global__ void accum_wloop_t_su3_kernel(
    const cpx * __restrict__ Us, const cpx * __restrict__ Tcur, Lat L, int tlen, double *d_W)
{
    __shared__ double smem[NW * 32];
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    int lane = threadIdx.x & 31, wid = threadIdx.x >> 5;
    int nwarps = (blockDim.x + 31) >> 5;

    double loc[NW];
    #pragma unroll
    for (int k = 0; k < NW; k++) loc[k] = 0.0;

    if (s < L.VOL) {
        int c[4];
        site_coords(L, s, c);
        int t_top = (c[3] + tlen) % L.LT;
        m3 T_left = load_mat1(Tcur, L.VOL, s);

        for (int dir = 0; dir < 3; dir++) {
            m3 S_bot = m3_unit();
            m3 S_top = m3_unit();
            int cb[3] = {c[0], c[1], c[2]};
            for (int rr = 0; rr < NW; rr++) {
                int s_bot = lat_site(L, cb[0], cb[1], cb[2], c[3]);
                int s_top = lat_site(L, cb[0], cb[1], cb[2], t_top);
                S_bot = m3_mul(S_bot, load_link(Us, L.VOL, s_bot, dir));
                S_top = m3_mul(S_top, load_link(Us, L.VOL, s_top, dir));
                cb[dir]++; if (cb[dir] == L.LS) cb[dir] = 0;
                int s_right = lat_site(L, cb[0], cb[1], cb[2], c[3]);
                m3 A = m3_mul(S_bot, load_mat1(Tcur, L.VOL, s_right));
                m3 B = m3_mul(T_left, S_top);
                loc[rr] += m3_retr3_mul_dag(A, B);
            }
        }
    }

    for (int rr = 0; rr < NW; rr++) {
        double v = warp_reduce_sum(loc[rr]);
        if (lane == 0) smem[rr * 32 + wid] = v;
    }
    __syncthreads();
    if (wid == 0) {
        for (int rr = 0; rr < NW; rr++) {
            double v = (lane < nwarps) ? smem[rr * 32 + lane] : 0.0;
            v = warp_reduce_sum(v);
            if (lane == 0) atomicAdd(&d_W[rr * NW + (tlen - 1)], v);
        }
    }
}

/* =========================================================================
 * Device Buffers & Host Wrappers
 * ========================================================================= */
static Lat g_L;
static cpx *d_U = NULL, *d_S1 = NULL, *d_S2 = NULL, *d_Tcur = NULL;
static double *d_plaq = NULL, *d_ops = NULL, *d_W = NULL;
static int g_NOPS = 0;

static void gpu_alloc(int Ls, int Lt, int nlev) {
    if ((Ls & 3) != 0) { fprintf(stderr, "Error: Ls must be a multiple of 4 (got %d)\n", Ls); exit(1); }
    g_L.LS = Ls; g_L.LT = Lt;
    g_L.VOLS = Ls * Ls * Ls;
    g_L.VOL  = g_L.VOLS * Lt;
    g_NOPS   = nlev * NCH;
    size_t gbytes = sizeof(cpx) * 36ULL * (size_t)g_L.VOL;
    CUDA_CHECK(cudaMalloc(&d_U,    gbytes));
    CUDA_CHECK(cudaMalloc(&d_S1,   gbytes));
    CUDA_CHECK(cudaMalloc(&d_S2,   gbytes));
    CUDA_CHECK(cudaMalloc(&d_Tcur, sizeof(cpx) * 9ULL * (size_t)g_L.VOL));
    CUDA_CHECK(cudaMalloc(&d_plaq, sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_ops,  sizeof(double) * (size_t)(Lt * g_NOPS)));
    CUDA_CHECK(cudaMalloc(&d_W,    sizeof(double) * (size_t)(NW * NW)));
}

static void gpu_free() {
    cudaFree(d_U); cudaFree(d_S1); cudaFree(d_S2); cudaFree(d_Tcur);
    cudaFree(d_plaq); cudaFree(d_ops); cudaFree(d_W);
    d_U = d_S1 = d_S2 = d_Tcur = NULL;
}

static void gpu_sweep(double beta, int nover, uint64_t seed, uint32_t &sweep_ctr) {
    int blk = 128, grd_cb = ((g_L.VOL >> 1) + blk - 1) / blk;
    sweep_ctr++;
    for (int mu = 0; mu < 4; mu++) {
        heatbath_su3_kernel<<<grd_cb, blk>>>(d_U, g_L, mu, 0, (real)beta, seed, sweep_ctr);
        heatbath_su3_kernel<<<grd_cb, blk>>>(d_U, g_L, mu, 1, (real)beta, seed, sweep_ctr);
    }
    for (int o = 0; o < nover; o++) {
        for (int mu = 0; mu < 4; mu++) {
            overrelax_su3_kernel<<<grd_cb, blk>>>(d_U, g_L, mu, 0);
            overrelax_su3_kernel<<<grd_cb, blk>>>(d_U, g_L, mu, 1);
        }
    }
}

static double gpu_plaquette(const cpx *Udev) {
    int blk = 256, grd = (g_L.VOL + blk - 1) / blk;
    CUDA_CHECK(cudaMemset(d_plaq, 0, sizeof(double)));
    plaquette_su3_kernel<<<grd, blk>>>(Udev, g_L, d_plaq);
    double h = 0.0;
    CUDA_CHECK(cudaMemcpy(&h, d_plaq, sizeof(double), cudaMemcpyDeviceToHost));
    return h / (6.0 * (double)g_L.VOL);
}

static void gpu_measure_ops_level(const cpx *Udev, int lv, int stride) {
    int blk = 128;
    dim3 grd((g_L.VOLS + blk - 1) / blk, g_L.LT);
    measure_ops_planar_su3_kernel<<<grd, blk>>>(Udev, g_L, lv, stride, g_NOPS, d_ops);
    measure_ops_chairs_su3_kernel<<<grd, blk>>>(Udev, g_L, lv, stride, g_NOPS, d_ops);
    if (g_L.LS % stride == 0) {
        int nloops = stride * g_L.LS * g_L.LS;
        dim3 grd_t((nloops + blk - 1) / blk, g_L.LT);
        measure_torelon_su3_kernel<<<grd_t, blk>>>(Udev, g_L, lv, stride, g_NOPS, d_ops);
    }
}

/* 8-level multi-scale 3D APE + recursive 3D Teper blocking schedule:
 *   lv 0..3 : stride d = 1 (0, 1, 2, 3 * nsmear 3D APE steps)
 *   lv 4    : stride d = 2 (Teper block 1 from lv 3)
 *   lv 5    : stride d = 2 (+ 2 stride-2 3D APE steps)
 *   lv 6    : stride d = 4 (Teper block 2 from lv 5)
 *   lv 7    : stride d = 8 if Ls >= 24 (Teper block 3 after 2 stride-4 APE steps),
 *             else stride d = 4 (+ 2 stride-4 3D APE steps) */
static void gpu_measure_all_ops(int nlev, int nsmear, real alpha, real alpha_blk, double *h_ops) {
    int blk = 128, grd = (g_L.VOL + blk - 1) / blk;
    size_t gbytes = sizeof(cpx) * 36ULL * (size_t)g_L.VOL;
    CUDA_CHECK(cudaMemset(d_ops, 0, sizeof(double) * (size_t)(g_L.LT * g_NOPS)));
    CUDA_CHECK(cudaMemcpy(d_S1, d_U, gbytes, cudaMemcpyDeviceToDevice));
    cpx *cur = d_S1, *nxt = d_S2;

    int stride = 1;
    for (int lv = 0; lv < nlev; lv++) {
        if (lv >= 1 && lv <= 3) {
            for (int k = 0; k < nsmear; k++) {
                ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha, 1);
                cpx *tmp = cur; cur = nxt; nxt = tmp;
            }
            stride = 1;
        } else if (lv == 4) {
            teper_block_3d_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha_blk, 1);
            cpx *tmp = cur; cur = nxt; nxt = tmp;
            stride = 2;
        } else if (lv == 5) {
            for (int k = 0; k < 2; k++) {
                ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha, 2);
                cpx *tmp = cur; cur = nxt; nxt = tmp;
            }
            stride = 2;
        } else if (lv == 6) {
            teper_block_3d_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha_blk, 2);
            cpx *tmp = cur; cur = nxt; nxt = tmp;
            stride = 4;
        } else if (lv == 7) {
            for (int k = 0; k < 2; k++) {
                ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha, 4);
                cpx *tmp = cur; cur = nxt; nxt = tmp;
            }
            if (g_L.LS >= 24) {
                teper_block_3d_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha_blk, 4);
                cpx *tmp = cur; cur = nxt; nxt = tmp;
                stride = 8;
            } else {
                stride = 4;
            }
        } else if (lv > 7) {
            for (int k = 0; k < 2; k++) {
                ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, alpha, stride);
                cpx *tmp = cur; cur = nxt; nxt = tmp;
            }
        }
        gpu_measure_ops_level(cur, lv, stride);
    }
    CUDA_CHECK(cudaMemcpy(h_ops, d_ops, sizeof(double) * (size_t)(g_L.LT * g_NOPS),
                          cudaMemcpyDeviceToHost));
    double inv_vs = 1.0 / (double)g_L.VOLS;
    for (int i = 0; i < g_L.LT * g_NOPS; i++) h_ops[i] *= inv_vs;
}

static void gpu_measure_potential(const cpx *Us, double W[NW][NW]) {
    int blk = 128, grd = (g_L.VOL + blk - 1) / blk;
    CUDA_CHECK(cudaMemset(d_W, 0, sizeof(double) * (size_t)(NW * NW)));
    init_tline_su3_kernel<<<grd, blk>>>(d_Tcur, g_L.VOL);
    for (int tlen = 1; tlen <= NW; tlen++) {
        step_tline_su3_kernel<<<grd, blk>>>(d_U, d_Tcur, g_L, tlen);
        accum_wloop_t_su3_kernel<<<grd, blk>>>(Us, d_Tcur, g_L, tlen, d_W);
    }
    CUDA_CHECK(cudaMemcpy(W, d_W, sizeof(double) * (size_t)(NW * NW), cudaMemcpyDeviceToHost));
    double norm = 1.0 / (3.0 * (double)g_L.VOL);
    for (int r = 0; r < NW; r++)
        for (int t = 0; t < NW; t++)
            W[r][t] *= norm;
}

/* =========================================================================
 * Built-in 9-Part Self-Test (APE + Recursive Teper Blocking + Torelon + Z_3)
 * ========================================================================= */
static int run_selftest() {
    printf("=== su3_v2_cuda SELFTEST (%s) ===\n", REAL_NAME);
    int Ls = 8, Lt = 8, nlev = 8;
    gpu_alloc(Ls, Lt, nlev);
    int VOL = g_L.VOL;
    size_t gbytes = sizeof(cpx) * 36ULL * (size_t)VOL;
    int blk = 128, grd = (VOL + blk - 1) / blk;
    int grd_cb = ((VOL >> 1) + blk - 1) / blk;
    int pass = 1;
    double tol = (sizeof(real) == 8) ? 1e-13 : 5e-6;

    /* 1. Thermalize at beta=6.0 */
    hot_start_kernel<<<grd, blk>>>(d_U, VOL, 123456ULL);
    uint32_t sw = 0;
    for (int i = 0; i < 80; i++) gpu_sweep(6.0, 4, 123456ULL, sw);
    double p_th = gpu_plaquette(d_U);
    int ok1 = (p_th > 0.56 && p_th < 0.62);
    printf("1. thermalized beta=6.0   : plaq = %.5f (ref ~0.5937)  %s\n", p_th, ok1 ? "PASS" : "FAIL");
    pass &= ok1;

    /* 2. Exact microcanonical overrelaxation */
    double p_before = gpu_plaquette(d_U);
    for (int mu = 0; mu < 4; mu++) {
        overrelax_su3_kernel<<<grd_cb, blk>>>(d_U, g_L, mu, 0);
        overrelax_su3_kernel<<<grd_cb, blk>>>(d_U, g_L, mu, 1);
    }
    double p_after = gpu_plaquette(d_U);
    double dp_or = fabs(p_after - p_before);
    int ok2 = (dp_or < tol);
    printf("2. OR action invariance   : |dPlaq| = %.2e  %s\n", dp_or, ok2 ? "PASS" : "FAIL");
    pass &= ok2;

    cpx *hU  = (cpx *)malloc(gbytes);
    cpx *hU2 = (cpx *)malloc(gbytes);
    double *ops1 = (double *)malloc(sizeof(double) * Lt * g_NOPS);
    double *ops2 = (double *)malloc(sizeof(double) * Lt * g_NOPS);
    CUDA_CHECK(cudaMemcpy(hU, d_U, gbytes, cudaMemcpyDeviceToHost));

    /* 3. Unitarity & det=+1 */
    double max_uerr = 0.0, max_derr = 0.0;
    for (int mu = 0; mu < 4; mu++) {
        for (int s = 0; s < VOL; s++) {
            m3 M = load_link(hU, VOL, s, mu);
            m3 ud = m3_mul_dag(M, M);
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++) {
                    double er = fabs((double)ud.re[r * 3 + c] - (r == c ? 1.0 : 0.0));
                    double ei = fabs((double)ud.im[r * 3 + c]);
                    if (er > max_uerr) max_uerr = er;
                    if (ei > max_uerr) max_uerr = ei;
                }
            double dr = 0.0, di = 0.0;
            for (int c = 0; c < 3; c++) {
                int a = (c + 1) % 3, b = (c + 2) % 3;
                double m1r = (double)M.re[3+a]*(double)M.re[6+b] - (double)M.im[3+a]*(double)M.im[6+b];
                double m1i = (double)M.re[3+a]*(double)M.im[6+b] + (double)M.im[3+a]*(double)M.re[6+b];
                double m2r = (double)M.re[3+b]*(double)M.re[6+a] - (double)M.im[3+b]*(double)M.im[6+a];
                double m2i = (double)M.re[3+b]*(double)M.im[6+a] + (double)M.im[3+b]*(double)M.re[6+a];
                double cr = m1r - m2r, ci = m1i - m2i;
                dr += (double)M.re[c]*cr - (double)M.im[c]*ci;
                di += (double)M.re[c]*ci + (double)M.im[c]*cr;
            }
            double de = hypot(dr - 1.0, di);
            if (de > max_derr) max_derr = de;
        }
    }
    int ok3 = (max_uerr < tol && max_derr < tol);
    printf("3. SU(3) unitarity/det    : max|UU^d-I|=%.2e max|det-1|=%.2e  %s\n",
           max_uerr, max_derr, ok3 ? "PASS" : "FAIL");
    pass &= ok3;

    gpu_measure_all_ops(nlev, 2, (real)0.6, (real)0.5, ops1);

    /* 4. Gauge invariance across ALL 8 levels (APE + Teper d=2, d=4 + Torelon) */
    m3 *gfield = (m3 *)malloc(sizeof(m3) * VOL);
    PhiloxStream hrng;
    const int P3[3] = {0, 1, 0}, Q3[3] = {1, 2, 2};
    for (int s = 0; s < VOL; s++) {
        hrng.init(987654ULL, (uint32_t)s, 42u);
        m3 G = m3_unit();
        for (int sg = 0; sg < 3; sg++) {
            double a0 = 2.0 * hrng.next_u01() - 1.0;
            double st = sqrt(fmax(0.0, 1.0 - a0 * a0));
            double cz = 2.0 * hrng.next_u01() - 1.0;
            double sz = sqrt(fmax(0.0, 1.0 - cz * cz));
            double ph = 2.0 * M_PI * hrng.next_u01();
            q4r R = {(real)a0, (real)(st*sz*cos(ph)), (real)(st*sz*sin(ph)), (real)(st*cz)};
            left_mul_su2_sub(G, P3[sg], Q3[sg], R);
        }
        gfield[s] = su3_reunit(G);
    }
    for (int s = 0; s < VOL; s++) {
        int c[4]; site_coords(g_L, s, c);
        for (int mu = 0; mu < 4; mu++) {
            int sp = neighbor_fwd(g_L, c, mu);
            m3 L0 = load_link(hU, VOL, s, mu);
            store_link(hU2, VOL, s, mu, m3_mul_dag(m3_mul(gfield[s], L0), gfield[sp]));
        }
    }
    CUDA_CHECK(cudaMemcpy(d_U, hU2, gbytes, cudaMemcpyHostToDevice));
    gpu_measure_all_ops(nlev, 2, (real)0.6, (real)0.5, ops2);
    double max_gi = 0.0;
    for (int i = 0; i < Lt * g_NOPS; i++) {
        double d = fabs(ops1[i] - ops2[i]);
        if (d > max_gi) max_gi = d;
    }
    int ok4 = (max_gi < tol * 40.0);
    printf("4. Gauge inv (APE+Teper)  : max|diff| = %.2e  %s\n", max_gi, ok4 ? "PASS" : "FAIL");
    pass &= ok4;
    free(gfield);

    /* 5. Spatial Parity P (glueballs P=+1; torelon Re P=+1, Im P=-1) */
    for (int s = 0; s < VOL; s++) {
        int c[4]; site_coords(g_L, s, c);
        int sp0 = lat_site(g_L, (Ls - c[0]) % Ls, (Ls - c[1]) % Ls, (Ls - c[2]) % Ls, c[3]);
        store_link(hU2, VOL, s, 3, load_link(hU, VOL, sp0, 3));
        for (int i = 0; i < 3; i++) {
            int cp[3] = {(Ls - c[0]) % Ls, (Ls - c[1]) % Ls, (Ls - c[2]) % Ls};
            cp[i] = (cp[i] + Ls - 1) % Ls;
            int src_s = lat_site(g_L, cp[0], cp[1], cp[2], c[3]);
            store_link(hU2, VOL, s, i, m3_dag(load_link(hU, VOL, src_s, i)));
        }
    }
    CUDA_CHECK(cudaMemcpy(d_U, hU2, gbytes, cudaMemcpyHostToDevice));
    gpu_measure_all_ops(nlev, 2, (real)0.6, (real)0.5, ops2);
    double max_p = 0.0;
    for (int t = 0; t < Lt; t++) {
        for (int lv = 0; lv < nlev; lv++) {
            int b = t * g_NOPS + lv * NCH;
            for (int ch = 0; ch < 15; ch++) {
                double d = fabs(ops2[b + ch] - ops1[b + ch]);
                if (d > max_p) max_p = d;
            }
            for (int ax = 0; ax < 3; ax++) {
                double dr = fabs(ops2[b + 15 + 2*ax] - ops1[b + 15 + 2*ax]);
                double di = fabs(ops2[b + 16 + 2*ax] + ops1[b + 16 + 2*ax]);
                if (dr > max_p) max_p = dr;
                if (di > max_p) max_p = di;
            }
        }
    }
    int ok5 = (max_p < tol * 40.0);
    printf("5. Parity P (8lv, 21ch)   : max|diff| = %.2e  %s\n", max_p, ok5 ? "PASS" : "FAIL");
    pass &= ok5;

    /* 6. Reflection x -> -x across all 8 levels */
    for (int s = 0; s < VOL; s++) {
        int c[4]; site_coords(g_L, s, c);
        int xr = (Ls - c[0]) % Ls, xrm1 = (xr + Ls - 1) % Ls;
        store_link(hU2, VOL, s, 0, m3_dag(load_link(hU, VOL, lat_site(g_L, xrm1, c[1], c[2], c[3]), 0)));
        store_link(hU2, VOL, s, 1, load_link(hU, VOL, lat_site(g_L, xr, c[1], c[2], c[3]), 1));
        store_link(hU2, VOL, s, 2, load_link(hU, VOL, lat_site(g_L, xr, c[1], c[2], c[3]), 2));
        store_link(hU2, VOL, s, 3, load_link(hU, VOL, lat_site(g_L, xr, c[1], c[2], c[3]), 3));
    }
    CUDA_CHECK(cudaMemcpy(d_U, hU2, gbytes, cudaMemcpyHostToDevice));
    gpu_measure_all_ops(nlev, 2, (real)0.6, (real)0.5, ops2);
    double max_rx = 0.0;
    for (int t = 0; t < Lt; t++) {
        for (int lv = 0; lv < nlev; lv++) {
            int b = t * g_NOPS + lv * NCH;
            for (int ch = 0; ch < 9; ch++) {
                double d = fabs(ops2[b + ch] - ops1[b + ch]);
                if (d > max_rx) max_rx = d;
            }
            for (int sc = 0; sc < 2; sc++) {
                int tb = b + 9 + sc * 3;
                double d0 = fabs(ops2[tb + 0] + ops1[tb + 0]);
                double d1 = fabs(ops2[tb + 1] + ops1[tb + 1]);
                double d2 = fabs(ops2[tb + 2] - ops1[tb + 2]);
                if (d0 > max_rx) max_rx = d0;
                if (d1 > max_rx) max_rx = d1;
                if (d2 > max_rx) max_rx = d2;
            }
            double dtx_r = fabs(ops2[b + 15] - ops1[b + 15]);
            double dtx_i = fabs(ops2[b + 16] + ops1[b + 16]);
            double dty_r = fabs(ops2[b + 17] - ops1[b + 17]);
            double dty_i = fabs(ops2[b + 18] - ops1[b + 18]);
            double dtz_r = fabs(ops2[b + 19] - ops1[b + 19]);
            double dtz_i = fabs(ops2[b + 20] - ops1[b + 20]);
            double m = fmax(fmax(fmax(dtx_r, dtx_i), fmax(dty_r, dty_i)), fmax(dtz_r, dtz_i));
            if (m > max_rx) max_rx = m;
        }
    }
    int ok6 = (max_rx < tol * 40.0);
    printf("6. Refl x->-x (8lv, 21ch) : max|diff| = %.2e  %s\n", max_rx, ok6 ? "PASS" : "FAIL");
    pass &= ok6;

    /* 7. Axis swap x <-> y across all 8 levels */
    for (int s = 0; s < VOL; s++) {
        int c[4]; site_coords(g_L, s, c);
        int sw_s = lat_site(g_L, c[1], c[0], c[2], c[3]);
        store_link(hU2, VOL, s, 0, load_link(hU, VOL, sw_s, 1));
        store_link(hU2, VOL, s, 1, load_link(hU, VOL, sw_s, 0));
        store_link(hU2, VOL, s, 2, load_link(hU, VOL, sw_s, 2));
        store_link(hU2, VOL, s, 3, load_link(hU, VOL, sw_s, 3));
    }
    CUDA_CHECK(cudaMemcpy(d_U, hU2, gbytes, cudaMemcpyHostToDevice));
    gpu_measure_all_ops(nlev, 2, (real)0.6, (real)0.5, ops2);
    double max_sw = 0.0;
    const double S3H = 0.86602540378443864676;
    for (int t = 0; t < Lt; t++) {
        for (int lv = 0; lv < nlev; lv++) {
            int b = t * g_NOPS + lv * NCH;
            for (int sh = 0; sh < 3; sh++) {
                double dA = fabs(ops2[b + sh] - ops1[b + sh]);
                double e1 = ops1[b + 3 + sh], e2 = ops1[b + 6 + sh];
                double d1 = fabs(ops2[b + 3 + sh] - (0.5 * e1 + S3H * e2));
                double d2 = fabs(ops2[b + 6 + sh] - (S3H * e1 - 0.5 * e2));
                if (dA > max_sw) max_sw = dA;
                if (d1 > max_sw) max_sw = d1;
                if (d2 > max_sw) max_sw = d2;
            }
            for (int sc = 0; sc < 2; sc++) {
                int tb = b + 9 + sc * 3;
                double d0 = fabs(ops2[tb + 0] - ops1[tb + 0]);
                double d1 = fabs(ops2[tb + 1] - ops1[tb + 2]);
                double d2 = fabs(ops2[tb + 2] - ops1[tb + 1]);
                if (d0 > max_sw) max_sw = d0;
                if (d1 > max_sw) max_sw = d1;
                if (d2 > max_sw) max_sw = d2;
            }
            double m = fmax(
                fmax(fabs(ops2[b+15] - ops1[b+17]), fabs(ops2[b+16] - ops1[b+18])),
                fmax(fmax(fabs(ops2[b+17] - ops1[b+15]), fabs(ops2[b+18] - ops1[b+16])),
                     fmax(fabs(ops2[b+19] - ops1[b+19]), fabs(ops2[b+20] - ops1[b+20]))));
            if (m > max_sw) max_sw = m;
        }
    }
    int ok7 = (max_sw < tol * 40.0);
    printf("7. Swap x<->y (8lv, 21ch) : max|diff| = %.2e  %s\n", max_sw, ok7 ? "PASS" : "FAIL");
    pass &= ok7;

    /* 8. Strictly 3D locality through APE + Teper d=1->2->4 blocking */
    CUDA_CHECK(cudaMemcpy(d_S1, hU, gbytes, cudaMemcpyHostToDevice));
    ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(d_S1, d_S2, g_L, (real)0.6, 1);
    teper_block_3d_su3_kernel<<<grd, blk>>>(d_S2, d_S1, g_L, (real)0.5, 1);
    teper_block_3d_su3_kernel<<<grd, blk>>>(d_S1, d_S2, g_L, (real)0.5, 2);
    CUDA_CHECK(cudaMemcpy(hU2, d_S2, gbytes, cudaMemcpyDeviceToHost));

    cpx *hU_pert = (cpx *)malloc(gbytes);
    memcpy(hU_pert, hU, gbytes);
    for (int s = 0; s < g_L.VOLS; s++)
        store_link(hU_pert, VOL, s, 0, m3_unit());
    CUDA_CHECK(cudaMemcpy(d_S1, hU_pert, gbytes, cudaMemcpyHostToDevice));
    ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(d_S1, d_S2, g_L, (real)0.6, 1);
    teper_block_3d_su3_kernel<<<grd, blk>>>(d_S2, d_S1, g_L, (real)0.5, 1);
    teper_block_3d_su3_kernel<<<grd, blk>>>(d_S1, d_S2, g_L, (real)0.5, 2);
    cpx *hU3 = (cpx *)malloc(gbytes);
    CUDA_CHECK(cudaMemcpy(hU3, d_S2, gbytes, cudaMemcpyDeviceToHost));

    double dt_neq0 = 0.0, dmu3 = 0.0, dt0 = 0.0;
    for (int s = 0; s < VOL; s++) {
        int c[4]; site_coords(g_L, s, c);
        for (int mu = 0; mu < 4; mu++) {
            m3 A = load_link(hU2, VOL, s, mu);
            m3 B = load_link(hU3, VOL, s, mu);
            double dm = 0.0;
            for (int k = 0; k < 9; k++) {
                double er = fabs((double)A.re[k] - (double)B.re[k]);
                double ei = fabs((double)A.im[k] - (double)B.im[k]);
                if (er > dm) dm = er;
                if (ei > dm) dm = ei;
            }
            if (mu == 3) { if (dm > dmu3) dmu3 = dm; }
            else if (c[3] != 0) { if (dm > dt_neq0) dt_neq0 = dm; }
            else { if (dm > dt0) dt0 = dm; }
        }
    }
    double rmsE = 0.0, rmsT = 0.0, rmsTor = 0.0;
    for (int t = 0; t < Lt; t++) {
        int b = t * g_NOPS + 6 * NCH;
        rmsE   += ops1[b + 3] * ops1[b + 3] + ops1[b + 6] * ops1[b + 6];
        rmsT   += ops1[b + 9] * ops1[b + 9] + ops1[b + 10] * ops1[b + 10] + ops1[b + 11] * ops1[b + 11];
        rmsTor += ops1[b + 15] * ops1[b + 15] + ops1[b + 16] * ops1[b + 16];
    }
    rmsE = sqrt(rmsE / (2.0 * Lt));
    rmsT = sqrt(rmsT / (3.0 * Lt));
    rmsTor = sqrt(rmsTor / (double)Lt);
    int ok8 = (dt_neq0 == 0.0 && dmu3 == 0.0 && dt0 > 1e-3 && rmsE > 1e-4 && rmsT > 1e-4 && rmsTor > 1e-4);
    printf("8. 3D Teper locality      : t!=0 %.1e mu=3 %.1e rmsE=%.2e rmsT2=%.2e rmsTor=%.2e  %s\n",
           dt_neq0, dmu3, rmsE, rmsT, rmsTor, ok8 ? "PASS" : "FAIL");
    pass &= ok8;

    /* 9. Exact Z_3 center flip on x=0 wall: glueballs & P_y,P_z invariant; P_x -> exp(2pi i/3) P_x */
    memcpy(hU2, hU, gbytes);
    const double zr = -0.5, zi = 0.86602540378443864676;
    for (int s = 0; s < VOL; s++) {
        int c[4]; site_coords(g_L, s, c);
        if (c[0] == 0) {
            m3 L0 = load_link(hU, VOL, s, 0);
            m3 Lz;
            for (int k = 0; k < 9; k++) {
                Lz.re[k] = (real)(zr * (double)L0.re[k] - zi * (double)L0.im[k]);
                Lz.im[k] = (real)(zr * (double)L0.im[k] + zi * (double)L0.re[k]);
            }
            store_link(hU2, VOL, s, 0, Lz);
        }
    }
    CUDA_CHECK(cudaMemcpy(d_U, hU2, gbytes, cudaMemcpyHostToDevice));
    gpu_measure_all_ops(nlev, 2, (real)0.6, (real)0.5, ops2);
    double max_z3_gb = 0.0, max_z3_tor = 0.0;
    for (int t = 0; t < Lt; t++) {
        for (int lv = 0; lv < nlev; lv++) {
            int b = t * g_NOPS + lv * NCH;
            for (int ch = 0; ch < 15; ch++) {
                double d = fabs(ops2[b + ch] - ops1[b + ch]);
                if (d > max_z3_gb) max_z3_gb = d;
            }
            double er_x = zr * ops1[b + 15] - zi * ops1[b + 16];
            double ei_x = zr * ops1[b + 16] + zi * ops1[b + 15];
            double dtx = hypot(ops2[b + 15] - er_x, ops2[b + 16] - ei_x);
            double dty = hypot(ops2[b + 17] - ops1[b + 17], ops2[b + 18] - ops1[b + 18]);
            double dtz = hypot(ops2[b + 19] - ops1[b + 19], ops2[b + 20] - ops1[b + 20]);
            double mt = fmax(dtx, fmax(dty, dtz));
            if (mt > max_z3_tor) max_z3_tor = mt;
        }
    }
    int ok9 = (max_z3_gb < tol * 40.0 && max_z3_tor < tol * 40.0);
    printf("9. Z_3 center (8lv Tor)   : gb=%.2e tor=%.2e  %s\n", max_z3_gb, max_z3_tor, ok9 ? "PASS" : "FAIL");
    pass &= ok9;

    free(hU); free(hU2); free(hU_pert); free(hU3); free(ops1); free(ops2);
    gpu_free();
    printf("%s\n", pass ? "SELFTEST PASS" : "SELFTEST FAIL");
    return pass ? 0 : 1;
}

/* =========================================================================
 * Main Production Driver
 * ========================================================================= */
static double wall_sec() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int main(int argc, char **argv) {
    int Ls = 16, Lt = 32, therm = 500, ncfg = 1000, nskip = 10;
    int nlev = 8, nsmear = 3, nover = 4, cold = 0;
    double beta = 6.0, alpha = 0.6, alpha_blk = 0.5;
    uint64_t seed = 20263001ULL;
    int lsmear[NLSMAX] = {10, 20, 0, 0}, NLS = 2;
    const char *outpath = "su3_out.bin";

    for (int i = 1; i < argc; i++) {
        if      (!strcmp(argv[i], "-selftest")) return run_selftest();
        else if (!strcmp(argv[i], "-Ls") && i+1 < argc) Ls = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-Lt") && i+1 < argc) Lt = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-beta") && i+1 < argc) beta = atof(argv[++i]);
        else if (!strcmp(argv[i], "-therm") && i+1 < argc) therm = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-ncfg") && i+1 < argc) ncfg = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nskip") && i+1 < argc) nskip = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nlev") && i+1 < argc) nlev = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-nsmear") && i+1 < argc) nsmear = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-alpha") && i+1 < argc) alpha = atof(argv[++i]);
        else if (!strcmp(argv[i], "-alpha_blk") && i+1 < argc) alpha_blk = atof(argv[++i]);
        else if (!strcmp(argv[i], "-nover") && i+1 < argc) nover = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-cold")) cold = 1;
        else if (!strcmp(argv[i], "-seed") && i+1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-out") && i+1 < argc) outpath = argv[++i];
        else if (!strcmp(argv[i], "-lsmears") && i+1 < argc) {
            char buf[128]; strncpy(buf, argv[++i], 127); buf[127] = 0;
            NLS = 0;
            for (char *p = strtok(buf, ","); p && NLS < NLSMAX; p = strtok(NULL, ","))
                lsmear[NLS++] = atoi(p);
        }
    }

    gpu_alloc(Ls, Lt, nlev);
    int blk = 128, grd = (g_L.VOL + blk - 1) / blk;
    double t0 = wall_sec();
    if (cold) cold_start_kernel<<<grd, blk>>>(d_U, g_L.VOL);
    else      hot_start_kernel<<<grd, blk>>>(d_U, g_L.VOL, seed);

    uint32_t sw = 0;
    for (int i = 0; i < therm; i++) gpu_sweep(beta, nover, seed, sw);
    CUDA_CHECK(cudaDeviceSynchronize());
    double t_therm = wall_sec() - t0;

    FILE *f = fopen(outpath, "wb");
    if (!f) { perror(outpath); return 1; }
    int32_t hdr[8] = {MAGIC3, ncfg, Lt, g_NOPS, Ls, Lt, NW, NLS};
    int32_t nft = 0;
    int32_t ls4[4] = {0, 0, 0, 0};
    for (int k = 0; k < NLS; k++) ls4[k] = lsmear[k];
    fwrite(hdr, sizeof(int32_t), 8, f);
    fwrite(&beta, sizeof(double), 1, f);
    fwrite(&nft, sizeof(int32_t), 1, f);
    fwrite(ls4, sizeof(int32_t), 4, f);

    double *h_ops = (double *)malloc(sizeof(double) * (size_t)(Lt * g_NOPS));
    double W[NLSMAX][NW][NW];
    double plaq_sum = 0.0;
    size_t gbytes = sizeof(cpx) * 36ULL * (size_t)g_L.VOL;

    double t_meas0 = wall_sec();
    for (int cfg = 1; cfg <= ncfg; cfg++) {
        for (int k = 0; k < nskip; k++) gpu_sweep(beta, nover, seed, sw);

        double plaq = gpu_plaquette(d_U);
        plaq_sum += plaq;

        gpu_measure_all_ops(nlev, nsmear, (real)alpha, (real)alpha_blk, h_ops);

        CUDA_CHECK(cudaMemcpy(d_S1, d_U, gbytes, cudaMemcpyDeviceToDevice));
        cpx *cur = d_S1, *nxt = d_S2;
        int cur_sm = 0;
        for (int k = 0; k < NLS; k++) {
            int target = lsmear[k];
            while (cur_sm < target) {
                ape_smear_3d_stride_su3_kernel<<<grd, blk>>>(cur, nxt, g_L, (real)alpha, 1);
                cpx *tmp = cur; cur = nxt; nxt = tmp;
                cur_sm++;
            }
            gpu_measure_potential(cur, W[k]);
        }

        fwrite(&plaq, sizeof(double), 1, f);
        fwrite(h_ops, sizeof(double), (size_t)(Lt * g_NOPS), f);
        fwrite(W, sizeof(double), (size_t)(NLS * NW * NW), f);

        if (cfg % 250 == 0 || cfg == ncfg) {
            double dt = wall_sec() - t_meas0;
            printf("  %5d/%d  plaq=%.6f  %.1f s  (%.3f s/cfg)\n",
                   cfg, ncfg, plaq_sum / cfg, dt, dt / cfg);
            fflush(stdout);
        }
    }
    fclose(f);
    free(h_ops);
    gpu_free();

    double t_tot = wall_sec() - t0;
    printf("SU(3) beta=%.3f Ls=%d Lt=%d ncfg=%d NOPS=%d plaq=%.6f therm=%.1fs total=%.1fs shapes=su3_v2_teper_tor backend=%s\n",
           beta, Ls, Lt, ncfg, g_NOPS, plaq_sum / ncfg, t_therm, t_tot, BACKEND_TAG);
    return 0;
}
