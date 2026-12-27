// Optional device implementation of the rectangular core comparison.
// A warp tests 32 by 32 pairs using signed 8-bit entries, accumulated
// exactly in signed 32 bits. Ignore the padding past either last row.
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cuda_runtime.h>
#include <mma.h>
using namespace nvcuda;
using B = signed char;
constexpr int limit = 56000000;
#define TRY(v)                                                                                         \
    do {                                                                                               \
        cudaError_t e = (v);                                                                           \
        if (e != cudaSuccess) {                                                                        \
            fprintf(stderr, "%d %s\n", __LINE__, cudaGetErrorString(e));                               \
            exit(1);                                                                                   \
        }                                                                                              \
    } while (0)
__global__ void detect(const B *F, const B *Y, const int *thr, int n, int m, int u, int v, int2 *out,
                       int *count) {
    int start = (blockIdx.x * 2 + threadIdx.x / 32 % 2) * 32;
    int base = (blockIdx.y * 4 + threadIdx.x / 64) * 32;
    if (start >= m || base >= n)
        return;
    wmma::fragment<wmma::matrix_a, 16, 16, 16, B, wmma::row_major> a[2];
    wmma::fragment<wmma::matrix_b, 16, 16, 16, B, wmma::col_major> b[2];
    wmma::fragment<wmma::accumulator, 16, 16, 16, int> r[2][2];
#pragma unroll
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            wmma::fill_fragment(r[i][j], 0);
#pragma unroll
    for (int k = 0; k < 48; k += 16) {
#pragma unroll
        for (int l = 0; l < 2; ++l) {
            wmma::load_matrix_sync(a[l], F + 48 * (base + 16 * l) + k, 48);
            wmma::load_matrix_sync(b[l], Y + 48 * (start + 16 * l) + k, 48);
        }
#pragma unroll
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                wmma::mma_sync(r[i][j], a[i], b[j], r[i][j]);
    }
    __shared__ int __align__(32) block[8 * 256];
    int *temp = block + 256 * (threadIdx.x >> 5);
#pragma unroll
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            wmma::store_matrix_sync(temp, r[i][j], 16, wmma::mem_row_major);
            __syncwarp();
#pragma unroll
            for (int k = threadIdx.x % 32; k < 256; k += 32) {
                int row = base + 16 * i + k / 16, col = start + 16 * j + k % 16;
                if (row < n && col < m && temp[k] >= thr[row]) {
                    int pos = atomicAdd(count, 1);
                    if (pos < limit)
                        out[pos] = make_int2(row + u, col + v);
                }
            }
            __syncwarp();
        }
}
template <class T> T *read(const char *name, int n) {
    T *x;
    TRY(cudaMalloc(&x, size_t(n + 2048) * sizeof(T)));
    FILE *f = fopen(name, "rb");
    assert(f);
    T *h = new T[n];
    assert(int(fread(h, sizeof(T), n, f)) == n);
    fclose(f);
    TRY(cudaMemcpy(x, h, size_t(n) * sizeof(T), cudaMemcpyHostToDevice));
    delete[] h;
    return x;
}
int main() {
    TRY(cudaSetDevice(0));
    cudaDeviceProp p;
    TRY(cudaGetDeviceProperties(&p, 0));
    printf("%s\n", p.name);
    assert(p.major >= 8);
    const int N = 360253, M = 6656040;
    const int off[] = {0, 21440, 1264548, 5391492, 6634600, M};
    B *F = read<B>("form45.bin", 48 * N);
    B *Y = read<B>("fixed45.bin", 48 * M);
    int *D = read<int>("bias45.bin", 5 * N);
    int2 *out;
    int *count;
    TRY(cudaMalloc(&out, sizeof(int2) * limit));
    TRY(cudaMalloc(&count, sizeof(int)));
    auto h = new int2[limit];
    auto before = std::chrono::steady_clock::now();
    for (int start = 0; start < N; start += 4096) {

        int n = std::min(N - start, 4096);
        TRY(cudaMemset(count, 0, sizeof(int)));
        for (int k = 0; k < 5; k++) {
            int m = off[k + 1] - off[k];
            for (int sub = 0; sub < m; sub += 3000000) {
                int q = std::min(3000000, m - sub);
                int first = off[k] + sub;
                detect<<<dim3((q + 63) / 64, (n + 127) / 128), 256>>>(
                    F + start * 48, Y + first * 48, D + k * N + start, n, q, start, first, out, count);
                TRY(cudaGetLastError());
            }
        }
        int top;
        TRY(cudaMemcpy(&top, count, 4, cudaMemcpyDeviceToHost));
        assert(top > 0 && top <= limit);
        TRY(cudaMemcpy(h, out, top * sizeof(int2), cudaMemcpyDeviceToHost));
        char file[100];
        snprintf(file, sizeof(file), "a%03d", start / 4096);
        FILE *fp = fopen(file, "wb");
        assert(fp);
        assert(int(fwrite(h, sizeof(int2), top, fp)) == top);
        assert(!fclose(fp));
        printf("%d %d %.3f\n", start, top,
               std::chrono::duration<double>(std::chrono::steady_clock::now() - before).count());
        fflush(stdout);
        if (!start)
            assert(top == 49601018);
    }
}
