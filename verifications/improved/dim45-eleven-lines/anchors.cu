// Optional exhaustive check of the original 45D anchor products.
// Adapted from ../dim45-nine-movable-groups/core.cu. Columns are one
// family at a time. Row indices refer to the full array of forms.
#include <algorithm>
#include <cassert>
#include <vector>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cuda_runtime.h>
#include <mma.h>
using namespace nvcuda;
using B = signed char;
constexpr int rows = 7672846, batch = 131072;
#define TRY(v)                                                                                         \
    do {                                                                                               \
        cudaError_t e = (v);                                                                           \
        if (e != cudaSuccess) {                                                                        \
            fprintf(stderr, "%d %s\n", __LINE__, cudaGetErrorString(e));                               \
            exit(1);                                                                                   \
        }                                                                                              \
    } while (0)
__global__ void detect(const B *F, const B *Y, const int *thr, int n, int m,
                       int first, int *bad) {
    int start = (blockIdx.x * 2 + threadIdx.x / 32 % 2) * 32;
    int base = (blockIdx.y * 4 + threadIdx.x / 64) * 32;
    if (start >= m || base >= n || base >= first + start + 32)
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
                if (col < m && row < first + col && row < n && temp[k] > thr[row])
                    atomicExch(bad, 1);
            }
            __syncwarp();
        }
}

template<class T> void load(FILE *file, T *device, int size) {
    std::vector<T> host(size);
    if (fread(host.data(), sizeof(T), size, file) != size_t(size))
        exit(2);
    TRY(cudaMemcpy(device, host.data(), size * sizeof(T), cudaMemcpyHostToDevice));
}

int main() {
    TRY(cudaSetDevice(0));
    FILE *file = fopen("anchors.bin", "rb");
    if (!file) return 2;
    B *forms, *diff;
    int *cuts, *bad;
    // The final warp may read up to 31 extra rows, ignored by the index tests.
    TRY(cudaMalloc(&forms, (rows + 32) * 48));
    TRY(cudaMalloc(&diff, batch * 48));
    TRY(cudaMalloc(&cuts, rows * sizeof(int)));
    TRY(cudaMalloc(&bad, sizeof(int)));
    TRY(cudaMemset(bad, 0, sizeof(int)));
    load(file, forms, rows * 48);
    int end = 0;
    long long pairs = 0;
    for (int k = 0; k < 70; ++k) {
        int count;
        if (fread(&count, sizeof(int), 1, file) != 1 || count <= 0 || count > rows - end)
            return 2;
        end += count;
        load(file, cuts, end);
        for (int first = end - count; first < end; first += batch) {
            int m = std::min(batch, end - first);
            load(file, diff, m * 48);
            int n = first + m;
            detect<<<dim3((m + 63) / 64, (n + 127) / 128), 256>>>(
                forms, diff, cuts, n, m, first, bad);
            TRY(cudaGetLastError());
            pairs += 1LL * m * first + 1LL * m * (m - 1) / 2;
        }
        int failed;
        TRY(cudaMemcpy(&failed, bad, sizeof(int), cudaMemcpyDeviceToHost));
        if (failed) {
            fprintf(stderr, "Anchor product exceeds its bound in family %d\n", k);
            return 1;
        }
        printf("Families %d/70, %lld anchor pairs checked\n", k + 1, pairs);
        fflush(stdout);
    }
    if (end != rows || pairs != 1LL * rows * (rows-1) / 2 || fgetc(file) != EOF || ferror(file))
        return 2;
    fclose(file);
}
