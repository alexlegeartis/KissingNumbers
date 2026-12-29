// Optional exact 44D pair filter for NVIDIA GPUs with integer WMMA (sm_75+).
// Each coordinate is 16*high + low. All matrix products accumulate in int32.
#include <cuda_runtime.h>
#include <mma.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace nvcuda;
using Byte = signed char;
constexpr int capacity = 1 << 24;

void check(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

__global__ void find_pairs(const Byte *x, const Byte *y, int n, int m, int start,
                           int cutoff, int2 *output, unsigned *count) {
    int warp = threadIdx.x / 32, lane = threadIdx.x % 32;
    int i = (4*blockIdx.x + warp/2)*32;
    int j = start + (2*blockIdx.y + warp%2)*64;
    if (i >= n || j >= m) return;
    using namespace nvcuda::wmma;
    fragment<accumulator, 16,16,16,int> acc[2][4];
    #pragma unroll
    for (int a=0; a<2; ++a) for (int b=0; b<4; ++b) fill_fragment(acc[a][b], 0);
    // Horner evaluation of (16^2 HH + 16 (HL + LH) + LL).
    for (int stage=0; stage<4; ++stage) {
        if (stage == 1 || stage == 3) {
            #pragma unroll
            for (int a=0; a<2; ++a) for (int b=0; b<4; ++b)
                for (int h=0; h<acc[a][b].num_elements; ++h) acc[a][b].x[h] *= 16;
        }
        #pragma unroll
        for (int k=0; k<48; k+=16) {
            fragment<matrix_a,16,16,16,Byte,row_major> left[2];
            fragment<matrix_b,16,16,16,Byte,col_major> right[4];
            #pragma unroll
            for (int a=0; a<2; ++a)
                load_matrix_sync(left[a], x+(i+16*a)*192+96*(stage/2)+2*k, 192);
            #pragma unroll
            for (int b=0; b<4; ++b)
                load_matrix_sync(right[b], y+(j+16*b)*192+96*(stage%2)+2*k, 192);
            #pragma unroll
            for (int a=0; a<2; ++a) for (int b=0; b<4; ++b)
                mma_sync(acc[a][b], left[a], right[b], acc[a][b]);
        }
    }
    __shared__ __align__(32) int values[8][256];
    #pragma unroll
    for (int a=0; a<2; ++a) for (int b=0; b<4; ++b) {
        auto &f = acc[a][b];
        bool hit = false;
        #pragma unroll
        for (int h=0; h<f.num_elements; ++h) hit |= f.x[h] > cutoff;
        if (__any_sync(0xffffffff, hit)) {
            store_matrix_sync(values[warp], f, 16, mem_row_major);
            __syncwarp();
            for (int k=lane; k<256; k+=32) {
                if (values[warp][k] > cutoff) {
                    unsigned pos = atomicAdd(count, 1u);
                    if (pos < capacity) output[pos] = make_int2(i+16*a+k/16, j+16*b+k%16);
                }
            }
            __syncwarp();
        }
    }
}

Byte *read_rows(std::ifstream &input, int n) {
    std::vector<Byte> data(((n+127)/128)*128*192, 0);
    std::vector<int16_t> row(44);
    for (int i=0; i<n; ++i) {
        input.read(reinterpret_cast<char*>(row.data()), 88);
        for (int k=0; k<44; ++k) {
            int v = row[k];
            if (v < -2000 || v > 2000) throw std::runtime_error("row bound");
            int hi = (v+2048+8)/16 - 128;
            data[i*192+16*(k/16)+k] = hi;
            data[i*192+96+16*(k/16)+k] = v-16*hi;
        }
    }
    Byte *ptr;
    check(cudaMalloc(&ptr, data.size()));
    check(cudaMemcpy(ptr,data.data(),data.size(),cudaMemcpyHostToDevice));
    return ptr;
}

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    std::ifstream input(argv[1], std::ios::binary);
    input.exceptions(std::ios::badbit | std::ios::failbit);
    int header[3];
    input.read(reinterpret_cast<char*>(header), sizeof(header));
    int n = header[0], m = header[1], cutoff = header[2];
    if (n <= 0 || m <= 0 || n > 5000000 || m > 5000000 || cutoff <= 0) return 2;
    Byte *x = read_rows(input,n), *y = read_rows(input,m);
    int2 *out;
    unsigned *count;
    check(cudaMalloc(&out,capacity*sizeof(int2)));
    check(cudaMalloc(&count,sizeof(unsigned)));
    check(cudaMemset(count,0,sizeof(unsigned)));
    for (int start=0; start<m; start+=65536) {
        dim3 grid((n+127)/128, (std::min(65536,m-start)+127)/128);
        find_pairs<<<grid,256>>>(x,y,n,m,start,cutoff,out,count);
        check(cudaDeviceSynchronize());
        unsigned size;
        check(cudaMemcpy(&size,count,sizeof(size),cudaMemcpyDeviceToHost));
        if (size > capacity) throw std::runtime_error("pair capacity");
    }
    unsigned size;
    check(cudaMemcpy(&size,count,sizeof(size),cudaMemcpyDeviceToHost));
    std::vector<int2> pairs(size);
    if (size) check(cudaMemcpy(pairs.data(),out,size*sizeof(int2),cudaMemcpyDeviceToHost));
    std::ofstream output(argv[2],std::ios::binary);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output.write(reinterpret_cast<char*>(&size),sizeof(size));
    if (size) output.write(reinterpret_cast<char*>(pairs.data()),size*sizeof(int2));
    output.close();
}
