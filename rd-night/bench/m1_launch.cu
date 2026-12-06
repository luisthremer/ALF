#include <cstdio>
#include <chrono>
#include <cuda_runtime.h>
__global__ void k0(){}
__global__ void kc(double*a,int i){ if(threadIdx.x==0) a[(i+1)&1]=a[i&1]+1.0; }
int main(){
  cudaStream_t s; cudaStreamCreate(&s); const int n=10000;
  for(int i=0;i<1000;i++) k0<<<1,1,0,s>>>(); cudaStreamSynchronize(s);
  double* d; cudaMalloc(&d,16); cudaMemset(d,0,16);
  for(int rep=0;rep<5;rep++){
    auto t0=std::chrono::high_resolution_clock::now();
    for(int i=0;i<n;i++) k0<<<1,1,0,s>>>(); cudaStreamSynchronize(s);
    auto t1=std::chrono::high_resolution_clock::now();
    for(int i=0;i<n;i++){ k0<<<1,1,0,s>>>(); cudaStreamSynchronize(s);}
    auto t2=std::chrono::high_resolution_clock::now();
    for(int i=0;i<n;i++) kc<<<1,1,0,s>>>(d,i); cudaStreamSynchronize(s);
    auto t3=std::chrono::high_resolution_clock::now();
    auto us=[&](auto a,auto b){return std::chrono::duration<double,std::micro>(b-a).count()/n;};
    printf("rep%d a_backtoback %.3f  b_launch+sync %.3f  c_chain %.3f  (us)\n",rep,us(t0,t1),us(t1,t2),us(t2,t3));
  }
}
