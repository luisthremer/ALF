#include <cstdio>
#include <vector>
#include <algorithm>
#include <cuda_runtime.h>
#include <cublas_v2.h>
void run(cublasHandle_t h,int M,int N,int K){
  cuDoubleComplex *A,*B,*C; size_t sa=(size_t)M*K*16,sb=(size_t)K*N*16,sc=(size_t)M*N*16;
  cudaMalloc(&A,sa);cudaMalloc(&B,sb);cudaMalloc(&C,sc);
  {auto fill=[](void*p,size_t by){std::vector<double> v(by/8);for(auto&x:v)x=rand()/(double)RAND_MAX-.5;cudaMemcpy(p,v.data(),by,cudaMemcpyHostToDevice);};fill(A,sa);fill(B,sb);fill(C,sc);} // random data (power realistic); beta=1 so C drifts but stays finite for it<=2000 with small scale
  // use small nonzero via memset pattern not needed
  cuDoubleComplex al=make_cuDoubleComplex(1,0),be=make_cuDoubleComplex(1,0);
  double fl=8.0*M*N*K; int it=(int)std::min(2000.0,std::max(3.0,5e11/fl));
  cudaEvent_t e0,e1; cudaEventCreate(&e0);cudaEventCreate(&e1);
  for(int i=0;i<3;i++) cublasZgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,M,N,K,&al,A,M,B,K,&be,C,M);
  cudaDeviceSynchronize(); std::vector<double> r;
  for(int rep=0;rep<5;rep++){ cudaEventRecord(e0);
    for(int i=0;i<it;i++) cublasZgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,M,N,K,&al,A,M,B,K,&be,C,M);
    cudaEventRecord(e1); cudaEventSynchronize(e1); float ms; cudaEventElapsedTime(&ms,e0,e1);
    r.push_back(fl*it/(ms*1e-3)/1e12);}
  std::sort(r.begin(),r.end());
  printf("%d %d %d it=%d  median %.3f  min %.3f max %.3f TF/s  t=%.2f us\n",M,N,K,it,r[2],r[0],r[4],fl/(r[2]*1e12)*1e6);
  cudaFree(A);cudaFree(B);cudaFree(C);
}
int main(){ cublasHandle_t h; cublasCreate(&h);
  int sq[]={64,128,256,384,576,784,1024,1600,2304}; for(int n:sq) run(h,n,n,n);
  puts("rank-k");
  int ks[]={8,16,32,48,64,128},Ns[]={576,1152,2304}; for(int n:Ns)for(int k:ks) run(h,n,n,k);
}
