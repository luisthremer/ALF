#include <cstdio>
#include <vector>
#include <algorithm>
#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <cublas_v2.h>
#define CK(x) do{cudaError_t e=x; if(e){printf("err %d line %d\n",e,__LINE__);return 1;}}while(0)
int main(){ cusolverDnHandle_t h; cusolverDnCreate(&h);
  int Ns[]={256,576,784,1024,1600,2304};
  for(int N:Ns){ size_t sz=(size_t)N*N; std::vector<cuDoubleComplex> hA(sz);
    srand(1); for(auto&x:hA) x=make_cuDoubleComplex(rand()/(double)RAND_MAX-.5,rand()/(double)RAND_MAX-.5);
    cuDoubleComplex *A0,*A,*tau,*W,*C; int*info;
    cudaMalloc(&A0,sz*16);cudaMalloc(&A,sz*16);cudaMalloc(&C,sz*16);cudaMalloc(&tau,N*16);cudaMalloc(&info,4);
    cudaMemcpy(A0,hA.data(),sz*16,cudaMemcpyHostToDevice);
    int l1,l2,l3; cusolverDnZgeqrf_bufferSize(h,N,N,A,N,&l1);
    cusolverDnZungqr_bufferSize(h,N,N,N,A,N,tau,&l2);
    cusolverDnZunmqr_bufferSize(h,CUBLAS_SIDE_LEFT,CUBLAS_OP_N,N,N,N,A,N,tau,C,N,&l3);
    int lw=std::max(l1,std::max(l2,l3)); cudaMalloc(&W,(size_t)lw*16);
    cudaEvent_t e0,e1; cudaEventCreate(&e0);cudaEventCreate(&e1);
    std::vector<double> t[3]; // geqrf, ungqr, unmqr
    for(int rep=-2;rep<5;rep++){ float ms;
      cudaMemcpy(A,A0,sz*16,cudaMemcpyDeviceToDevice);
      cudaEventRecord(e0); cusolverDnZgeqrf(h,N,N,A,N,tau,W,lw,info); cudaEventRecord(e1);
      cudaEventSynchronize(e1); cudaEventElapsedTime(&ms,e0,e1); if(rep>=0)t[0].push_back(ms);
      // unmqr on identity
      cudaMemset(C,0,sz*16); std::vector<cuDoubleComplex> I(sz,make_cuDoubleComplex(0,0));
      for(int i=0;i<N;i++) I[(size_t)i*N+i]=make_cuDoubleComplex(1,0);
      cudaMemcpy(C,I.data(),sz*16,cudaMemcpyHostToDevice);
      cudaEventRecord(e0); cusolverDnZunmqr(h,CUBLAS_SIDE_LEFT,CUBLAS_OP_N,N,N,N,A,N,tau,C,N,W,lw,info); cudaEventRecord(e1);
      cudaEventSynchronize(e1); cudaEventElapsedTime(&ms,e0,e1); if(rep>=0)t[2].push_back(ms);
      cudaEventRecord(e0); cusolverDnZungqr(h,N,N,N,A,N,tau,W,lw,info); cudaEventRecord(e1);
      cudaEventSynchronize(e1); cudaEventElapsedTime(&ms,e0,e1); if(rep>=0)t[1].push_back(ms);
    }
    int hi; cudaMemcpy(&hi,info,4,cudaMemcpyDeviceToHost);
    const char* nm[]={"geqrf","ungqr","unmqr(I)"}; double n3=(double)N*N*N;
    double fl[]={16.0/3*n3,16.0/3*n3,16.0*n3*0+ (16.0/3*n3+ 16.0/3*n3)*0 + 16.0/3*n3}; // all normalised to 16/3 N^3
    for(int j=0;j<3;j++){ std::sort(t[j].begin(),t[j].end()); double m=t[j][2];
      printf("N=%d %-9s median %.3f ms (min %.3f max %.3f)  %.3f TF/s (16/3 N^3)\n",N,nm[j],m,t[j][0],t[j][4],fl[j]/(m*1e-3)/1e12);}
    cudaFree(A0);cudaFree(A);cudaFree(C);cudaFree(tau);cudaFree(W);cudaFree(info);
  }
}
