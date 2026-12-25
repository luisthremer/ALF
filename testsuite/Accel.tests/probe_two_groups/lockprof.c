// LD_PRELOAD: time spent waiting for contended pthread mutexes, by calling library+offset (own process only).
#define _GNU_SOURCE
#include <dlfcn.h>
#include <pthread.h>
#include <stdio.h>
#include <stdatomic.h>
#include <time.h>
#include <execinfo.h>
static int (*rl)(pthread_mutex_t*); static int (*tl)(pthread_mutex_t*);
#define N 4096
static struct {_Atomic(void*) a; _Atomic long n, ns, tot;} T[N];
static long now(){struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec*1000000000L+t.tv_nsec;}
int pthread_mutex_lock(pthread_mutex_t*m){
  if(!rl){rl=dlsym(RTLD_NEXT,"pthread_mutex_lock"); tl=dlsym(RTLD_NEXT,"pthread_mutex_trylock");}
  void*c=__builtin_return_address(0); unsigned h=((unsigned long)c>>2)%N;
  while(1){void*e=0; if(T[h].a==c||atomic_compare_exchange_strong(&T[h].a,&e,c))break; h=(h+1)%N;}
  T[h].tot++;
  if(tl(m)==0)return 0;
  long t=now(); int r=rl(m); T[h].ns+=now()-t; T[h].n++; return r;}
__attribute__((destructor)) static void out(){FILE*f=fopen("lockprof.txt","w");
  for(int i=0;i<N;i++) if(T[i].a&&(T[i].n>50||T[i].tot>2000)){Dl_info d={0}; dladdr(T[i].a,&d);
   fprintf(f,"%.2f ms contended %ld of %ld  %s+0x%lx %s\n",T[i].ns/1e6,T[i].n,T[i].tot,d.dli_fname?d.dli_fname:"?",(long)((char*)T[i].a-(char*)d.dli_fbase),d.dli_sname?d.dli_sname:"");} fclose(f);}
