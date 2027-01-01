// Independent exhaustive forward balances, FP64. No framework or input file.
// nvcc -O3 -arch=native --fmad=false openings.cu -o openings
// c++ -std=c++17 -O3 -ffp-contract=off -x c++ openings.cu -o openings
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define HD __host__ __device__
#define CHECK(x) do { cudaError_t e=(x); if(e!=cudaSuccess){fprintf(stderr,"%s at line %d\n",cudaGetErrorString(e),__LINE__); exit(2);} } while(0)
#else
#include <thread>
#define HD
#endif
constexpr int T=16;
struct Group {
    unsigned six,seven,bad;
    double margin, balance, lo[T], hi[T];
    HD void reset(){
        six=seven=bad=0;
        margin=1.; balance=0.;
        for(int t=0;t<T;t++){lo[t]=2.;hi[t]=0.;}
    }
    HD void merge(const Group& other){
        six+=other.six; seven+=other.seven; bad+=other.bad;
        margin=fmin(margin,other.margin);
        balance=fmax(balance,other.balance);
        for(int t=0;t<T;t++){
            lo[t]=fmin(lo[t],other.lo[t]);
            hi[t]=fmax(hi[t],other.hi[t]);
        }
    }
};
HD double gap(double a,double b){
    return 31059./65536.-a/2.-15.*b/32.;
}
HD double extra(int n,unsigned mask,int group,double a,double b){
    double sum=0.;
    // Reverse accumulation order. All widths positive.
    for(int i=n;i>=1;i--){
        const bool high=(mask>>(i-1))&1u;
        const double height=group?(high?7.:1.)/32.:(high?3.:1.)/16.;
        const double alpha=.75+(group?(i%5)/16.:i/128.);
        const double beta=group?(i%4)/8.:i/128.;
        const double h=height-alpha*a-beta*b;
        sum+=fmax(h,0.)/(4.*i*i);
    }
    return sum;
}
HD void run(Group &r,int n,unsigned mask,int group){
    double c1=1.,c2=.125,p=.25,a=0.,b=0.;
    double g=gap(a,b)/2.+extra(n,mask,group,a,b);
    int cut=T+1;
    for(int t=0;t<T;t++){
        p/=1.125;
        const double rhs1=c1+p/8.,rhs2=c2+p/8.;
        const double diag=1.25+g;
        const double det=diag*diag-g*g;
        c1=(diag*rhs1+g*rhs2)/det;
        c2=(diag*rhs2+g*rhs1)/det;
        a+=.25*c1; b+=.25*c2;
        const double h=gap(a,b);
        const double aux=t<4?extra(n,mask,group,a,b):0.;
        if(t==3 && aux!=0.) r.bad++;
        g=fmax(h,0.)/2.+aux;
        if(g==0. && cut>T) cut=t+1;
        if(t==5)r.margin=fmin(r.margin,fabs(h));
        const double drift=fabs(c1+c2+2.*p+a+b-1.625);
        if(!(drift<1.e-12 && b>=0. && a>=b && c1>=c2 && c2>=0.)) r.bad++;
        r.balance=fmax(r.balance,drift);
        r.lo[t]=fmin(r.lo[t],b);
        r.hi[t]=fmax(r.hi[t],b);
    }
    if(cut==6) r.six++;
    else if(cut==7) r.seven++;
    else r.bad++;
}
#ifdef __CUDACC__
constexpr unsigned LANES=256, SPLITS=8;
__global__ void sweep(Group *out,int n,int k,int group){
    const unsigned prefix=blockIdx.x/SPLITS;
    const unsigned lane=blockIdx.x%SPLITS*LANES+threadIdx.x;
    Group g;
    g.reset();
    for(unsigned i=lane;i<(1u<<(n-k));i+=SPLITS*LANES)
        run(g,n,prefix|(i<<k),group);
    // Warp reduction, independent of scheduling and with integer counts.
    for(int delta=16;delta;delta/=2){
        constexpr unsigned all=0xffffffffu;
        g.six+=__shfl_down_sync(all,g.six,delta);
        g.seven+=__shfl_down_sync(all,g.seven,delta);
        g.bad+=__shfl_down_sync(all,g.bad,delta);
        g.margin=fmin(g.margin,__shfl_down_sync(all,g.margin,delta));
        g.balance=fmax(g.balance,__shfl_down_sync(all,g.balance,delta));
        #pragma unroll
        for(int t=0;t<T;t++){
            g.lo[t]=fmin(g.lo[t],__shfl_down_sync(all,g.lo[t],delta));
            g.hi[t]=fmax(g.hi[t],__shfl_down_sync(all,g.hi[t],delta));
        }
    }
    if(threadIdx.x%32==0)out[(blockIdx.x*LANES+threadIdx.x)/32]=g;
}
#endif
int main(int argc,char**argv){
    if(argc!=3)return 2;
    const int n=atoi(argv[1]),k=atoi(argv[2]);
    if(n<1 || n>30 || k<1 || k>n || k>12)return 2;
    const unsigned count=1u<<k;
#ifdef __CUDACC__
    cudaDeviceProp prop;
    CHECK(cudaGetDeviceProperties(&prop,0));
    fprintf(stderr,"device=%s n=%d k=%d\n",prop.name,n,k);
    Group *out=nullptr;
    constexpr unsigned parts=SPLITS*LANES/32;
    std::vector<Group> shards(parts*count);
    CHECK(cudaMalloc(&out,shards.size()*sizeof(Group)));
    cudaEvent_t start,end;
    CHECK(cudaEventCreate(&start));
    CHECK(cudaEventCreate(&end));
#endif
    printf("family\tprefix\tsix\tseven\tmin_margin\tmax_drift");
    for(int t=1;t<=T;t++) printf("\tlo%d\thi%d",t,t);
    puts("");
    for(int group=0;group<2;group++){
#ifdef __CUDACC__
        CHECK(cudaEventRecord(start));
        sweep<<<count*SPLITS,LANES>>>(out,n,k,group);
        CHECK(cudaGetLastError());
        CHECK(cudaEventRecord(end));
        CHECK(cudaEventSynchronize(end));
        float ms;
        CHECK(cudaEventElapsedTime(&ms,start,end));
        CHECK(cudaMemcpy(shards.data(),out,shards.size()*sizeof(Group),cudaMemcpyDeviceToHost));
        fprintf(stderr,"group=%d kernel_ms=%.6f gpu_buffer_bytes=%zu\n",group,ms,shards.size()*sizeof(Group));
#else
        constexpr unsigned jobs=10;
        std::vector<Group> host(count);
        std::vector<std::thread> pool;
        for(unsigned j=0;j<jobs;j++) pool.emplace_back([&,j]{
            for(unsigned q=j;q<count;q+=jobs){
                Group g;
                g.reset();
                for(unsigned i=0;i<(1u<<(n-k));i++)run(g,n,q|(i<<k),group);
                host[q]=g;
            }
        });
        for(auto &thread:pool)thread.join();
#endif
        for(unsigned q=0;q<count;q++){
            Group g;
            g.reset();
#ifdef __CUDACC__
            for(unsigned a=0;a<parts;a++) g.merge(shards[q*parts+a]);
#else
            g=host[q];
#endif
            if(g.bad || g.six+g.seven!=(1u<<(n-k)))return 3;
            printf("%d\t%u\t%u\t%u\t%.17g\t%.17g",group,q,g.six,g.seven,g.margin,g.balance);
            for(int t=0;t<T;t++)printf("\t%.17g\t%.17g",g.lo[t],g.hi[t]);
            puts("");
        }
    }
#ifdef __CUDACC__
    CHECK(cudaEventDestroy(start));
    CHECK(cudaEventDestroy(end));
    CHECK(cudaFree(out));
#endif
    return 0;
}
