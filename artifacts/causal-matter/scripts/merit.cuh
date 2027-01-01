// Observation only. Used from two separately compiled programs.
// The proposing program never receives a reference field.
#include <fstream>
struct Change {
    double *z;
    const double *x,*y;
    DEVICE void operator()(int i) const {z[i]+=4.*(y[i]-x[i]);}
};
struct Region { int p,t,k; double left,right; };
struct Measures { double mean, absolute, spread; };
static Measures moments(const std::vector<double>& x) {
    double a=0,b=0,c=0;
    for(double v:x){a+=v;b+=std::abs(v);}
    a/=x.size();
    for(double v:x)c+=std::abs(v-a);
    return {a,b/x.size(),c/(2*x.size())};
}
static void clear_array(double *p,int cells) {
#ifdef SKIP_HOST
    std::fill_n(p,cells,0.);
#else
    check(cudaMemset(p,0,sizeof(double)*cells));
#endif
}

#ifdef MEASURE_SOLVER
struct Merit {
    const int cells;
    Buffer<double> z;
    std::vector<Region> runs;
    long long extra, steps=0, kept=0;
    int visited=0;
    explicit Merit(int n):cells(n*n*n), z(cells), extra(cells+24) {
        clear_array(z.ptr,cells);
    }
    void trial(int j,const Engine &e,int k,int stages,int checks,double left,double right) {
        ++visited;
        extra+=256;
        long long price=(2LL*stages+2+7*checks)*(cells+24)+256LL*(stages+checks);
        if(1LL*cells*k<=price+(cells+24)+256) return;
        steps+=k;
        ++kept;
        extra+=cells+24;
        apply(cells,Change{z.ptr,e.x.m,e.y.m});
        if(!runs.empty() && runs.back().p==j && runs.back().t+runs.back().k==e.tick) {
            runs.back().k+=k;
            runs.back().right=right;
        } else {
            runs.push_back({j,e.tick,k,left,right});
        }
    }
    void finish(bool refused) {
        extra+=3*(cells+24)+256;
        if(refused){
            runs.clear();
            steps=0;
            clear_array(z.ptr,cells);
        }
        double radius=0.;
        for(auto r:runs)radius+=r.left+r.right;
        radius*=std::sqrt(8.);
        std::vector<double> field(cells);
        z.get(field.data(),cells);
        auto v=moments(field);
        // Each dual candidate pays one additional scan and 256 scalar units.
        std::cout<<"S";
        for(double threshold: {0.01,0.05}) {
            for(int j=4;j<=13;++j) {
                double inv=double(1<<j),sum=0;
                for(double value:field) {
                    double d=std::clamp((value-threshold)*inv,0.,1.);
                    sum+=d*d;
                }
                std::cout<<" "<<sum/cells;
                extra+=cells+24+256;
            }
        }
        std::cout<<"\n";
        std::cout<<"P "<<extra<<" "<<steps<<" "<<kept<<" "<<visited<<" "<<radius<<" "
                 <<v.mean-radius<<" "<<std::max(0.,v.absolute-radius)<<" "
                 <<std::max(0.,v.spread-.5*radius)<<"\n";
        for(auto r:runs)std::cout<<"A "<<r.p<<" "<<r.t<<" "<<r.k<<" "<<r.left<<" "<<r.right<<"\n";
        if (std::getenv("SAVE_WITNESS")) {
            std::ofstream f("validation.bin",std::ios::binary);
            f.exceptions(std::ios::badbit|std::ios::failbit);
            int count=static_cast<int>(runs.size());
            f.write(reinterpret_cast<char*>(&count),sizeof count);
            for(auto r:runs) {
                int loc[]={r.p,r.t,r.k};
                f.write(reinterpret_cast<char*>(loc),sizeof loc);
            }
            f.write(reinterpret_cast<char*>(field.data()),sizeof(double)*cells);
        }
    }
};
#else
struct Ground {
    const int cells;
    Buffer<double> z,base;
    std::vector<double> prediction;
    std::vector<Region> runs;
    int j=0;
    explicit Ground(int n):cells(n*n*n), z(cells),base(cells),prediction(cells){
        clear_array(z.ptr,cells);
        std::ifstream f("validation.bin",std::ios::binary);
        f.exceptions(std::ios::badbit|std::ios::failbit);
        int count;
        f.read(reinterpret_cast<char*>(&count),sizeof count);
        if(count<0 || count>1000000) throw std::runtime_error("bad window count");
        for(int i=0;i<count;++i){
            int loc[3];
            f.read(reinterpret_cast<char*>(loc),sizeof loc);
            runs.push_back({loc[0],loc[1],loc[2],0.,0.});
        }
        f.read(reinterpret_cast<char*>(prediction.data()),sizeof(double)*cells);
    }
    void before(int p,int t,const Cube &cube) {
        if(j<int(runs.size()) && runs[j].p==p && runs[j].t==t)
            apply(cells,Snapshot{cube.m,base.ptr});
    }
    void after(int p,int t,const Cube &cube) {
        if(j<int(runs.size()) && runs[j].p==p && runs[j].t+runs[j].k==t) {
            apply(cells,Change{z.ptr,base.ptr,cube.m});
            ++j;
        }
    }
    void finish() {
        if(j!=int(runs.size()))throw std::runtime_error("unfinished observation");
        std::vector<double> field(cells);
        z.get(field.data(),cells);
        auto v=moments(field);
        double sq=0;
        for(int i=0;i<cells;++i) {
            double d=field[i]-prediction[i];
            sq+=d*d;
        }
        std::cout<<"G";
        for(double threshold: {0.01,0.05}) {
            int count=0;
            for(double value:field)count+=value>threshold;
            std::cout<<" "<<count;
        }
        std::cout<<"\n";
        std::cout<<"Q "<<std::sqrt(sq/cells)<<" "<<v.mean<<" "<<v.absolute<<" "<<v.spread<<"\n";
    }
};
#endif
