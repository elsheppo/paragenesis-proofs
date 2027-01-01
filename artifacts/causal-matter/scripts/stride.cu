// Timed clean formation. The cutoff in the input is for the independent witness.
// Require it to match the algorithm. It provides no information to the solver.
#define ACTIVE_NO_MAIN
#include "active.cu"
#include "tight.cuh"
#ifndef STRIDE_SPECIALIZED
#error Run python3 scripts/stride_source.py first and build out/stride-source/stride.cu
#endif

struct Input {
    int n;
    std::uint64_t seed;
    std::vector<Pulse> p;
};
using Row = std::array<double,76>;
enum Method { Direct, Guarded, Empirical };
struct Report {
    long long full=0, direct=0, attempted=0, accepted=0, stages=0, blocks=0;
    long long monitors=0, checks=3, failed=0;
    double bound=0, us=0;
    std::vector<Row> rows;
    std::vector<int> path;  // pairs of proposed span and monitor count, including refusals
    long long charge(int n) const {
        long long m=n*n*n;
        return direct*m+(m+24)*(2*stages+2*blocks+6*monitors+checks)
               +256*(stages+monitors+rows.size());
    }
};
static std::vector<int> plan(const Input &u){
    std::vector<int> cuts;
    for (const Pulse &p:u.p) cuts.push_back(int(std::ceil(p.duration*(10*u.n*u.n+256))));
    if(u.n<32) return cuts;
    int j=int(u.p.size())-1;
    const Pulse &p=u.p[j];
    double a=0;
    for(Water w:p.fresh) a=std::max(a,std::abs(w.a-w.b));
    if(p.duration>=.25){
        int live=0;
        for(Water w:p.fresh) if (w.a>=0) ++live;
        double share=(live>=16 && a<=.65)?.485:(j?.36:.37);
        cuts[j]-=int(std::floor(share*cuts[j]));
    }else if(j>0 && p.duration<=.055 && u.p[j-1].duration>=.072){
        cuts[j-1]-=int(std::floor(.38*cuts[j-1]));
        cuts[j]=0;
    }else if(p.duration>=.06){
        cuts[j]-=int(std::floor(.47*cuts[j]));
    }
    return cuts;
}
static int interval(const Engine &e, int start, Tube acc) {
    double z=double(e.tick-start)/(e.steps-start);
    if (e.steps-e.tick==1) return 1;
    double hazard=(e.steps-start)*e.dt*acc.peak;
    double factor=std::clamp(1.70-.17*hazard,.54,1.4);
    double base=std::clamp(.00152-.000086*hazard,.00089,.00136);
    double h=e.pulse.duration>=.25?(e.tick==start?.001:base*(1.+7.*z*z)*factor)*(e.n>=64?1.:1.6)
             :start==0?(e.n>=64?.00033:.00065)*(1.+3.*z)
                      :(e.n>=64?.0011:.0019)*(1.+2.*z*z);
    return std::min({e.tick/6+1,int(std::min(std::ceil(h/e.dt),double(e.steps-e.tick))),e.steps-e.tick});
}
static Input read_job() {
    Input u{};
    int count;
    std::vector<int> marks;
    if (!(std::cin>>u.n>>std::ws) || std::cin.peek()=='-' || !(std::cin>>u.seed>>count) || count<1 || count>1024 ||
        u.n<4 || u.n>256 || u.n%2) throw std::runtime_error("header");
    for (int i=0; i<count; ++i) {
        Pulse p;
        int mark;
        if (!(std::cin>>p.duration>>mark) || !(p.duration>0 && p.duration<=1))
            throw std::runtime_error("duration");
        marks.push_back(mark);
        for (auto &w:p.fresh) {
            if (!(std::cin>>w.a>>w.b>>w.t) ||
                !((w.a==-1 && w.b==-1 && w.t==-1) ||
                   (w.a>=0 && w.a<=1 && w.b>=0 && w.b<=1 && w.t>=0 && w.t<=1)))
                throw std::runtime_error("bath");
        }
        u.p.push_back(p);
    }
    if (!(std::cin>>std::ws).eof()) throw std::runtime_error("trailing input");
    if (marks!=plan(u)) throw std::runtime_error("wrong witness");
    return u;
}
static Report solve(const Input &u, Method method) {
    const int n=u.n;
    Report o;
    Engine e(n,u.seed);
    std::unique_ptr<TubeWork> work;
    bool probe=method==Empirical;
    const auto cuts=plan(u);
    int lead=-1;
    Tube acc{};
    for (size_t j=0;j<u.p.size();++j){
        const auto &p=u.p[j];
        e.begin(p);
        int k=e.steps;
        o.full+=k;
        int start=probe?0:method==Guarded?cuts[j]:k;
        if(start){
            e.dense(start);
            o.direct+=start;
            o.checks+=4;
        }
        if(start<k) {
            if (lead<0) {
                lead=int(j);
                o.checks+=16;
                if (!probe) {
                    e.save();
                    work=std::make_unique<TubeWork>(n);
                }
            }
            o.checks+=5;
            while(e.tick<k) {
                int span=probe?std::min(k-e.tick,(e.tick<10?1:std::min(e.tick/2+1,int(std::ceil(.003/e.dt))))):interval(e,start,acc);
                const int before=int(o.monitors);
                o.stages+=e.propose(span,!probe);
                ++o.blocks;
                o.attempted+=span;
                if (!probe) {
                    double goal=1.21*acc.e+0.000009*(32./n);
                    Tube cand{};
                    for (int r=0;r<4;++r) {
                        cand=work->measure(e,span,acc,goal);
                        ++o.monitors;
                        ++o.checks;  // price the extra signed kinetic arithmetic
                        if (cand.e<=goal || !(cand.e<=.0022) || r==3) break;
                        goal=cand.e*1.06;
                    }
                    o.path.push_back(span);
                    o.path.push_back(int(o.monitors)-before);
                    if (!(cand.e<=goal && cand.e<.0022 && cand.t<.0022)) break;
                    acc=cand;
                }
                e.accept();
            }
            if(e.tick<k){
                ++o.failed;
                o.rows.resize(lead);
                o.accepted=0;
                o.bound=0;
                e.restore();
                for(size_t i=lead;i<u.p.size();++i){
                    if(int(i)>lead) e.begin(u.p[i]);
                    if(i>j) o.full+=e.steps;
                    int remaining=e.steps-e.tick;
                    e.dense(remaining);
                    o.direct+=remaining;
                    o.checks+=int(i)==lead?5:4;
                    o.rows.push_back(e.observe());
                }
                return o;
            }
            o.accepted+=k-start;
            o.checks+=1;
            o.bound=std::max(o.bound,std::sqrt(20.)*std::max(acc.e,acc.t));
        }
        o.rows.push_back(e.observe());
    }
    return o;
}
static void sync_device() {
#ifndef SKIP_HOST
    check(cudaDeviceSynchronize());
#endif
}
static Report timed(const Input &u, Method m) {
    sync_device();
    auto t=std::chrono::steady_clock::now();
    auto o=solve(u,m);
    sync_device();
    o.us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count();
    return o;
}
static void show(const Input &u, const Report &d, const Report &r, int m, int trial) {
    double error=0, drift=0, sum[3]={};
    for (size_t i=0;i<r.rows.size();++i) {
        const Row &x=r.rows[i];
        for (int j=0;j<76;++j) {
            if (!std::isfinite(x[j])) throw std::runtime_error("nonfinite result");
            error=std::max(error,std::fabs(x[j]-d.rows[i][j]));
            if (j<72) sum[j%3]+=.05*x[j];
        }
        for (int j=0;j<3;++j)
            drift=std::max(drift,std::fabs(sum[j]-x[j+72]-(j==2?0.:.25*x[75])));
    }
    if (m!=Empirical && !(r.bound<=.01 && drift<1e-9 && error<=r.bound+1e-9))
        throw std::runtime_error("validation");
    std::cout<<"R "<<trial<<' '<<m<<' '<<r.full*u.n*u.n*u.n<<' '<<r.direct<<' '<<r.attempted
             <<' '<<r.accepted<<' '<<r.stages<<' '<<r.blocks<<' '<<r.monitors<<' '<<r.checks
             <<' '<<r.charge(u.n)<<' '<<r.bound<<' '<<error<<' '<<drift<<' '<<r.failed<<' '<<r.us<<'\n';
    if (!trial && m==Guarded) {
        std::cout<<"B";
        for (int i:r.path) std::cout<<' '<<i;
        std::cout<<'\n';
    }
    if (!trial) for (const auto &x:r.rows) {
        std::cout<<"Y "<<m;
        for (double v:x) std::cout<<' '<<v;
        std::cout<<'\n';
    }
}
int main(int argc,char **argv) try {
    int reps=argc==2?std::stoi(argv[1]):1;
    if (reps<1 || reps>20) throw std::runtime_error("repeats");
    Input u=read_job();
    std::cout<<std::setprecision(17);
    // Compile and load every numerical kernel on a different specimen.
    Input warm{32,1234567,{}};
    Pulse w{}; w.duration=.075;
    w.fresh.fill({.5,.5,.2});
    warm.p.push_back(w);
    timed(warm,Direct);
    timed(warm,Empirical);
    timed(warm,Guarded);
    Report first[2];
    for (int t=0;t<reps;++t) {
        int a=(u.seed+t)%2;
        Report pair[2];
        pair[a]=timed(u,Method(a));
        pair[1-a]=timed(u,Method(1-a));
        for (int j=0;j<2;++j) {
            if (!t) first[j]=pair[j];
            else if (pair[j].rows!=first[j].rows || pair[j].bound!=first[j].bound ||
                     pair[j].path!=first[j].path || pair[j].charge(u.n)!=first[j].charge(u.n))
                throw std::runtime_error("irreproducible");
            show(u,pair[0],pair[j],j,t);
        }
    }
    show(u,first[0],timed(u,Empirical),Empirical,0);
    return 0;
} catch (const std::exception &e) {
    std::cerr<<"growth: "<<e.what()<<'\n';
    return 1;
}
