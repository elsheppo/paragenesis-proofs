// Development scan. Uses an approximate prefix. No acceptance scores.
#define ACTIVE_NO_MAIN
#include "active.cu"
#include "tight.cuh"
static void next(Engine &e,int j) {
    while(e.tick<j) {
        int span=std::min({j-e.tick,e.tick<12?1:e.tick/4+1,int(std::ceil(.002/e.dt))});
        e.propose(span,false);
        e.accept();
    }
}
int main() {
    int n,m,id;
    std::uint64_t seed;
    std::cout<<"n case t start h sought reached charged gain peak space rxn defect e t_err pass\n";
    while(std::cin>>id>>n>>seed>>m) {
        Engine e(n,seed);
        TubeWork tube(n);
        int total=0;
        for(int i=0;i<m;++i){
            Pulse p{};
            std::cin>>p.duration;
            for(auto &w:p.fresh) std::cin>>w.a>>w.b>>w.t;
            e.begin(p);
            total+=e.steps;
            if(i+1<m) next(e,e.steps);
        }
        for(double frac:{.42,.37,.33}){
            int j=e.steps-int(std::floor(e.steps*frac));
            next(e,j);
            e.save();
            for(double init:{.00145,.0010}){
                e.restore();
                tube.reset();
                Tube acc{};
                int cost=0;
                bool ok=true;
                while(e.tick<e.steps) {
                    double z=double(e.tick-j)/(e.steps-j);
                    double g=(e.steps-j)*e.dt*acc.peak;
                    double size=init*(1.+8.*z*z)*std::clamp(1.70-.17*g,.54,1.4);
                    if(e.tick==j)size=.001;
                    int span=std::min(e.steps-e.tick,int(std::ceil(size/e.dt)));
                    cost+=2*e.propose(span,true)+2;
                    double trial=1.3*acc.e+1.2e-5*(32./n);
                    Tube cand{};
                    for(int l=0;l<4;++l){
                        cand=tube.measure(e,span,acc,trial);
                        cost+=7;
                        if(cand.e<=trial || !(cand.e<.0022) || l==3) break;
                        trial=cand.e*1.10;
                    }
                    acc=cand;
                    if(!(acc.e<=trial && acc.e<.0022 && acc.t<.0022)){
                        ok=false;
                        break;
                    }
                    e.accept();
                }
                std::cout<<n<<' '<<id<<' '<<e.pulse.duration<<' '<<j*e.dt<<' '<<init
                         <<' '<<e.steps-j<<' '<<e.tick-j<<' '<<100.*((ok?e.steps-j:0)-cost-48)/total
                         <<' '<<acc.gain<<' '<<acc.peak<<' '<<acc.space<<' '<<acc.reaction
                         <<' '<<acc.defect<<' '<<acc.e<<' '<<acc.t<<' '<<int(ok)<<'\n';
            }
            e.restore();
        }

    }
    return 0;
}
