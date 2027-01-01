// Policy replacement in the locked clean-start comparison. Input and output
// layout, cost model and rollback implementation are inherited unchanged.
static std::vector<int> plan(const Input &u) {
    std::vector<int> cuts;
    for (const Pulse &p:u.p) cuts.push_back(int(std::ceil(p.duration*(10*u.n*u.n+256))));
    if (u.n<32) return cuts;
    int j=int(u.p.size())-1;
    const Pulse &p=u.p[j];
    double skew=0.;
    int live=0;
    bool mild=true;
    for (auto w:p.fresh) if(w.a>=0) {
        ++live;
        skew+=(w.a-w.b)*(w.a-w.b);
        if (std::max(w.a,w.b)>.39) mild=false;
    }
    if (p.duration>=.25) {
        double share=live>=14 && skew<=.1156*live ? .485 :
                    (live>=14 && skew<=.2809*live ? .418 :(j?.36:.37));
        cuts[j]-=int(std::floor(share*cuts[j]));
    } else if(j>0 && u.p[j-1].duration>=.105 &&
             (p.duration<=1e-5 || (p.duration<=.020 && mild))) {
        cuts[j-1]-=int(std::floor(.32*cuts[j-1]));
        cuts[j]=0;
    } else if(p.duration>=.06) {
        cuts[j]-=int(std::floor(.39*cuts[j]));
    }
    return cuts;
}

static int interval(const Engine &e, int start, Tube acc) {
    if (e.steps-e.tick==1) return 1;
    double z=double(e.tick-start)/(e.steps-start);
    double h;
    if (e.pulse.duration>=.25) {
        double horizon=(e.steps-start)*e.dt;
        double growth=std::min(9.,.8*(acc.gain/(z+.04))+.2*acc.peak*horizon);
        double projected=std::max(acc.e,.35*acc.t)*std::exp((1.-z)*growth)/std::sqrt(z+.02);
        double hazard=acc.peak*horizon;
        double base=std::clamp(.00152-.000086*hazard,.00089,.00136)*std::clamp(1.70-.17*hazard,.54,1.4);
        double limit=hazard>4.8?1.01+.85*z:1.22+.75*z;
        double rate=std::clamp(std::sqrt(std::sqrt(.000145/std::max(projected,1e-15))),.81,std::min(limit,1.68));
        h=(e.tick==start?.001:base*rate*(1.+7.*z*z))*(e.n>=64?1.:1.6);
    } else if (start==0) {
        h=(e.n>=64?.00033:.00065)*(1.+3.*z);
    } else h=(e.n>=64?.001:.00155)*(1.+2.*z*z);
    return std::min(e.tick/6+1,int(std::min(std::ceil(h/e.dt),double(e.steps-e.tick))));
}
