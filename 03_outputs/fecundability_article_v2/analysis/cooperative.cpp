// Model 2. Propagate expected cohort masses; a newly formed reproductive bond
// retains the same cooperation type until dissolution. No random sampling.
#include <algorithm>
#include <array>
#include <cmath>
#if defined(_WIN32)
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

constexpr int limit = 376, maxBlock = 50;
using Series = std::array<double, limit>;
struct AfterBirth {
    int lag = 0;
    double bonded[2]{}, single[2]{}, candidate[2][maxBlock]{};
};
struct Config {
    int d, n;
    double encounter, blockedEncounter;
    double keep[2];
    Series quality{}, weight{};
    AfterBirth returns[3]{};
};

API Config* configure(int d, double lowHazard, double ratio, int hyper,
                      double blockedFraction, int schedule, double speed, double encounter, int meanRecovery) {
    auto* c = new Config{};
    c->d=d; c->encounter=encounter; c->blockedEncounter=encounter*blockedFraction; c->n=schedule==2 ? 3 : 1;
    c->keep[0]=1-lowHazard; c->keep[1]=1-ratio*lowHazard;
    for (int a=1; a<limit; ++a) {
        c->quality[a]=hyper ? a/(a+360*std::log(2.)/speed) : -std::expm1(-a*speed/360);
        if (schedule==0) c->weight[a]=(a+9<=360);
        else for (int h=336;h<=384;h+=12) if (a+9<=h) c->weight[a]+=.2;
    }
    for (int i=0;i<c->n;++i) {
        auto& ret=c->returns[i];
        int blocked=9+meanRecovery+(c->n==3 ? 6*(i-1) : 0);
        ret.lag=blocked+1;
        for (int z=0;z<2;++z) {
            double b=1,u=0;
            for (int month=1;month<=blocked;++month) {
                u+=b*(1-c->keep[z]); b*=c->keep[z];
                double meetings=c->blockedEncounter*u; u-=meetings;
                ret.candidate[z][blocked-month+1]=meetings/c->n;
            }
            ret.bonded[z]=b/c->n; ret.single[z]=u/c->n;
        }
    }
    return c;
}
API void release(Config* cfg) { delete cfg; }

// Output by type (low, high): births, new bonds, adult new bonds;
// final value: first-ever conceptions in adulthood producing a credited birth.
API void evaluate(const Config* c, double juvenile, double adult, double* out) {
    Series conceptions[2]{}, ages{};
    double single=1, bonded[2]{}, neverMet=1, firstCandidate=0;
    std::fill(out,out+7,0.);
    for (int t=1;t<limit;++t) {
        for (int i=0;i<c->n;++i) {
            const auto& ret=c->returns[i];
            int past=t-ret.lag;
            if (past<1) continue;
            for (int z=0;z<2;++z) {
                double mass=conceptions[z][past];
                single+=mass*ret.single[z]; bonded[z]+=mass*ret.bonded[z];
                if(c->blockedEncounter>0) for(int a=1;a<ret.lag;++a) ages[a]+=mass*ret.candidate[z][a];
            }
        }
        for(int z=0;z<2;++z) {
            single+=bonded[z]*(1-c->keep[z]); bonded[z]*=c->keep[z];
        }
        ages[0]=single*c->encounter; single*=1-c->encounter;
        double p=t<=c->d ? juvenile : adult;
        double all=0, high=0;
        for(int a=t;a>=1;--a) {
            double mass=ages[a-1]; all+=mass; high+=c->quality[a]*mass;
            ages[a]=(1-p)*mass;
        }
        const double newBonds[2]={p*(all-high),p*high};
        for(int z=0;z<2;++z) {
            conceptions[z][t]=p*bonded[z]+newBonds[z]; bonded[z]*=1-p;
            out[z]+=c->weight[t]*conceptions[z][t];
            out[2+z]+=c->weight[t]*newBonds[z];
            if(t>c->d) out[4+z]+=c->weight[t]*newBonds[z];
        }
        firstCandidate+=neverMet*c->encounter; neverMet*=1-c->encounter;
        if(t>c->d) out[6]+=c->weight[t]*firstCandidate*p;
        firstCandidate*=1-p;
    }
}
