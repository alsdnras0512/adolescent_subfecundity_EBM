// Control: hold the two retention hazards and their reference mixing weights
// fixed, but assign retention independently of cooperation at bond formation.
#include "cooperative.cpp"
API void shuffled(const Config* c,double juvenile,double adult,double stableShare,double* out) {
    Series births[2]{}, cooperation[2]{}, ages{};
    double single=1, bonded[2]{}, bondedCoop[2]{};
    std::fill(out,out+4,0.);
    for(int t=1;t<limit;++t) {
        for(int i=0;i<c->n;++i) {
            const auto& ret=c->returns[i];
            int past=t-ret.lag;
            if(past<1)continue;
            for(int z=0;z<2;++z) {
                double mass=births[z][past];
                single+=mass*ret.single[z];
                bonded[z]+=mass*ret.bonded[z];
                bondedCoop[z]+=cooperation[z][past]*ret.bonded[z];
                if(c->active)for(int a=1;a<ret.lag;++a)ages[a]+=mass*ret.candidate[z][a];
            }
        }
        for(int z=0;z<2;++z) {
            single+=bonded[z]*(1-c->keep[z]); bonded[z]*=c->keep[z]; bondedCoop[z]*=c->keep[z];
        }
        ages[0]=single*.2;single*=.8;
        double p=t<=c->d?juvenile:adult,all=0,high=0;
        for(int a=t;a>=1;--a) {
            double mass=ages[a-1];all+=mass;high+=mass*c->quality[a];ages[a]=(1-p)*mass;
        }
        for(int z=0;z<2;++z) {
            double share=z?stableShare:1-stableShare;
            births[z][t]=p*(bonded[z]+all*share);
            cooperation[z][t]=p*(bondedCoop[z]+high*share);
            bonded[z]*=1-p;bondedCoop[z]*=1-p;
            out[z]+=c->weight[t]*births[z][t];out[2+z]+=c->weight[t]*cooperation[z][t];
        }
    }
}
