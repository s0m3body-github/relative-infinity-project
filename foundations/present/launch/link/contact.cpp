#define CLOCK_LINK_LIBRARY
#include "link.cpp"

// This receiver is fixed at the original right core. Its input consists only
// of one site. Neither a coordinate clock nor a phase label enters the rule.
struct Counter {
    C reference;
    std::array<C,4> history{};
    std::array<double,5> samples{};
    int cycles=0,used=0;
    double minimum=1.,maxstep=0.;
    bool failed=false;
    explicit Counter(C seed):reference(conj(seed)/abs(seed)){}
    C interpolate(double t) const {
        auto [a,b,c,d]=history;
        return b+t*((-2.*a-3.*b+6.*c-d)/6.+t*((a-2.*b+c)/2.+t*(d-3.*c+3.*b-a)/6.));
    }
    void read(C value){
        if(cycles==16) return;
        C z=reference*value;
        minimum=std::min(minimum,norm(z));
        if(used){
            double step=arg(conj(history[3])*z);
            if(!(step>0. && step<1. && norm(z)>1.e-6)) failed=true;
            maxstep=std::max(maxstep,step);
        }
        for(int i=1;i<4;i++) history[i-1]=history[i];
        history[3]=z;
        ++used;
        if(used<4 || imag(history[1])>=0 || imag(history[2])<0 || real(history[2])<=0) return;
        ++cycles;
        if(cycles<12) return;
        double low=0,high=1;
        for(int i=0;i<45;i++){
            double t=.5*(low+high);
            if(imag(interpolate(t))>=0) high=t; else low=t;
        }
        samples[cycles-12]=norm(interpolate(high));
    }
};

struct Contact: Link {
    int station,hand;
    double kick=0.;
    Contact(int grid,int scheme,int sep,int turns,const std::string& kind):
      Link(grid,scheme,sep,kind=="main"?96:90,kind=="main"?0:turns,kind=="link"?"live":"blind"),
      station(end),hand(1){
        if(kind=="link"||kind=="blind") return;
        // Put both compact cores in a single channel. The unused fields stay zero.
        const bool flip=kind=="flip";
        station=flip?origin:end;
        const int sender=flip?end:origin;
        const double w=kind=="main"?.96:.90,a=std::sqrt(1.-w*w);
        const double eps=kind=="mild"?.04:kind=="quiet"?0.:.08;
        const double r0=kind=="wide"?20.:16.;
        const C rotation=kind=="rotate"?C(0.,1.):C(1.,0.);
        const double pi=std::acos(-1.);
        const C tag=std::polar(1.,-pi*(kind=="main"?0:turns)/8);
        for(int i=1;i<size-1;++i){
            curr[i]={};
            prev[i]={};
            const double x=(i-sender)*h;
            const bool source=std::abs(x)<r0+4;
            const double r=source?std::abs(x):std::abs(i-station)*h;
            if(r>=r0+4 || (source&&kind=="missing")) continue;
            const double taper=r<=r0?1.:std::pow(std::cos((r-r0)*pi/8),4);
            const double f=std::sqrt(2*a*a/(1.+std::sqrt(1.-4*a*a)*std::cosh(2*a*r)));
            curr[i][hand]=rotation*(source?tag:C(1.,0.))*taper*f;
        }
        step();
        for(int i=1;i<size-1;++i){
            const double x=(i-sender)*h;
            double v=std::abs(x)<r0+4 ? eps*std::cos(1.25*x):0.;
            prev[i][hand]=.5*next[i][hand]-dt*C(v,w)*curr[i][hand];
            kick+=.5*h*v*v*norm(curr[i][hand]);
        }
    }
};

#ifndef CLOCK_CONTACT_LIBRARY
int main(int argc,char** argv){
    if(argc!=6) return 2;
    std::cout<<std::setprecision(17);
    Contact f(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),argv[5]);
    Counter receiver(f.curr[f.station][f.hand]);
    std::array<double,5> times{};
    int rate=f.n*f.sub;
    for(int tick=0;tick<=f.stop*rate;++tick){
        f.step();
        const int old=receiver.cycles;
        receiver.read(f.curr[f.station][f.hand]);
        if(receiver.cycles>old && receiver.cycles>=12) times[receiver.cycles-12]=tick*f.dt;
        if(tick%(8*rate)==0) f.account(tick/rate);
        f.advance();
    }
    std::cout<<"R";
    for(double d:receiver.samples) std::cout<<" "<<d;
    std::cout<<"\nI "<<receiver.cycles<<" "<<receiver.failed<<" "<<receiver.minimum<<" "
             <<receiver.maxstep<<" "<<f.kick;
    for(double d:times) std::cout<<" "<<d;
    std::cout<<"\n";
}
#endif
