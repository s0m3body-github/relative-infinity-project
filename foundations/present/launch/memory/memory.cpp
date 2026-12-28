// Reuse the exact single-field preparation, free flight and crossing counters.
#define main archived_age_entry
#include "../link/age.cpp"
#undef main

using Modes=std::array<double,8>;
struct Recorder {
    Modes q{},lower{};
    C release_increment{};
    std::array<C,8> released{};
    double reference,coupling;
    double attached=0.,stored=0.,reserve=0.,reaction=0.,largest=0.,work=0.;
    bool connected=true,omit;
    int tick=-1;
    Recorder(double target,double strength,bool missing):reference(target),coupling(strength),omit(missing){}

    // z on entry is the ordinary update without this port. Form the attached
    // centred velocities before opening the contact. No stale switch force.
    void evolve(Solo& u,int j,bool release){
        if(!connected) return;
        const double dt=u.dt, signal=norm(u.f[u.right])-reference;
        double effort=0.,free_energy=0.;
        Modes after{};
        attached=0.;
        for(int i=0;i<8;i++){
            const double w=(i+1)*.25, d=w*q[i]-coupling*signal;
            after[i]=2*q[i]-lower[i]-dt*dt*w*d;
            const double v=(after[i]-lower[i])/(2*dt);
            effort+=2*coupling*d;
            attached+=.5*(v*v+d*d);
            if(release){
                released[i]=C(w*q[i],v);
                free_energy+=.5*norm(released[i]);
            }
        }
        C force=omit?C{}:effort*u.f[u.right];
        const C dx=(u.f[u.right+1]-u.f[u.right-1])/(2*u.h);
        const double span=dt*((j==0||release)?.5:1.);
        const C old=u.b[u.right];
        C full=u.z[u.right]+(dt*dt/u.h)*force;
        work+=span*real(conj((full-old)/(2*dt))*force);
        reaction+=span*real(conj(force)*dx);
        largest=std::max(largest,attached);
        if(release){
            connected=false;
            tick=j;
            stored=free_energy;
            reserve=attached-stored;
            release_increment=(.5*dt*dt/u.h)*force;
            u.z[u.right]+=release_increment;
        }else{
            u.z[u.right]=full;
            lower=q; q=after;
        }
    }
};

struct Experiment:Solo{
    explicit Experiment(int pitch,int eighth):
        Solo(pitch,2,(eighth+3)/4){ right=left+(eighth*n)/8; }

    void account(int t,const Recorder& r)const{
        double e=0,q=0,p=0;
        for(int i=1;i<size-1;i++){
            const double rho=norm(f[i]);
            C at_release=(t==r.tick && i==right)?r.release_increment:C{};
            C v=(z[i]+at_release-b[i])/(2*dt);
            e+=.5*h*(norm(v)+norm((f[i+1]-f[i])/h)+rho*(1-rho+rho*rho));
            q+=h*imag(conj(f[i])*v);
            p-=.5*real(conj(v)*(f[i+1]-f[i-1]));
        }
        std::cout<<"A "<<t*dt<<" "<<e<<" "<<q<<" "<<p<<" "<<r.attached<<" "<<r.reaction<<"\n";
    }

    void acquire(double coupling,bool omit,bool report){
        C axis=f[right],quad=C(0.,1.)*axis;
        std::array<Counter,4> count={Counter(axis),Counter(quad),Counter(-axis),Counter(-quad)};
        Recorder port(norm(axis),coupling,omit);
        for(int j=0;j<=144*rate;++j){
            step();
            for(auto& c:count) c.read(f[right]);
            const bool release=port.connected && count[0].cycles==16;
            port.evolve(*this,j,release);
            if(report && (j%(24*rate)==0 || release)) account(j,port);
            if(!report && release) break;
            b.swap(f); f.swap(z);
        }
        for(const auto& c:count) if(c.failed||c.cycles!=16)
            throw std::runtime_error("incomplete or ambiguous phase");
        std::cout<<"R "<<port.tick*dt;
        for(int k=48;k<=64;k++) std::cout<<" "<<count[k%4].samples[(k+3)/4-12];
        std::cout<<"\n";
        if(!report)return;
        std::cout<<"M "<<port.stored<<" "<<port.reserve<<" "<<port.largest
                 <<" "<<port.work<<" "<<port.reaction;
        for(C v:port.released)std::cout<<" "<<real(v)<<" "<<imag(v);
        std::cout<<"\n";
    }

    void execute(double kick,const std::string& kind){
        const int edge=18;
        if(right-left<=2*edge*n+7*rate || n%8) throw std::invalid_argument("support");
        const double coupling=kind=="weak"?.025:kind=="strong"?.10:.05;
        seed(left,kick,edge);
        const Beam start=f,start_lower=b;
        for(int old:{0,1}){
            f=start; b=start_lower;
            if(old && kind!="reset"){
                for(int j=0;j<7*rate;++j)advance();
                C rot=std::polar(1.,-arg(f[left]));
                for(int i=0;i<size;++i){ f[i]*=rot; b[i]*=rot; }
            }
            for(int i=right-edge*n;i<=right+edge*n;i++)
                if(f[i]!=C{}||b[i]!=C{})throw std::runtime_error("signal already here");
            seed(right,0.,edge);
            Beam initial=f,previous=b;
            acquire(0.,false,false);
            f.swap(initial); b.swap(previous);
            acquire(coupling,kind=="omit",true);
        }
    }
};
int main(int argc,char** argv){
    if(argc!=5)return 2;
    std::cout<<std::setprecision(17);
    Experiment lab(std::stoi(argv[1]),std::stoi(argv[2]));
    lab.execute(.01*std::stoi(argv[3]),argv[4]);
}
