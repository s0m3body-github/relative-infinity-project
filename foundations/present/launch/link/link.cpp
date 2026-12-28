// Two independent channels of the same matter and one shared wave.
// The phase label is used only to initialize the emitter. Nothing switches at a set time.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
using C = std::complex<double>;
using Site = std::array<C,3>;
using Line = std::vector<Site>;

struct Link {
    const int n, sub, distance, origin, end, size;
    const double h, dt, k;
    const bool omit;
    Line curr, prev, next;
    static constexpr int stop=144;

    Link(int grid,int scheme,int sep,int freq,int turns,const std::string& kind):
        n(grid),sub(scheme),distance(sep),origin((stop*sub+24)*n),
        end(origin+distance*n),size(origin+end+1),h(1./n),dt(h/sub),
        k(kind=="blind"?0.:kind=="weak"?.0625:.125),omit(kind=="omit"),
        curr(size),prev(size),next(size){
        if((sub!=1&&sub!=2)||n<4||sep<=40) throw std::invalid_argument("domain");
        const double w=freq/100., a=std::sqrt(1-w*w), pi=std::acos(-1.);
        const C rotation=kind=="rotate"?C(0.,1.):C(1.,0.);
        for(int i=1;i<size-1;++i){
            for(int j:{0,1}){
                if(!j&&kind=="absent") continue;
                const double r=std::abs(i-(j?end:origin))*h;
                if(r>=20.) continue;
                const double taper=r<=16.?1.:std::pow(std::cos((r-16.)*pi/8),4);
                const double profile=std::sqrt(2*a*a/(1.+std::sqrt(1.-4*a*a)*std::cosh(2*a*r)));
                const double angle=j?0.:-pi*turns/8;
                curr[i][j]=rotation*std::polar(taper*profile,angle);
            }
        }
        // Choose the lower layer so the centred initial velocity is i omega psi.
        // On the wave this sets both the initial value and velocity to zero.
        step();
        for(int i=1;i<size-1;++i)
            for(int j=0;j<3;++j) prev[i][j]=.5*next[i][j]-C(0.,dt*w)*curr[i][j];
    }
    void step(){
        const double d=.5*dt*dt;
        for(int i=1;i<size-1;++i){
            const auto &r=curr[i];
            const double b0=norm(r[0]),b1=norm(r[1]),s0=omit?0.:1.;
            const double m0=1+b0*(3*b0-2)+s0*(norm(r[2]-k*r[0])+k*k*b0);
            const double m1=1+b1*(3*b1-2)+norm(r[2]-k*r[1])+k*k*b1;
            const double g0=k*b0,g1=k*b1;
            Site z;
            if(sub==1){
                // Solve (I+h^2 H_i/2)(new + old) = left + right.
                const double a0=1./(1.+d*m0),a1=1./(1.+d*m1);
                const C y0=a0*(curr[i-1][0]+curr[i+1][0]);
                const C y1=a1*(curr[i-1][1]+curr[i+1][1]);
                const double den=1.+d*(b0+b1)-d*d*(s0*g0*g0*a0+g1*g1*a1);
                z[2]=(curr[i-1][2]+curr[i+1][2]+d*(g0*y0+g1*y1))/den;
                z[0]=y0+d*s0*g0*a0*z[2];
                z[1]=y1+d*g1*a1*z[2];
            }else{
                // Independent explicit leapfrog, Courant number 1/2.
                for(int j=0;j<3;++j)
                    z[j]=1.5*r[j]+.25*(curr[i-1][j]+curr[i+1][j]);
                z[0]-=dt*dt*(m0*r[0]-s0*g0*r[2]);
                z[1]-=dt*dt*(m1*r[1]-g1*r[2]);
                z[2]-=dt*dt*((b0+b1)*r[2]-g0*r[0]-g1*r[1]);
            }
            for(int j=0;j<3;++j) next[i][j]=z[j]-prev[i][j];
        }
    }
    void advance(){
        prev.swap(curr);
        curr.swap(next);
    }
    void account(int t) const {
        std::array<double,3> e{},q{},p{},pos{},mass{};
        double interaction=0;
        for(int i=1;i<size-1;++i){
            const Site& u=curr[i];
            for(int j=0;j<3;++j){
                C v=(next[i][j]-prev[i][j])/(2*dt);
                C dx=(curr[i+1][j]-curr[i-1][j])/(2*h);
                e[j]+=.5*h*(norm(v)+norm((curr[i+1][j]-u[j])/h));
                q[j]+=h*imag(conj(u[j])*v);
                p[j]-=h*real(conj(v)*dx);
                if(j!=2){
                    double b=norm(u[j]);
                    e[j]+=.5*h*b*(1.-b+b*b);
                    interaction+=.5*h*b*norm(u[2]-k*u[j]);
                    pos[j]+=(i-(j?end:origin))*h*b;
                    mass[j]+=b;
                }
            }
        }
        std::cout<<"A "<<t;
        for(const auto &vec:{e,q,p}) for(double x:vec) std::cout<<" "<<x;
        std::cout<<" "<<interaction;
        for(int j:{0,1}) std::cout<<" "<<(mass[j]?pos[j]/mass[j]:0.);
        std::cout<<"\n";
    }
    void sample(int t) const{
        const C z=conj(curr[end][1])*curr[end][2];
        std::cout<<"R "<<t<<" "<<norm(curr[end][1])<<" "<<real(z)<<" "<<imag(z)
                 <<" "<<norm(curr[end-n][1])<<" "<<norm(curr[end+n][1])<<"\n";
    }
};

#ifndef CLOCK_LINK_LIBRARY
int main(int argc,char** argv){
    if(argc!=7) return 2;
    std::cout<<std::setprecision(17);
    Link f(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),
           std::stoi(argv[4]),std::stoi(argv[5]),argv[6]);
    int rate=f.n*f.sub;
    for(int tick=0;tick<=f.stop*rate;++tick){
        f.step();
        if(tick%rate==0) f.sample(tick/rate);
        if(tick%(8*rate)==0) f.account(tick/rate);
        f.advance();
    }
}
#endif
