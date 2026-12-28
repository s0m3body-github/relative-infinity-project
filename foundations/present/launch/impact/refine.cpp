// Independent continuum method of lines. State is (matter, beam) and velocities.
// Classical RK4 with centred seven-point differences. No calls to the submitted solver.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Line = std::vector<double>;
struct State {
    std::array<Line, 8> f;
    explicit State(int count) { for(auto &v:f) v.assign(count,0.); }
};

struct System {
    int n, m, size;
    double g, dt;
    State y, a, b, sum;

    System(int n, double D, int sign, bool train, int extra)
        : n(n), m((int(std::ceil(D))+248+extra)*n), size(2*m+1),
          g(train?10.:3.), dt(.5/n), y(size), a(size), b(size), sum(size) {
        double pi=std::acos(-1.), k=pi/4;
        double scale=std::sqrt((train?.2:.1)/(35*D*k*k/128 + 5*pi*pi/(8*D)));
        auto &q=y.f;
        for(int i=3;i<size-3;i++){
            double x=(i-m)/double(n);
            q[0][i]=std::sqrt(.32/(1+.6*std::cosh(.8*x)));
            q[5][i]=std::sqrt(.84)*q[0][i];
            for(int side:{1,-1}){
                if(train && side<0) continue;
                double z=side*x+D/2+20;
                if(std::abs(z)>=D/2) continue;
                double c=std::cos(pi*z/D);
                double env=scale*std::pow(c,4);
                double growth=4*pi/D*std::tan(pi*z/D)*env;
                double phi=k*z+(side<0 ? sign*pi/2 : 0);
                double u=std::cos(phi), v=std::sin(phi);
                q[2][i]=env*u;
                q[3][i]=env*v;
                q[6][i]=growth*u+k*env*v;
                q[7][i]=growth*v-k*env*u;
            }
        }
    }

    template<int K> void stage(const State& src, State& dest){
        double inverse=double(n)*n/180.;
        const auto &p=src.f;
        // All slopes at one stage use the same immutable field.
        for(int j=0;j<4;j++){
            const double *q=p[j].data(), *v=p[j+4].data();
            const double *x=p[0].data(), *z=p[1].data(), *r=p[2].data(), *s=p[3].data();
            const double *origin=y.f[j].data(), *speed=y.f[j+4].data();
            double *out=dest.f[j].data(), *next=dest.f[j+4].data();
            double *u=sum.f[j].data(), *w=sum.f[j+4].data();
            #pragma omp simd
            for(int i=3;i<size-3;i++){
                double rho=x[i]*x[i]+z[i]*z[i];
                double potential=j>=2 ? g*rho : 1-2*rho+3*rho*rho+g*(r[i]*r[i]+s[i]*s[i]);
                double lap=(2*(q[i-3]+q[i+3])-27*(q[i-2]+q[i+2])
                            +270*(q[i-1]+q[i+1])-490*q[i])*inverse;
                double slope=lap-potential*q[i];
                if constexpr(K==1){
                    u[i]=v[i]; w[i]=slope;
                }else if constexpr(K!=4){
                    u[i]+=2*v[i]; w[i]+=2*slope;
                }
                if constexpr(K!=4){
                    out[i]=origin[i]+dt*(K==3?1.:.5)*v[i];
                    next[i]=speed[i]+dt*(K==3?1.:.5)*slope;
                }else{
                    out[i]=origin[i]+dt/6*(u[i]+v[i]);
                    next[i]=speed[i]+dt/6*(w[i]+slope);
                }
            }
        }
    }

    void advance(){
        stage<1>(y,a); stage<2>(a,b); stage<3>(b,a); stage<4>(a,y);
    }

    void sample(std::ofstream& file, bool train){
        double peak=0.;
        int mid=m;
        for(int i=m-192*n;i<=m+192*n;++i){
            auto &q=y.f;
            double power=q[0][i]*q[0][i]+q[1][i]*q[1][i];
            if(!std::isfinite(power)) throw std::runtime_error("nonfinite field");
            if(train && power>peak){peak=power;mid=i;}
        }
        int range=(train?12:24)*n;
        for(int i=m-192*n;i<=m+192*n;++i){
            if(std::abs(i-mid)<range-3) continue;
            if(y.f[0][i]*y.f[0][i]+y.f[1][i]*y.f[1][i]>=.049)
                throw std::runtime_error("contour outside strip");
        }
        double centre=(mid-m)/double(n);
        file.write(reinterpret_cast<char*>(&centre),sizeof(double));
        for(int j:{0,1,4,5}){
            if(train && j>1) continue;
            file.write(reinterpret_cast<char*>(y.f[j].data()+mid-range),
                       (2*range+1)*sizeof(double));
        }
    }
};

int main(int argc, char** argv){
    if(argc!=7) return 1;
    int n=std::stoi(argv[1]), sign=std::stoi(argv[3]);
    double D=std::stod(argv[2]);
    bool train=std::stoi(argv[4]);
    System s(n,D,sign,train,std::stoi(argv[5]));
    int end=std::lround((D+208)*n);
    std::ofstream out(argv[6],std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    for(int tick=0;tick<=end;++tick){
        if(train || tick>=end-32*n-1) s.sample(out,train);
        if(tick<end){s.advance();s.advance();}
    }
}
