// Independent numerical check of the pulse-pair experiments in Relative Infinity.
// Rebuild with g++ -O3 -march=native -std=c++17 launch_check.cpp -o launch_check
// Usage: ./launch_check method n D phase [extra] [halfwidth]
// method 2 = original two-layer scheme. 4 = symmetric 4th order split.
// n = inverse mesh spacing, D = pulse duration, phase +1 or -1 in quarter turns.
// The default is the balanced u=1, a=0.4, g=3, energy 0.2 case.
// The separate train driver selects a single incident beam and g=10.
// See README for the distinction between diagnostics and accessible records.
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace std;
struct Field {
    vector<double> x,y,r,s;  // real and imaginary parts of matter, then light
    Field(int m):x(m),y(m),r(m),s(m) {}
};
struct Track {
    double st=0,sx=0,stt=0,stx=0;
    int m=0;
    void put(double t,double x){st+=t;sx+=x;stt+=t*t;stx+=t*x;++m;}
    double slope() const {if(m<8) throw runtime_error("track missing");return (m*stx-st*sx)/(m*stt-st*st);}
    double endpos() const {return (sx-slope()*st)/m;}
};
struct Gate {
    int a,b; // inclusive site indices
    double q0=0,c0=0,bulk=0,edge=0,source=0,loss=0,qsrc=0,left=0,right=0;
    Gate(int i,int j):a(i),b(j){}
};
struct Flight {
    const int order,n,half,count,pol,early,steps,unit;
    const double h,dur,dt,gcouple;
    Field f,z,prev; // z is previous field for method 2, velocity for method 4
    vector<Gate> gates;
    struct Ray {
        Track pos,phase;
        int previous=-1000000, first=1000000;
        double angle=0, gap=0, rawtime=0, firstT=0;
        struct Arrival {double t,x,phi;int tag;};
        vector<Arrival> readings;
        void add(double t,double x,double phi,int tag){readings.push_back({t,x,phi,tag});}
        void process(){
            sort(readings.begin(),readings.end(),[](auto a,auto b){return a.t<b.t;});
            for(auto r:readings) consume(r.t,r.x,r.phi,r.tag);
        }
        void consume(double t,double x,double phi,int tag){
            if(pos.m){
                if(previous>=tag)throw runtime_error("ambiguous or repeated ray");
                gap=max(gap, t-rawtime);
                phi=angle+remainder(phi-angle,2*acos(-1.));
            }else {first=tag;firstT=t;}
            previous=tag;angle=phi;rawtime=t;
            pos.put(t,x);phase.put(t,phi);
        }
        double slope()const{
            if(firstT > -31 || rawtime < -1 || gap>1)throw runtime_error("gap in edge sampling");
            return pos.slope();
        }
        double endpos()const{return pos.endpos();}
    };
    array<Ray,4> radar{};
    struct Readout {
        Track energy,charge;
        double pmin=99,pmax=-99,meanP=0,maxbeamP=0,adv=0,edge=0;
    };
    array<Readout,3> samples{};
    array<array<Ray,4>,2> other{};
    // Independent continuum diagnostic evaluated on the numerical solution.
    // Trapezoidal crops with exact endpoints, fixed at x=-2.75 (or mirror).
    // E is total energy, including the interaction. At u=1 total energy flux
    // equals total momentum density. Track min and max at every output tick.
    void measure(int t,int end){
        double T=32., time=(t-end)*h, y=(time+T)/T;
        double gain=6*y*(1-y)*h/T;
        for(int k=0;k<3;++k){
            auto& out=samples[k];
            const int mid=half-lround(pol*2.75*n),l=mid-(8+4*k)*n,r=mid+(8+4*k)*n;
            double pm=0,pb=0,ee=0,xe=0,qq=0,xq=0,fl=0,fr=0;
            for(int i=l;i<=r;++i){
                double x=(i-half)*h, w=weight(i),rho=f.x[i]*f.x[i]+f.y[i]*f.y[i];
                double b=1+.5*gcouple*h*h*rho, amount=(i==l||i==r)?.5*h:h;
                double u=vel(f.x,z.x,i,w),v=vel(f.y,z.y,i,w),ar=vel(f.r,z.r,i,b),bs=vel(f.s,z.s,i,b);
                double ux=grad(f.x,i),uy=grad(f.y,i),rx=grad(f.r,i),sx=grad(f.s,i);
                double p=-u*ux-v*uy,light=-ar*rx-bs*sx;
                double e=.5*(u*u+v*v+ar*ar+bs*bs+ux*ux+uy*uy+rx*rx+sx*sx+
                             rho*(1+rho*(rho-1)+gcouple*(f.r[i]*f.r[i]+f.s[i]*f.s[i])));
                double q=f.x[i]*v-f.y[i]*u;
                pm+=amount*p;pb+=amount*light;ee+=amount*e;xe+=amount*x*e;
                qq+=amount*q;xq+=amount*x*q;
                if(i==l)fl=p+light;
                if(i==r)fr=p+light;
            }
            double cen=xe/ee;
            out.pmin=min(out.pmin,pm);out.pmax=max(out.pmax,pm);
            out.meanP+=pm*h/T*((t==end||t==end-32*n)?.5:1.);
            out.maxbeamP=max(out.maxbeamP,abs(pb));
            out.energy.put(time,cen);out.charge.put(time,xq/qq);
            out.adv+=gain*(pm+pb)/ee;
            out.edge+=gain*(((l-half)*h-cen)*fl-((r-half)*h-cen)*fr)/ee;
        }
    }
    double p0=0,q0=0,e0=0;
    Flight(int method,int mesh,double D,int sense,int extra,int box,bool one=false):
      order(method),n(mesh),half(box*n),count(2*half+1),pol(sense),
      early(lround((D+112)*n)),steps(early+(48+extra)*n),unit(48*n),
      h(1./n),dur(D),dt(h/2),gcouple(one?10.:3.),f(count),z(count),prev(count) {
        if((order!=2&&order!=4)||abs(pol)!=1||n<4||abs((D+112)*n-early)>1e-8||n%4||extra%48||
           extra<0||box<2*D+186+extra) throw runtime_error("check input and clearance");
        prep(f,0,false); prep(z,order==2?-h:0,order==4);
    }
    void prep(Field& b,double t,bool vel){
        const double a=.4, w=sqrt(1-a*a),pi=acos(-1.),k=pi/4;
        const double norm=sqrt((gcouple==10?.2:.1)/(35*k*k*dur/128+5*pi*pi/(8*dur)));
        for(int i=2;i<count-2;i++){
            double x=(i-half)*h;
            double m=abs(x)>240?0.:sqrt(.32/(1+.6*cosh(.8*x)));
            b.x[i]=vel?0.:m*cos(w*t); b.y[i]=vel?w*m:m*sin(w*t);
            for (int dir:{1,-1}){
                if(gcouple==10 && dir<0)continue;
                double y=dir*x+20+dur/2-t;
                if(abs(y)>=dur/2) continue;
                double arg=pi*y/dur,c=cos(arg),a0=norm*c*c*c*c;
                double ap=-4*norm*c*c*c*sin(arg)*pi/dur;
                double cs=cos(k*y),sn=sin(k*y);
                double u=vel?(-ap*cs+k*a0*sn):a0*cs;
                double v=vel?(-ap*sn-k*a0*cs):a0*sn;
                b.r[i]+=dir>0?u:-pol*v;
                b.s[i]+=dir>0?v:pol*u;
            }
        }
    }
    // f(t+h) replaces z(t-h). f still holds the layer at t.
    void forward(){
        double d=.5*h*h;
        #pragma omp simd
        for(int i=2;i<count-2;i++){
            double m=f.x[i]*f.x[i]+f.y[i]*f.y[i];
            double a=1/(1+d*(1+m*(3*m-2)+gcouple*(f.r[i]*f.r[i]+f.s[i]*f.s[i])));
            double b=1/(1+gcouple*d*m);
            z.x[i]=(f.x[i-1]+f.x[i+1])*a-z.x[i];
            z.y[i]=(f.y[i-1]+f.y[i+1])*a-z.y[i];
            z.r[i]=(f.r[i-1]+f.r[i+1])*b-z.r[i];
            z.s[i]=(f.s[i-1]+f.s[i+1])*b-z.s[i];
        }
    }
    double weight(int i) const {
        double m=f.x[i]*f.x[i]+f.y[i]*f.y[i];
        return 1+.5*h*h*(1+m*(3*m-2)+gcouple*(f.r[i]*f.r[i]+f.s[i]*f.s[i]));
    }
    // Links in the signed graph Laplacian. Their orientation is left to right.
    double link(int i,int s,double coef) const {
        return -coef*n*(f.x[i]*f.y[i+s]-f.y[i]*f.x[i+s]);
    }
    void flux(double span){
        for(Gate& g:gates){
            double inside=0,left=0,right=0,border=0,source=0,qs=0;
            for(int s=1;s<=(order==2?1:2);++s){
                double coef=order==2?1.:(s==1?4./3:-1./12);
                double sum=0;
                for(int i=g.a;i<=g.b-s;++i) sum+=link(i,s,coef);
                inside+=s*h*sum;
                for(int k=0;k<s;++k){
                    int l=g.a+k,r=g.b-k;
                    double jl=link(l-s,s,coef),jr=link(r,s,coef);
                    left+=jl; right+=jr;
                    border+=((l-half)*h-g.c0)*jl-((r-half)*h-g.c0)*jr;
                }
            }
            if(order==2) for(int i=g.a;i<=g.b;++i){
                double corr=(1-1/weight(i))*(link(i,1,1)-link(i-1,1,1));
                source+=((i-half)*h-g.c0)*corr;qs+=corr;
            }
            g.bulk+=span*inside;g.edge+=span*border;g.source+=span*source;
            g.loss+=span*(right-left);g.qsrc+=span*qs;g.left+=span*left;g.right+=span*right;
        }
    }
    // Fourth-order centred differences and a symmetric triple composition.
    double lap(const vector<double>& a,int i) const {
        return (n*n/12.)*(16*(a[i-1]+a[i+1])-30*a[i]-a[i-2]-a[i+2]);
    }
    void split(double tau,bool sample){
        if(sample)flux(tau);
        #pragma omp simd
        for(int i=2;i<count-2;++i){
            double m=f.x[i]*f.x[i]+f.y[i]*f.y[i],b=gcouple*m;
            double a=1+m*(3*m-2)+gcouple*(f.r[i]*f.r[i]+f.s[i]*f.s[i]);
            z.x[i]+=tau*(lap(f.x,i)-a*f.x[i]);
            z.y[i]+=tau*(lap(f.y,i)-a*f.y[i]);
            z.r[i]+=tau*(lap(f.r,i)-b*f.r[i]);
            z.s[i]+=tau*(lap(f.s,i)-b*f.s[i]);
        }
    }
    void drift(double tau){
        #pragma omp simd
        for(int i=2;i<count-2;++i){
            f.x[i]+=tau*z.x[i];f.y[i]+=tau*z.y[i];
            f.r[i]+=tau*z.r[i];f.s[i]+=tau*z.s[i];
        }
    }
    void step4(bool sample){
        // Drift-kick-drift symmetric second order steps, coefficients b,d,b.
        double b=dt/(2-cbrt(2.)),d=dt-2*b;
        drift(.5*b);split(b,sample);drift(.5*(b+d));split(d,sample);
        drift(.5*(d+b));split(b,sample);drift(.5*b);
    }
    void receive(const Field& old,int tick,int end){
        // Both light ray directions, one record per intensity change.
        // Match the source's corrected event time at the crossing.
        for(int which=0;which<3;++which){
        double level=which==0?.1:(which==1?.075:.05);
        auto& coll=which==0?radar:other[which-1];
        for(int i=half-192*n+1;i<half+192*n;++i){
            double r=f.x[i]*f.x[i]+f.y[i]*f.y[i];
            for(int dir:{-1,1}){
                int j=i-dir;
                double prevI=old.x[j]*old.x[j]+old.y[j]*old.y[j];
                if((prevI>=level)==(r>=level)) continue;
                double frac=(level-r)/(prevI-r);
                double t=(tick-end-frac)*h;
                if(t>=-32 && t<=0){
                    double x=(i-half-dir*frac)*h;
                    double angle=atan2((1-frac)*f.y[i]+frac*old.y[j],(1-frac)*f.x[i]+frac*old.x[j]);
                    int tag=tick-dir*(i-half)-192*n;
                    coll[(dir>0?2:0)+(r>=level)].add(t,x,angle,tag);
                }
            }
        }
    }
    }
    double vel(const vector<double>& a,const vector<double>& v,int i,double factor) const {
        if(order==4)return v[i];
        return .5*n*((a[i-1]+a[i+1])/factor-2*v[i]);
    }
    double grad(const vector<double>& a,int i) const {
        if(order==2)return .5*n*(a[i+1]-a[i-1]);
        return n/12.*(8*(a[i+1]-a[i-1])+a[i-2]-a[i+2]);
    }
    double grad2(const vector<double>& a,int i) const {
        double u=n*(a[i+1]-a[i]),v=n*(a[i+2]-a[i]);
        return order==2?u*u:4./3*u*u-v*v/12.;
    }
    pair<double,double> region(int l,int r) const {
        double q=0,m=0;
        for(int i=l;i<=r;++i){
            double w=weight(i);
            double piece=h*(f.x[i]*vel(f.y,z.y,i,w)-f.y[i]*vel(f.x,z.x,i,w));
            q+=piece;m+=piece*(i-half)*h;
        }
        return {q,m/q};
    }
    // Spatial phase delay of a rigidly translating profile at a common time.
    // Index 0 and 3 refer to the left edge, 1 and 2 to the right edge.
    void phasechecks(int tick){
        for(int k=0;k<3;++k){
            const auto& tr=k==0?radar:other[k-1];
            double width=0,omega=0,vr=0,sn=0,cs=0;
            for(int j=0;j<4;++j){
                int side=j==0||j==3?-1:1;
                width+=.5*side*(tr[j].pos.endpos()-16*tr[j].slope());
                omega+=.25*tr[j].phase.slope();
                vr+=.25*tr[j].slope();
            }
            for(int j:{0,2}){
                const auto& a=tr[j==0?1:2].phase;
                const auto& b=tr[j==0?0:3].phase;
                double diff=a.endpos()-b.endpos()-16*(a.slope()-b.slope());
                sn+=sin(diff);cs+=cos(diff);
            }
            if(hypot(sn,cs)<1.9)throw runtime_error("inconsistent phases across stations");
            double delta=atan2(sn,cs);
            double ratio=-delta/(width*omega);
            double vph=2*ratio/(1+sqrt(1+4*ratio*ratio));
            double residual=delta+omega*width*vr/(1-vr*vr);
            cout<<"F "<<tick*h-dur<<" "<<(.1-.025*k)<<" "<<vr<<" "<<vph<<" "<<width
                <<" "<<omega<<" "<<delta<<" "<<residual<<"\n";
        }
    }
    void calibrate(double v){
        double shift=320,lor=1/sqrt(1-v*v),omega=sqrt(.84);
        int limit=int(shift*n);
        for(int t=limit-32*n-1;t<=limit;++t){
            for(int i=half-192*n;i<=half+192*n;++i){
                double x=(i-half)*h,T=t*h-shift;
                double amp=sqrt(.32/(1+.6*cosh(.8*lor*(x-v*T))));
                double theta=omega*lor*(T-v*x);
                f.x[i]=amp*cos(theta);f.y[i]=amp*sin(theta);
            }
            if(t>=limit-32*n)receive(prev,t,limit);
            swap(f,prev);
        }
        cout<<setprecision(15)<<"A "<<n<<" "<<v<<"\n";
        sortrecords(); phasechecks(limit);
    }
    void sortrecords(){
        for(auto& line:radar)line.process();
        for(auto& group:other)for(auto& line:group)line.process();
    }
    void dump(int tick){
        double center=0,vr=0;
        if(tick>0){
            sortrecords();
            for(auto& line:radar){center+=.25*line.endpos();vr+=.25*line.slope();}
            cout<<"V "<<tick*h-dur<<" "<<vr;
            for(auto& set:other){
                double alt=0;
                for(auto& line:set)alt+=.25*line.slope();
                cout<<" "<<alt;
            }
            cout<<"\n";
            for(int k=0;k<3;++k){
                auto& s=samples[k];
                cout<<"C "<<tick*h-dur<<" "<<8+4*k<<" "<<s.pmin<<" "<<s.pmax<<" "<<s.meanP<<" "<<s.maxbeamP
                  <<" "<<s.charge.slope()<<" "<<s.energy.slope()<<" "<<s.adv<<" "<<s.edge<<" "<<s.energy.slope()-s.adv-s.edge<<"\n";
            }
            phasechecks(tick);
            radar={};other={};samples={};
        }
        double p=0,beam=0,q=0,e=0,vertex=0;
        array<double,3> pc{};
        for(int i=2;i<count-2;++i){
            double rho=f.x[i]*f.x[i]+f.y[i]*f.y[i], w=weight(i),a=1+.5*gcouple*h*h*rho;
            double ux=vel(f.x,z.x,i,w),uy=vel(f.y,z.y,i,w);
            double ur=vel(f.r,z.r,i,a),us=vel(f.s,z.s,i,a);
            double pi=-h*(ux*grad(f.x,i)+uy*grad(f.y,i));
            p+=pi;beam-=h*(ur*grad(f.r,i)+us*grad(f.s,i));
            q+=h*(f.x[i]*uy-f.y[i]*ux);
            vertex+=.5*gcouple*h*rho*(f.r[i]*f.r[i]+f.s[i]*f.s[i]);
            e+=.5*h*(ux*ux+uy*uy+ur*ur+us*us+grad2(f.x,i)+grad2(f.y,i)+
                grad2(f.r,i)+grad2(f.s,i)+rho*(1-rho+rho*rho));
            for(int k=0;k<3;++k) if(abs((i-half)*h-center)<=8+4*k)pc[k]+=pi;
        }
        e+=vertex;
        if(!tick){p0=p+beam;e0=e;q0=q;return;}
        cout<<"P "<<tick*h-dur<<" "<<vr<<" "<<center<<" "<<p<<" "<<beam
            <<" "<<p+beam-p0<<" "<<q-q0<<" "<<e-e0<<" "<<vertex;
        for(double pp:pc)cout<<" "<<pp;
        cout<<"\n";
        if(tick==early){
            for(int offset:{0,int(lround(center*n))})for(int r:{6,8,10,12,14,16,18,20,24,28,32}){
                gates.emplace_back(half+offset-r*n,half+offset+r*n);
                auto& g=gates.back(); auto u=region(g.a,g.b);g.q0=u.first;g.c0=u.second;
            }
        }
    }
    void report(){
        for(auto& g:gates){
            auto u=region(g.a,g.b);
            double den=48*u.first,delta=(u.second-g.c0)/48;
            double f0=g.bulk/den, f1=g.edge/den, f2=g.source/den;
            cout<<"Q "<<((g.a+g.b)*.5-half)*h<<" "<<.5*(g.b-g.a)*h
                <<" "<<g.q0<<" "<<u.first<<" "<<g.c0<<" "<<u.second<<" "<<delta
                <<" "<<f0<<" "<<f1<<" "<<f2<<" "<<delta-f0-f1-f2
                <<" "<<u.first-g.q0+g.loss-g.qsrc<<" "<<g.left<<" "<<g.right<<"\n";
        }
    }
    void run(){
        cout<<setprecision(15)<<"M "<<order<<" "<<n<<" "<<dur<<" "<<pol<<"\n";
        dump(0);
        for(int t=0;t<=steps;++t){
            int end= t<=early ? early : early+((t-early+unit-1)/unit)*unit;
            if(t>=end-32*n && t<=end){receive(order==2?z:prev,t,end);measure(t,end);}
            if(t==end)dump(t);
            bool measure=t>=early&&t<early+unit;
            if(order==2){
                if(measure||t==early+unit)flux((t==early||t==early+unit)?.5*h:h);
                if(t==early+unit)report();
                if(t<steps){forward();swap(z,f);}
            }else{
                if(t==early+unit)report();
                if(t<steps){
                    if(t>=end-32*n-1||t==end) {
                        copy(f.x.begin()+half-192*n,f.x.begin()+half+192*n+1,prev.x.begin()+half-192*n);
                        copy(f.y.begin()+half-192*n,f.y.begin()+half+192*n+1,prev.y.begin()+half-192*n);
                    }
                    step4(measure);step4(measure);
                }
            }
        }
    }
};
#ifndef TRAIN_CLOCK_RAYS
int main(int argc,char**arg){
    if(argc==2 && string(arg[1])=="calibrate"){
        for(double v:{-.331, -.0002,0.,.0002,.331})
            for(int n:{8,16,32,64,128}){
                Flight x(2,n,208.,1,0,704);
                x.calibrate(v);
            }
        return 0;
    }
    if(argc<5||argc>7)return 1;
    int extra=argc>=6?atoi(arg[5]):0;
    Flight s(atoi(arg[1]),atoi(arg[2]),atof(arg[3]),atoi(arg[4]),extra,argc==7?atoi(arg[6]):704+extra);
    s.run();
}
#endif
