// Challenge two preparations with exactly the same probe on both initial layers.
#define TRAIN_CLOCK_RAYS
#include "review/launch_check.cpp"

struct Experiment:Flight {
    bool walls;
    explicit Experiment(int n, bool walls, int orientation):
        Flight(2,n,56.,1,0,512),walls(walls) {
        for(auto layer:{&z,&f}) for(auto q:{&layer->r,&layer->s})
            for(double &u:*q) u*=orientation;
    }
    void advance(){
        forward();
        if(walls) for(int j:{-112,112}) z.r[half+j*n]=z.s[half+j*n]=0.;
        swap(f,z);
    }
    void listen(int tick,int end){
        if(tick>=end-32*n && tick<=end) receive(z,tick,end);
    }
    array<double,4> read(){
        sortrecords();
        array<double,4> panel{};
        for(int i=0;i<4;i++){
            const Ray& r=radar[i];
            panel[0]+=.25*r.endpos();
            panel[1]+=.25*r.slope();
            panel[2]+=.25*r.phase.slope();
            panel[3]+=(i==0||i==3?-.5:.5)*(r.endpos()-16*r.slope());
        }
        radar={};other={};
        return panel;
    }
    // Local matter energy including the interaction, and centred momentum and charge.
    array<double,3> account(double x, double radius, bool beam=false)const{
        array<double,3> s{};
        for(int i=2;i<count-2;i++){
            if(abs((i-half)*h-x)>radius)continue;
            double u=vel(f.x,z.x,i,weight(i)),v=vel(f.y,z.y,i,weight(i));
            double rho=f.x[i]*f.x[i]+f.y[i]*f.y[i];
            auto bond=[&](auto &w){
                double a=(w[i]-w[i-1])*n,b=(w[i+1]-w[i])*n;
                return .5*(a*a+b*b);
            };
            s[0]+=h*(v*f.x[i]-u*f.y[i]);
            s[1]+=.5*h*(u*u+v*v+bond(f.x)+bond(f.y)+rho*(1-rho+rho*rho+
                                      gcouple*(f.r[i]*f.r[i]+f.s[i]*f.s[i])));
            s[2]-=h*(u*grad(f.x,i)+v*grad(f.y,i));
            if(beam){
                double b=1+.5*h*h*gcouple*rho;
                double ar=vel(f.r,z.r,i,b),bs=vel(f.s,z.s,i,b);
                s[1]+=.5*h*(ar*ar+bs*bs+bond(f.r)+bond(f.s));
                s[2]-=h*(ar*grad(f.r,i)+bs*grad(f.s,i));
            }
        }
        return s;
    }
    // Apply real radial velocities in a compact interval with zero cross-work
    // and zero integrated impulse. A three-dimensional basis leaves one direction.
    void prepare(double x,int mode){
        if(!mode) return;
        array<double,3> a{},b{},c{};
        auto basis=[&](int i){
            double y=((i-half)*h-x)/4;
            double e=abs(y)<1 ? pow(1-y*y,4) : 0.;
            return array<double,3>{e,y*e,y*y*e};
        };
        for(int i=3;i<count-3;i++){
            auto p=basis(i);
            double u=vel(f.x,z.x,i,weight(i)),v=vel(f.y,z.y,i,weight(i));
            for(int j=0;j<3;j++){
                a[j]+=p[j]*(u*f.x[i]+v*f.y[i]);
                b[j]+=p[j]*(grad(f.x,i)*f.x[i]+grad(f.y,i)*f.y[i]);
            }
        }
        for(int k=0;k<3;k++) c[k]=a[(k+1)%3]*b[(k+2)%3]-b[(k+1)%3]*a[(k+2)%3];
        vector<double> profile(count);
        double norm=0.;
        for(int i=3;i<count-3;i++){
            auto p=basis(i);
            for(int j=0;j<3;j++) profile[i]+=c[j]*p[j];
            norm+=h*profile[i]*profile[i]*(f.x[i]*f.x[i]+f.y[i]*f.y[i]);
        }
        if(!(norm>1.e-24)) throw runtime_error("degenerate velocity");
        for(int i=3;i<count-3;i++){
            double shift=mode*h*sqrt(.0002/norm)*profile[i];
            z.x[i]-=shift*f.x[i];
            z.y[i]-=shift*f.y[i];
        }
    }
    void probe(int rotation){
        if(rotation<0) return;
        double pi=acos(-1.),k=pi/4,norm=sqrt(.002/(35*56*k*k/128+5*pi*pi/(8*56)));
        for(int j:{0,1}){
            auto& field=j?z:f;
            for(int i=2;i<count-2;i++){
                double y=(i-half+j)*h+72;
                if(abs(y)>=28)continue;
                double amplitude=norm*pow(cos(pi*y/56),4);
                double x=amplitude*cos(k*y),v=amplitude*sin(k*y);
                field.r[i]+=(rotation==0 ? x : rotation==1 ? -v : -x);
                field.s[i]+=(rotation==0 ? v : rotation==1 ? x : -v);
            }
        }
    }
};

template<class T> void show(const T& a){for(double v:a) cout<<" "<<v;}
int main(int argc,char** argv){
    if(argc!=5)return 1;
    int n=stoi(argv[1]),wall=stoi(argv[2]),mode=stoi(argv[3]),pulse=stoi(argv[4]);
    Experiment a(n,wall,1),b(n,wall,-1);
    cout<<setprecision(17);
    for(auto *s:{&a,&b}){
        for(int t=1;t<=200*n;t++){s->advance();s->listen(t,200*n);}
        auto r=s->read();
        auto prior=s->account(r[0],12);
        s->prepare(r[0],mode);
        auto local=s->account(r[0],12);
        auto total=s->account(0,512,true);
        s->probe(pulse);
        auto after=s->account(0,512,true);
        cout<<"I";show(r);show(local);show(prior);show(total);show(after);cout<<"\n";
    }
    for(int t=200*n;t<=392*n;t++){
        if(t>200*n) for(auto *s:{&a,&b}){
            s->advance();
            s->listen(t,t<=344*n?344*n:392*n);
        }
        if(t==200*n||t==344*n||t==392*n){
            double body=0,beam=0;
            for(int i=0;i<a.count;i++){
                for(auto layers:{pair{&a.f,&b.f},pair{&a.z,&b.z}}){
                    auto &p=*layers.first,&q=*layers.second;
                    body=max(body,hypot(p.x[i]-q.x[i],p.y[i]-q.y[i]));
                    beam=max(beam,hypot(p.r[i]-q.r[i],p.s[i]-q.s[i]));
                }
            }
            cout<<"D "<<body<<" "<<beam<<"\n";
            if(t>200*n)for(auto *s:{&a,&b}){
                auto r=s->read();
                cout<<"F";show(r);show(s->account(r[0],12));show(s->account(0,512,true));cout<<"\n";
            }
        }
    }
}
