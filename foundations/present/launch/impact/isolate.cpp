// The probe support and the retained radiation are disjoint at preparation.
#define TRAIN_CLOCK_RAYS
#include "review/launch_check.cpp"
struct Separated:Flight {
    bool reflect;
    Separated(int n,bool w):Flight(2,n,56.,1,0,512),reflect(w){}
    array<double,4> follow(int start,int end){
        for(int tick=start*n+1;tick<=end*n;++tick){
            forward();
            if(reflect) for(int s:{-1,1}) z.r[half+s*112*n]=z.s[half+s*112*n]=0.;
            swap(f,z);
            if(tick>=(end-32)*n)receive(z,tick,end*n);
        }
        sortrecords();
        array<double,4> out{};
        for(int j=0;j<4;j++){
            auto &r=radar[j];
            out[0]+=.25*r.endpos();
            out[1]+=.25*r.slope();
            out[2]+=.25*r.phase.slope();
            out[3]+=(j==0||j==3?-.5:.5)*(r.endpos()-16*r.slope());
        }
        radar={};other={};
        return out;
    }
    void clear(double centre,bool inside,int orientation){
        for(auto layer:{&z,&f}) for(int i=0;i<count;++i){
            double x=(i-half)*h;
            double mask=((4<=x&&x<=32) || (inside&&abs(x-centre)<=16))?0.:orientation;
            layer->r[i]*=mask;
            layer->s[i]*=mask;
        }
    }
    void input(int p){
        if(p<0)return;
        double pi=acos(-1.),k=pi/4,norm=sqrt(.002/(35*24*k*k/128+5*pi*pi/(8*24)));
        for(int past:{0,1}){
            auto& layer=past?z:f;
            for(int i=0;i<count;++i){
                double y=(half-i+past)*h+18.;
                if(abs(y)>=12)continue;
                if(abs(layer.r[i])+abs(layer.s[i])!=0.)throw runtime_error("overlap");
                double env=norm*pow(cos(pi*y/24),4),u=env*cos(k*y),v=env*sin(k*y);
                layer.r[i]=p%2?-v:u;
                layer.s[i]=p%2?u:v;
                if(p>=2){layer.r[i]*=-1;layer.s[i]*=-1;}
            }
        }
    }
    array<double,2> local(double centre)const{
        double energy=0,charge=0;
        for(int i=2;i<count-2;i++){
            if(abs((i-half)*h-centre)>12)continue;
            double u=vel(f.x,z.x,i,weight(i)),v=vel(f.y,z.y,i,weight(i));
            double rho=f.x[i]*f.x[i]+f.y[i]*f.y[i];
            auto bond=[&](auto &w){
                double left=(w[i]-w[i-1])*n,right=(w[i+1]-w[i])*n;
                return .5*(left*left+right*right);
            };
            energy+=.5*h*(u*u+v*v+bond(f.x)+bond(f.y)+rho*(1-rho+rho*rho+
                        gcouple*(f.r[i]*f.r[i]+f.s[i]*f.s[i])));
            charge+=h*(f.x[i]*v-f.y[i]*u);
        }
        return {charge,energy};
    }
};
template<class T> void print(const T& a){for(double v:a)cout<<" "<<v;}
int main(int argc,char** argv){
    if(argc!=5)return 1;
    int n=stoi(argv[1]),wall=stoi(argv[2]),clear=stoi(argv[3]),pulse=stoi(argv[4]);
    Separated a(n,wall);
    auto prior=a.follow(0,200);
    Separated b=a;
    cout<<setprecision(17);
    // Changing the sign of the whole launch beam commutes with the prefix.
    for(Separated *s:{&a,&b}){
        s->clear(prior[0],clear,s==&a?1:-1);
        auto local=s->local(prior[0]);
        cout<<"I"; print(prior); print(local);
        s->dump(0);
        double energy=s->e0,momentum=s->p0;
        cout<<" "<<s->q0<<" "<<energy<<" "<<momentum;
        s->input(pulse);
        s->dump(0);
        cout<<" "<<s->q0<<" "<<s->e0<<" "<<s->p0<<" "<<s->e0-energy
            <<" "<<s->p0-momentum<<"\n";
    }
    double interior=0,exterior=0;
    for(int i=0;i<a.count;++i){
        double &err=abs((i-a.half)*a.h-prior[0])<=16?interior:exterior;
        err=max({err,hypot(a.f.r[i]-b.f.r[i],a.f.s[i]-b.f.s[i]),
                     hypot(a.z.r[i]-b.z.r[i],a.z.s[i]-b.z.s[i])});
    }
    cout<<"D "<<interior<<" "<<exterior<<"\n";
    for(Separated *s:{&a,&b}){
        cout<<"F";
        print(s->follow(200,344));
        print(s->follow(344,392));
        cout<<"\n";
    }
}
