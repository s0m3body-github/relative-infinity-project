// The same single matter channel as contact.cpp, with an isolated prehistory.
// Keep the full signal on both layers at the instant of adding the receiver.
#define CLOCK_CONTACT_LIBRARY
#include "contact.cpp"
using Beam=std::vector<C>;
struct Solo {
    int n,rate,left,right,size;
    double h,dt;
    Beam f,b,z;
    Solo(int grid,int scheme,int twice):
        n(grid),rate(n*scheme),left(151*rate+24*n),right(left+twice*n/2),size(right+left+1),
        h(1./n),dt(1./rate),f(size),b(size),z(size){}
    void step(){
        double d=dt*dt/2;
        for(int i=1;i<size-1;++i){
            double r=norm(f[i]),m=1+r*(3*r-2);
            C y=f[i+1]+f[i-1];
            if(rate==n) z[i]=y/(1+d*m)-b[i];
            else z[i]=(1.5-2*d*m)*f[i]+.25*y-b[i];
        }
    }
    void advance(){
        step();
        b.swap(f); f.swap(z);
    }
    void seed(int mid,double start,int edge){
        double w=.9,a=std::sqrt(1.-w*w),pi=std::acos(-1.);
        for(int i=mid-edge*n;i<=mid+edge*n;i++){
            double x=std::abs(i-mid)*h;
            double mask=x>=edge?0.:x<=edge-4?1.:std::pow(std::cos((x-edge+4)*pi/8),4);
            f[i]=mask*std::sqrt(2*a*a/(1.+std::sqrt(1.-4*a*a)*std::cosh(2*a*x)));
        }
        step();
        for(int i=mid-edge*n;i<=mid+edge*n;i++)
            b[i]=.5*z[i]-dt*C(start*std::cos(1.25*(i-mid)*h),w)*f[i];
    }
    void report(int epoch) {
        step();
        double e=0,q=0,p=0,away=0;
        for(int i=1;i<size-1;++i){
            double b2=norm(f[i]);
            C v=(z[i]-b[i])/(2*dt),u=(f[i+1]-f[i-1])/(2*h);
            double piece=h*.5*(norm(v)+norm((f[i+1]-f[i])/h)+b2*(1-b2+b2*b2));
            e+=piece; q+=h*imag(conj(f[i])*v); p-=h*real(conj(v)*u);
            if(std::min(std::abs(i-left),std::abs(i-right))>8*n) away+=piece;
        }
        std::cout<<"A "<<epoch<<" "<<e<<" "<<q<<" "<<p<<" "<<away<<"\n";
    }
    int execute(const std::string& kind){
        int edge=kind=="wide"?22:18;
        if(right-left<=2*edge*n+7*rate) throw std::invalid_argument("support");
        double start=kind=="quiet"?0.:kind=="half"?.04:kind=="reverse"?-.08:.08;
        seed(left,start,edge);
        Beam f0=f,b0=b;
        for(int older:{0,1}){
            f=f0; b=b0;
            report(-1);
            double advance_angle=0.;
            if(older){
                for(int j=0;j<7*rate;++j){
                    C old=f[left];
                    advance();
                    advance_angle+=arg(conj(old)*f[left]);
                }
            }
            double a=arg(f[left]);
            if(older&&kind=="reset"){
                f=f0; b=b0;
            }else if(older&&kind!="raw"){
                C phase=std::polar(1.,-a);
                for(int i=0;i<size;++i){f[i]*=phase;b[i]*=phase;}
            }
            for(int i=right-edge*n;i<=right+edge*n;i++)
                if(f[i]!=C{} || b[i]!=C{}) throw std::runtime_error("receiver occupied");
            report(-2);
            seed(right,0.,edge);
            if(older==0){
                receiver.assign(f.begin()+right-edge*n,f.begin()+right+edge*n+1);
                lower.assign(b.begin()+right-edge*n,b.begin()+right+edge*n+1);
            }
            double patch=0.;
            for(int i=0;i<=2*edge*n;i++){
                patch=std::max({patch,abs(f[right-edge*n+i]-receiver[i]),abs(b[right-edge*n+i]-lower[i])});
            }
            std::cout<<"I "<<advance_angle<<" "<<arg(f[left])<<" "<<patch<<" "<<abs(f[left])<<"\n";
            Counter local(f[right]);
            for(int k=0;k<=144*rate;++k){
                local.read(f[right]);
                if(k%(8*rate)==0) report(k/rate);
                if(k<144*rate) advance();
            }
            std::cout<<"R "<<local.cycles<<" "<<local.failed<<" "<<local.minimum<<" "<<local.maxstep;
            for(double d:local.samples) std::cout<<" "<<d;
            std::cout<<"\n";
        }
        return 0;
    }
    Beam receiver,lower;
};
int main(int argc,char** argv){
    if(argc!=5) return 2;
    std::cout<<std::setprecision(17);
    Solo lab(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]));
    return lab.execute(argv[4]);
}
