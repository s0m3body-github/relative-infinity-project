// Use the original solver unchanged, including the first receiver's interpolation.
#define main archived_age_entry
#include "age.cpp"
#undef main

struct Quadrants: Solo {
    Quadrants(int grid,int scheme,int quarters):Solo(grid,scheme,(quarters+1)/2){
        right=left+quarters*n/4;
    }
    void sample(const std::string& kind){
        int edge=kind=="wide"?22:18;
        if(right-left<=2*edge*n+7*rate) throw std::invalid_argument("support");
        const double kick=kind=="half"?.04:kind=="reverse"?-.08:.08;
        seed(left,kick,edge);
        Beam saved=f,prior=b;
        for(int old:{0,1}){
            f=saved; b=prior;
            if(old){
                for(int j=0;j<7*rate;++j) advance();
                if(kind!="raw"){
                    C rot=std::polar(1.,-arg(f[left]));
                    for(int i=0;i<size;++i){ f[i]*=rot; b[i]*=rot; }
                }
            }
            seed(right,0.,edge);
            C axis=f[right],quad=C(0.,1.)*axis;
            std::array<Counter,4> read={Counter(axis),Counter(quad),Counter(-axis),Counter(-quad)};
            for(int j=0;j<=144*rate;++j){
                for(auto& c:read)c.read(f[right]);
                if(read[0].cycles==16 || j==144*rate)break;
                advance();
            }
            bool valid=true;
            for(auto& c:read)valid=valid&&!c.failed&&c.cycles==16;
            std::cout<<"R "<<valid;
            // The first positive quadrant crossing is cycle 1 of that detector.
            for(int k=48;k<=64;++k)
                std::cout<<" "<<read[k%4].samples[(k+3)/4-12];
            std::cout<<"\n";
        }
    }
};
int main(int argc,char** argv){
    if(argc!=5)return 2;
    std::cout<<std::setprecision(17);
    Quadrants lab(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]));
    lab.sample(argv[4]);
}
