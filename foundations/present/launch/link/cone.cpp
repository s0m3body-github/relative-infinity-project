// Compare paired data on the entire complement of the discrete causal cone.
#define CLOCK_LINK_LIBRARY
#include "link.cpp"

struct Check {
    long long checked=0,misses=0;
    int first=-1;
    double peak=0.;
    void outside(const Site &p,const Site &q){
        ++checked;
        if(p!=q) ++misses;
    }
    void inspect(const Link &a,const Link &b,const Line &l,const Line &m,int tick){
        const int radius=20*a.n+tick;
        for(int i=0;i<a.origin-radius;++i) outside(l[i],m[i]);
        for(int i=a.origin+radius+1;i<a.size;++i) outside(l[i],m[i]);
        if(first<0 && l[a.end]!=m[b.end]) first=tick;
        peak=std::max(peak,std::abs(norm(l[a.end][1])-norm(m[b.end][1])));
    }
};
int main(int argc,char** argv){
    if(argc!=3) return 2;
    int n=std::stoi(argv[1]),s=std::stoi(argv[2]);
    Link a(n,s,56,90,0,"live"),b(n,s,56,90,1,"live");
    Check c,bad;
    c.inspect(a,b,a.prev,b.prev,0);
    // Test the same loop by seeding a local discrepancy on a disposable layer.
    b.next[b.end][1]+=C(.01,0.);
    bad.inspect(a,b,a.next,b.next,0);
    std::cout<<std::setprecision(17);
    for(int tick=0;tick<=n*s*a.stop;++tick){
        c.inspect(a,b,a.curr,b.curr,tick);
        if(tick%(s*n)==0){
            a.sample(tick/(s*n));
            b.sample(tick/(s*n));
        }
        a.step(); b.step();
        a.advance(); b.advance();
    }
    std::cout<<"Z "<<c.checked<<" "<<c.misses<<" "<<c.first<<" "<<c.peak<<" "<<bad.misses<<"\n";
}
