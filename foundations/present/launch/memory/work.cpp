// Append to the unmodified Experiment definition at build time.
int main(int argc,char** argv){
    if(argc!=3)return 2;
    std::cout<<std::setprecision(17);
    const int sixteenth=std::stoi(argv[1]);
    Experiment lab(64,(sixteenth+1)/2);
    lab.right=lab.left+lab.n*sixteenth/16;
    lab.execute(.001*std::stoi(argv[2]),"normal");
}
