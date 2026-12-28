// Append to the original Experiment definition before compiling.
int main(int argc,char** argv){
    if(argc!=4)return 2;
    std::cout<<std::setprecision(17);
    const int pitch=std::stoi(argv[1]), units=std::stoi(argv[2]);
    if(pitch%32) return 2;
    Experiment lab(pitch,(units+3)/4);
    lab.right=lab.left+lab.n*units/32;
    lab.execute(.001*std::stoi(argv[3]),"normal");
}
