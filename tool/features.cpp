#include <iostream>
#include <fstream>
#include <string>
#include <array>
using namespace std;
int main(int argc,char** argv){
 if(argc!=2)return 1; ifstream f(argv[1]); if(!f)return 2;
 array<int,256> rc{},map{}; int n=0; for(int k=0;k<256;k++){int x=k,y=0; for(int j=0;j<4;j++){y=(y<<2)|(3-(x&3));x>>=2;}rc[k]=y;} for(int k=0;k<256;k++)if(k<=rc[k])map[k]=map[rc[k]]=n++;
 array<unsigned long long,136> c{};string line,name;long long len=0;int code=0,valid=0;
 auto emit=[&](){if(name.empty())return;cout<<name<<'\t'<<len;for(int i=0;i<n;i++)cout<<'\t'<<c[i];cout<<'\n';};
 while(getline(f,line)){if(!line.empty()&&line[0]=='>'){emit(); auto pos=line.find_first_of(" \t\r",1);name=line.substr(1,pos==string::npos?pos:pos-1);c.fill(0);len=0;code=valid=0;}else{for(char ch:line){int b;switch(ch){case 'A':case 'a':b=0;break;case 'C':case 'c':b=1;break;case 'G':case 'g':b=2;break;case 'T':case 't':b=3;break;case '\r':continue;default:b=-1;}len++;if(b<0){valid=0;code=0;continue;}code=((code<<2)|b)&255;if(++valid>=4){c[map[code]]++;valid=4;}}}}
 emit();
}
