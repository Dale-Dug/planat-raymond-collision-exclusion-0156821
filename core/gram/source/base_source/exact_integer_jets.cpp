// Exact fixed-point Taylor jets. All input/product/sum overflow bounds checked
// independently by prepare_arb_boxes.py before this executable is run.
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <cstdint>
#include <string>
#include <algorithm>
using I=__int128_t;
std::string dec(I x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;std::string s;while(x){s.push_back('0'+x%10);x/=10;}if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){
 if(argc!=3)return 2;std::ifstream f(argv[1]);std::ofstream out(argv[2]);int K,B,A;f>>K>>B>>A;if(K<1||B<1||A!=35)return 3;
 std::vector<int> deg(A);for(int&d:deg)f>>d;
 std::array<int64_t,64> co,si;for(auto&x:co)f>>x;for(auto&x:si)f>>x;
 std::vector<std::array<int,4>> ks(K);std::vector<std::vector<int64_t>> weights(K,std::vector<int64_t>(A));
 for(int k=0;k<K;k++){for(int&x:ks[k])f>>x;for(auto&w:weights[k])f>>w;}
 for(int b=0;b<B;b++){
  std::array<int,4> odd;for(int&i:odd)f>>i;std::vector<I> J(A,0);
  for(int k=0;k<K;k++){
   int q=0;for(int a=0;a<4;a++)q+=ks[k][a]*odd[a];q%=64;if(q<0)q+=64;
   int64_t tr[4]={co[q],-si[q],-co[q],si[q]};
   for(int a=0;a<A;a++)J[a]+=I(weights[k][a])*I(tr[deg[a]]);
  }
  out<<b;for(I j:J)out<<' '<<dec(j);out<<'\n';
 }
 if(!f||!out)return 4;std::string junk;if(f>>junk)return 5;return 0;
}
