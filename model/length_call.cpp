// RAMBO: first calibrated ONT tract-length model.
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <numeric>
using byte=unsigned char;
static int base(byte b){switch(b){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;case '-':return 4;default:return -1;}}
#include <string>
#include <fstream>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <array>
#include <map>
#include <cmath>
static std::unordered_map<std::string,std::array<double,9>> model;
static std::unordered_set<std::string> contexts;
extern "C" int setupcore(const char* path,const char* cp){
 model.clear();contexts.clear();std::ifstream doc(cp),f(path); std::string k,cl;int t;while(doc>>k)contexts.insert(k);
 while(f>>k>>cl>>t){std::array<double,9> a;for(int i=0;i<9;i++)f>>a[i];model[k+" "+cl+" "+std::to_string(t)]=a;}return (int)model.size();}
static char complement(char a){switch(a){case 'A':return 'T';case 'C':return 'G';case 'G':return 'C';case 'T':return 'A';default:return a;}}
static std::string revc(std::string s){std::reverse(s.begin(),s.end());for(char& a:s)a=complement(a);return s;}
static void region(const byte* X,const byte* Q,int L,const int* ix,int n,byte* core,byte* rel,int policy){
 if(n<6||!policy)return;
 std::string guide;std::vector<int> pos;for(int j=0;j<L;j++)if(core[j]!='-'){guide+=char(core[j]);pos.push_back(j);}
 for(int a=0;a<(int)guide.size();){
  int b=a+1;char ch=guide[a];while(b<(int)guide.size()&&guide[b]==ch)++b;int old=b-a;int aa=a;a=b;
  if(old<4||old>20||base(ch)<0||aa<6||b+6>(int)guide.size())continue;
  std::string l=guide.substr(aa-6,6),r=guide.substr(b,6);if(l.find_first_not_of("ACGT")!=std::string::npos||r.find_first_not_of("ACGT")!=std::string::npos)continue;
  const int lo=pos[aa-1]+1,hi=pos[b];int from=pos[std::max(0,aa-10)],to=pos[std::min((int)pos.size()-1,b+9)];
  std::vector<int> ct(65,0);int votes=0;
  for(int u=0;u<n;u++){
   int i=ix[u];const byte* sx=X+(long)i*L;std::string s;s.reserve(hi-lo+24);
   for(int j=from;j<=to;j++)if(sx[j]!='-')s+=char(sx[j]);
   size_t k=s.find(l);int len=-1;bool many=false;
   while(k!=std::string::npos){size_t v=k+l.size(),end=v;while(end<s.size()&&s[end]==ch)end++;
    if(end-v<65&&s.compare(end,r.size(),r)==0){if(len>=0){many=true;break;}len=int(end-v);}
    k=s.find(l,k+1);}
   if(!many&&len>=0){ct[len]++;votes++;}
  }
  if(votes<6)continue;
  int k=old;
  if(policy==1){int loMed=0,hiMed=0,c=0;for(int i=0;i<65;i++){c+=ct[i];if(c>(votes-1)/2){loMed=i;break;}}c=0;for(int i=0;i<65;i++){c+=ct[i];if(c>votes/2){hiMed=i;break;}}k=std::clamp(old,loMed,hiMed);}
  else if(policy==2){int best=0,next=0,bk=-1;for(int j=0;j<65;j++){if(ct[j]>best){next=best;best=ct[j];bk=j;}else if(ct[j]>next)next=ct[j];}if(best>=next+2)k=bk;}
  else if(policy==3){if(aa<12||b+12>(int)guide.size())continue;
   std::string l12=guide.substr(aa-12,12),r12=guide.substr(b,12);
   if(l12.find_first_not_of("ACGT")!=std::string::npos||r12.find_first_not_of("ACGT")!=std::string::npos)continue;
   std::string w=std::min(l12+"|"+r12,revc(r12)+"|"+revc(l12));if(!contexts.count(w))w="*";
   std::string pre=w+" "+((ch=='A'||ch=='T')?"AT":"CG")+" ";
   if(!model.count(pre+std::to_string(old)))continue;
   int bk=-1;double best=-1e300,second=-1e300;int scored=0;
   for(int j=std::max(4,old-2);j<=std::min(20,old+2);j++){auto it=model.find(pre+std::to_string(j));if(it==model.end())continue;
    double lk=0;for(int v=0;v<65;v++)if(ct[v])lk+=ct[v]*it->second[std::clamp(v-j+4,0,8)];
    lk*=std::min(1.,20./votes);scored++;if(lk>best){second=best;best=lk;bk=j;}else if(lk>second)second=lk;}
   if(scored>=2&&best-second>=std::log(10.))k=bk;
  }
  if(k==old||k<=0||std::abs(k-old)>2||std::max(k,old)<5)continue;
  std::vector<std::array<int,4>> opts;
  for(int j=lo;j<hi;j++){
   if((k>old&&core[j]!='-')||(k<old&&core[j]!=ch))continue;
   int bv=0,gv=0;for(int u=0;u<n;u++){int i=ix[u];byte v=X[(long)i*L+j];if(v=='-')gv++;else if(v==ch&&Q[(long)i*L+j]>=15)bv++;}
   if(k>old&&bv<3)continue;
   opts.push_back({k>old?gv-bv:bv-gv,j,bv,gv});}
  if((int)opts.size()<std::abs(k-old))continue;
  std::sort(opts.begin(),opts.end());for(int u=0;u<std::abs(k-old);u++){auto s=opts[u];int j=s[1];core[j]=k>old?ch:'-';if(rel)rel[j]=(k>old?s[2]:s[3])>=3;}
 }
}

// [[Rcpp::export]]
std::string rambo_tract_lengths(std::string consensus, Rcpp::CharacterVector reads,
                               Rcpp::CharacterVector quals, std::string dir) {
  static std::string loaded;
  if (loaded != dir) {
    if (setupcore((dir+"/model.tsv").c_str(),(dir+"/known_contexts.txt").c_str()) != 11393 ||
        contexts.size() != 813) Rcpp::stop("Incomplete ONT length model in " + dir);
    loaded=dir;
  }
  const int n=reads.size(), L=consensus.size();
  if (quals.size()!=n) Rcpp::stop("Cluster reads and qualities differ in number.");
  if (!L || n<6) return consensus;
  std::vector<byte> x(size_t(n)*L), q(x.size());
  std::vector<int> ix(n);std::iota(ix.begin(),ix.end(),0);
  for (int i=0;i<n;++i) {
    std::string s=Rcpp::as<std::string>(reads[i]), t=Rcpp::as<std::string>(quals[i]);
    if (int(s.size())!=L || int(t.size())!=L) Rcpp::stop("Read, quality and consensus widths differ.");
    for (int j=0;j<L;++j) {size_t k=size_t(i)*L+j;x[k]=s[j];q[k]=std::max(0,int(t[j])-33);}
  }
  region(x.data(),q.data(),L,ix.data(),n,reinterpret_cast<byte*>(&consensus[0]),nullptr,3);
  return consensus;
}
