// Hybrid-36 encoding (PDB atom and residue numbers): round trips over all the
// ranges of widths 4 and 5, and the error messages.
#include "plumed/tools/h36.h"
#include <fstream>
#include <string>
#include <vector>

using namespace PLMD::h36;

static std::ofstream ofs;

static std::string msg(const char* e) {
  return e ? e : "ok";
}

static void encodeDecode(unsigned width,int value) {
  char buf[16];
  const char* e=hy36encode(width,value,buf);
  int back=0;
  const char* d=e ? e : hy36decode(width,buf,width,&back);
  ofs<<"width "<<width<<" value "<<value<<" -> \""<<buf<<"\" "<<msg(e);
  if(!e) {
    ofs<<" -> "<<back<<" "<<msg(d)<<(back==value?" (same)":" (DIFFERENT)");
  }
  ofs<<"\n";
}

static void decode(unsigned width,const std::string& s) {
  int result=-12345;
  const char* e=hy36decode(width,s.c_str(),s.size(),&result);
  ofs<<"decode width "<<width<<" \""<<s<<"\" -> "<<result<<" "<<msg(e)<<"\n";
}

int main() {
  ofs.open("output");
  // decimal, upper case and lower case ranges, with their limits
  const std::vector<int> v4= {-999,-1,0,1,9999,10000,10001,1223055,1223056,1223057,2436111};
  const std::vector<int> v5= {-9999,-1,0,99999,100000,100001,43770015,43770016,43770017,87440031};
  for(const auto v: v4) {
    encodeDecode(4,v);
  }
  for(const auto v: v5) {
    encodeDecode(5,v);
  }
  // out of range and unsupported widths
  encodeDecode(4,-1000);
  encodeDecode(4,2436112);
  encodeDecode(5,-10000);
  encodeDecode(5,87440032);
  encodeDecode(3,1);
  // a round trip over a whole range must be exact (checked every 997 values)
  unsigned bad=0;
  for(int v=-999; v<2436112; v+=997) {
    char buf[8];
    int back=0;
    if(hy36encode(4,v,buf) || hy36decode(4,buf,4,&back) || back!=v) {
      bad++;
    }
  }
  ofs<<"round trips with errors (width 4): "<<bad<<"\n";
  // decoding errors
  decode(4,"  12");
  decode(4,"-12 ");
  decode(4,"1-2 ");
  decode(4,"12a4");
  decode(4,"A00b");
  decode(4,"a00B");
  decode(4,"A1T5");
  decode(5,"A1T5");
  decode(3,"123");
  decode(3,"A12");
  decode(3,"a12");
  decode(4,std::string("1")+char(200)+"23");
  decode(4,std::string(1,char(200))+"123");
  return 0;
}
