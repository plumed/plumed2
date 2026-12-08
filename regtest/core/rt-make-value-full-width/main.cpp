#include "plumed/core/Value.h"
#include <fstream>
#include <vector>
using namespace PLMD;

void check(std::ofstream& out, const char* label, unsigned width,
           const std::vector<std::vector<unsigned>>& columns) {
  Value matrix(nullptr,"matrix",false,{2,4});
  matrix.buildDataStore(false);
  matrix.reshapeMatrixStore(width);
  for(unsigned i=0; i<2*width; ++i) matrix.set(i,-999);
  for(unsigned row=0; row<2; ++row) {
    matrix.setMatrixBookeepingElement(row*(width+1),columns[row].size());
    for(unsigned k=0; k<columns[row].size(); ++k) {
      matrix.setMatrixBookeepingElement(row*(width+1)+k+1,columns[row][k]);
      matrix.set(row*width+k,10*(row*4+columns[row][k]+1));
    }
  }
  out << label << " values";
  for(unsigned i=0; i<8; ++i) out << " " << matrix.get(i,true);
  out << "\n";
  for(unsigned row=0; row<2; ++row) {
    for(unsigned k=0; k<columns[row].size(); ++k) {
      const unsigned logical=row*4+columns[row][k];
      matrix.addForce(logical,logical+1,true);
    }
  }
  out << label << " forces";
  for(unsigned i=0; i<2*width; ++i) out << " " << matrix.getForce(i);
  out << "\n";
  out << label << " stored";
  for(unsigned i=0; i<2*width; ++i) out << " " << matrix.get(i,false);
  out << "\n";
  if( columns[0].size()==4 && columns[1].size()==4 ) {
    out << label << " indices";
    for(unsigned i=0; i<8; ++i) out << " " << matrix.getIndexInStore(i);
    out << "\n";
  }
}

int main() {
  std::ofstream out("output");
  check(out,"identity",4,{{0,1,2,3},{0,1,2,3}});
  check(out,"permuted",4,{{2,0,3,1},{1,3,0,2}});
  check(out,"partial",4,{{2,0},{3}});
  check(out,"compact",2,{{3,1},{0,2}});
}
