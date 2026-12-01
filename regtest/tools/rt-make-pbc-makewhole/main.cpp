#include "plumed/tools/Pbc.h"
#include "plumed/tools/Random.h"
#include <fstream>
#include <vector>

using namespace PLMD;

// Pbc::makeWhole: the chain on one thread (single pass) must give the same
// positions, bit by bit, as the same chain given as a tree (three passes), and each
// link must be the minimum image distance of the original positions.
int main() {
  std::ofstream ofs("output");
  Random rnd;
  struct Case {
    const char* name;
    Tensor box;
    double spread; // positions in [0,spread) times the box diagonal
    unsigned natoms;
  };
  const double L=4.0;
  std::vector<Case> cases;
  cases.push_back({"orthorhombic, short links",Tensor(L,0,0,0,1.5*L,0,0,0,2*L),0.05,500});
  cases.push_back({"orthorhombic, box-spanning",Tensor(L,0,0,0,1.5*L,0,0,0,2*L),1.0,500});
  cases.push_back({"orthorhombic, far images",Tensor(L,0,0,0,1.5*L,0,0,0,2*L),40.0,500});
  cases.push_back({"triclinic, short links",Tensor(L,0,0,0.3*L,L,0,-0.2*L,0.4*L,L),0.05,500});
  cases.push_back({"triclinic, box-spanning",Tensor(L,0,0,0.3*L,L,0,-0.2*L,0.4*L,L),1.0,500});
  cases.push_back({"triclinic, far images",Tensor(L,0,0,0.3*L,L,0,-0.2*L,0.4*L,L),40.0,500});
  cases.push_back({"orthorhombic, two atoms",Tensor(L,0,0,0,L,0,0,0,L),1.0,2});
  for(const auto & c : cases) {
    Pbc pbc;
    pbc.setBox(c.box);
    std::vector<Vector> orig(c.natoms);
    for(auto & p : orig) {
      for(unsigned k=0; k<3; ++k) {
        p[k]=c.spread*c.box(k,k)*rnd.RandU01();
      }
    }
    // two atoms beyond the range of the rounding (|scaled distance| > 1e6): distance() is used
    if(c.natoms>100) {
      orig[50][0]+=3e6*L;
      orig[51][1]-=5e6*L;
    }
    std::vector<unsigned> parent(c.natoms), child(c.natoms);
    for(unsigned l=0; l+1<c.natoms; ++l) {
      parent[l]=l;
      child[l]=l+1;
    }
    std::vector<Vector> chain(orig), tree(orig);
    pbc.makeWhole(chain,c.natoms-1);
    pbc.makeWhole(tree,c.natoms-1,parent.data(),child.data());
    unsigned different=0, wrongLinks=0, moved=0, notExact=0;
    for(unsigned i=0; i<c.natoms; ++i) {
      for(unsigned k=0; k<3; ++k) {
        if(chain[i][k]!=tree[i][k]) {
          different++;
        }
      }
      if(chain[i][0]!=orig[i][0] || chain[i][1]!=orig[i][1] || chain[i][2]!=orig[i][2]) {
        moved++;
        // a moved atom is moved by lattice vectors
        const Vector s=matmul(chain[i]-orig[i],pbc.getInvBox());
        for(unsigned k=0; k<3; ++k) {
          if(std::fabs(s[k]-std::nearbyint(s[k]))>1e-6) {
            notExact++;
          }
        }
      }
      if(i>0) {
        const Vector d=pbc.distance(orig[i-1],orig[i]);
        const Vector e=chain[i]-chain[i-1];
        if(modulo(d-e)>1e-6*(1.0+modulo(chain[i]))) {
          wrongLinks++;
        }
      }
    }
    ofs<<c.name<<": "<<c.natoms<<" atoms, moved "<<(moved>0 ? "some" : "none")
       <<", chain differs from tree in "<<different<<" coordinates, "
       <<wrongLinks<<" links not at the minimum image, "<<notExact<<" moves not by lattice vectors\n";
  }
  return 0;
}
