#include "plumed/tools/Pbc.h"
#include "plumed/tools/Random.h"
#include <array>
#include <fstream>
#include <vector>

using namespace PLMD;

namespace {

void checkReusedBox(std::ostream& out) {
  const std::array<Tensor,4> boxes {
    Tensor(4,0,0,0.2,4,0,0.1,0.1,4),
    Tensor(4,0,0,3.6,0.6,0,0,0,4),
    Tensor(4,0,0,0,6,0,0,0,8),
    Tensor(40,0,0,36,6,0,0,0,40)
  };
  // After wrapping the first link by component, it retains fractions (0.24, 0.24, 0).
  // In the skewed cells a further shift by a difference of lattice vectors shortens it.
  const std::array<Vector,4> scaled {
    Vector(0.12,-0.07,0.15),Vector(1.36,-0.83,0.15),
    Vector(-0.04,1.19,-0.32),Vector(1.58,-0.69,1.27)
  };
  const std::array<unsigned,3> parent {0,0,1};
  const std::array<unsigned,3> child {1,2,3};

  Pbc pbc;
  for(std::size_t i=0; i<boxes.size(); ++i) {
    pbc.setBox(boxes[i]);
    std::vector<Vector> original(scaled.size());
    for(std::size_t j=0; j<scaled.size(); ++j) {
      original[j]=pbc.scaledToReal(scaled[j]);
    }
    const Vector firstImage=pbc.distance(original[0],original[1]);
    const Vector rounded=pbc.scaledToReal(Vector(0.24,0.24,0));
    const bool shorterImage=modulo(rounded)-modulo(firstImage)>1e-6;

    std::vector<Vector> chain(original), tree(original);
    pbc.makeWhole(chain,parent.size());
    pbc.makeWhole(tree,parent.size(),parent.data(),child.data());
    auto wrongImage=[&](const std::vector<Vector>& rebuilt, const unsigned a, const unsigned b) {
      return modulo(rebuilt[b]-rebuilt[a]-pbc.distance(original[a],original[b]))>1e-10;
    };
    unsigned wrongChain=0, wrongTree=0;
    for(unsigned j=0; j<parent.size(); ++j) {
      wrongChain+=wrongImage(chain,j,j+1);
      wrongTree+=wrongImage(tree,parent[j],child[j]);
    }
    out<<"reused box "<<i+1<<": shorter image than component rounding "
       <<(shorterImage ? "yes" : "no")<<", "<<wrongChain
       <<" wrong chain links, "<<wrongTree<<" wrong tree links\n";
  }
}

}

// Pbc::makeWhole: the chain on one thread (single pass) must move every atom by the
// same lattice vector as the same chain given as a tree (three passes), each link must
// be the minimum image distance of the original positions, and each move must be by
// lattice vectors. With strict IEEE arithmetic (e.g. gcc, clang) the two paths give the
// same positions bit by bit; with a fast floating-point model (e.g. icpx's default) the
// sums of the moves in triclinic boxes may be rounded differently, so the positions
// are compared up to rounding.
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
    unsigned differentShift=0, different=0, wrongLinks=0, moved=0, notExact=0;
    for(unsigned i=0; i<c.natoms; ++i) {
      // the lattice shift of each atom, in the two paths
      const Vector sc=matmul(chain[i]-orig[i],pbc.getInvBox());
      const Vector st=matmul(tree[i]-orig[i],pbc.getInvBox());
      // rounding of the positions: a few ulps of the largest term of the move
      const double tol=1e-12*(1.0+modulo(orig[i])+modulo(tree[i]-orig[i]));
      for(unsigned k=0; k<3; ++k) {
        if(std::nearbyint(sc[k])!=std::nearbyint(st[k])) {
          differentShift++;
        }
        if(std::fabs(chain[i][k]-tree[i][k])>tol) {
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
       <<", chain and tree differ in "<<differentShift<<" lattice shifts and "<<different<<" coordinates (beyond rounding), "
       <<wrongLinks<<" links not at the minimum image, "<<notExact<<" moves not by lattice vectors\n";
  }
  checkReusedBox(ofs);
  return 0;
}
