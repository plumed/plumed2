/*
 * NeighborListSkin::exceeded() finds an atom that moved more than the skin allows wherever it is
 * in the list, also when the box changes or the search is shared among the threads (here from 2048 atoms per thread).
 */
#include "plumed/tools/NeighborListSkin.h"
#include "plumed/tools/OpenMP.h"
#include "plumed/tools/Pbc.h"
#include "plumed/tools/Tensor.h"
#include "plumed/tools/Vector.h"
#include <fstream>
#include <vector>

using namespace PLMD;

int main() {
  std::ofstream out("output");
  // the last block of atoms is not full
  const unsigned natoms=10*2048+100;
  const double box=4.0;
  std::vector<Vector> reference(natoms);
  for(unsigned i=0; i<natoms; ++i) {
    reference[i]=Vector(0.01*(i%400),0.013*(i%300),0.017*(i%200));
  }
  const std::vector<unsigned> atoms= {0,1,2047,2048,4096,10000,10*2048-1,10*2048,natoms-1};
  Pbc pbc;
  pbc.setBox(Tensor(box,0.0,0.0, 0.0,box,0.0, 0.0,0.0,box));

  // the first call reads PLUMED_NUM_THREADS, that otherwise would replace the numbers set below
  OpenMP::getNumThreads();
  for(const unsigned threads : {
        1,2,3
      }) {
    OpenMP::setNumThreads(threads);
    out<<"threads "<<OpenMP::getNumThreads()<<"\n";
    for(const bool periodic : {
          false,true
        }) {
      const Pbc* const usedPbc=periodic ? &pbc : nullptr;
      // an atom can move by 0.1 before the list is rebuilt
      NeighborListSkin skin;
      skin.setSkin(0.2,1.0);
      skin.save(reference,usedPbc);

      std::vector<Vector> positions(reference);
      for(auto & p : positions) {
        p[0]+=0.09;
      }
      out<<"  periodic "<<periodic<<": small displacements "<<skin.exceeded(positions,usedPbc);

      unsigned found=0;
      for(const unsigned i : atoms) {
        const Vector saved=positions[i];
        positions[i][1]+=0.09;
        found+=skin.exceeded(positions,usedPbc);
        positions[i]=saved;
      }
      out<<", one atom moved "<<found<<" of "<<atoms.size();

      // atoms wrapped by the MD code: they moved only without periodic boundary conditions
      for(unsigned i=0; i<natoms; i+=3) {
        positions[i][2]-=box;
      }
      out<<", wrapped atoms "<<skin.exceeded(positions,usedPbc)<<"\n";
    }

    // a triclinic box that changes: atoms that follow it (row vectors, multiplied by change) are not displaced, but
    // the displacement allowed to the others is smaller
    const Tensor triclinic(4.0,0.0,0.0, 0.7,4.2,0.0, -0.6,0.5,3.8);
    const Tensor change(1.01,0.004,0.0, -0.003,0.99,0.002, 0.005,0.0,1.008);
    Pbc before, after;
    before.setBox(triclinic);
    after.setBox(matmul(triclinic,change));
    NeighborListSkin skin;
    skin.setSkin(0.2,1.0);
    skin.save(reference,&before);
    std::vector<Vector> positions(natoms);
    for(unsigned i=0; i<natoms; ++i) {
      positions[i]=matmul(reference[i],change);
    }
    const double limit=0.1-0.5*frobeniusNorm(inverse(change)-Tensor::identity());
    out<<"  box that changes: "<<skin.exceeded(positions,&after);
    for(const double fraction : {
          0.99,1.01
        }) {
      unsigned found=0;
      for(const unsigned i : atoms) {
        const Vector saved=positions[i];
        positions[i]+=matmul(Vector(0.0,0.6,0.8)*fraction*limit,change);
        found+=skin.exceeded(positions,&after);
        positions[i]=saved;
      }
      out<<", one atom at "<<fraction<<" of the limit "<<found<<" of "<<atoms.size();
    }
    out<<"\n";
  }
}
