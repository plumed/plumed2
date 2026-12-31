// Two atoms at half of the box, in single precision as on the GPU: the value and the forces are computed from the same
// input data, and must use the same periodic image
#include "plumed/colvar/Distance.h"
#include "plumed/colvar/MultiColvarTemplate.h"
#include "plumed/tools/Pbc.h"
#include <fstream>
#include <vector>

using namespace PLMD;
using Distance = colvar::MultiColvarTemplate<colvar::Distance<float>>;

int main() {
  std::ofstream out("result");
  Pbc pbc;
  pbc.setBox(Tensor(1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0));
  // positions, masses and charges
  const std::vector<float> original{0.75f,0.5f,0.5f,0.24999994f,0.5f,0.5f,1.0f,1.0f,0.0f,0.0f};
  std::vector<float> data(original);
  auto input=Distance::ParallelActionsInput::create(pbc);
  input.ncomponents=1;
  input.dataSize=data.size();
  input.inputdata=data.data();
  colvar::MultiColvarInput action;
  action.usepbc=true;
  action.mode=0;
  action.nindices_per_task=2;
  for(const bool noderiv : {
        true,false
      }) {
    input.noderiv=noderiv;
    std::vector<float> values(1), derivatives(15), buffer(6);
    auto output=Distance::ParallelActionsOutput::create(values.size(),values.data(),derivatives.size(),derivatives.data(),buffer.size(),buffer.data());
    Distance::performTask(0,action,input,output);
    out<<(noderiv ? "value " : "forces")<<" "<<values[0]<<", the input data are "<<(data==original ? "the same" : "changed")<<"\n";
    if(!noderiv) {
      out<<"derivatives";
      for(unsigned i=0; i<6; ++i) {
        out<<" "<<derivatives[i];
      }
      out<<"\n";
    }
  }
}
