/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2013-2026 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __PLUMED_symfunc_CoordinationNumbers_h
#define __PLUMED_symfunc_CoordinationNumbers_h

#include "core/ActionShortcut.h"

namespace PLMD {
namespace symfunc {

class CoordinationNumbers : public ActionShortcut {
public:
  static void shortcutKeywords( Keywords& keys );
  static void registerKeywords( Keywords& keys );
/// Reads the atoms (SPECIES, or SPECIESA and SPECIESB), the switching function and MASK of a
/// shortcut, creates the group lab_grp and returns the input of a contact matrix for them
/// (without the MASK, which is returned in mask)
  static std::string contactMatrixInput( const std::string& lab, const std::string& sp_str,
                                         const std::string& spa_str, const std::string& spb_str,
                                         ActionShortcut* action, std::string& mask );
/// True if the switching function in the input of the contact matrix is CUSTOM or MATHEVAL. Only the CONTACT_MATRIX of the CPU has them:
/// the sums over the neighbours are then computed from the matrix
  static bool hasCustomSwitch( const std::string& matinp );
/// Registers USEGPU (with its description), GPU_BACKEND and MULTIGPU
  static void gpuKeywords( Keywords& keys, const std::string& usegpu );
/// The keywords that select where a shortcut is computed, for the actions that it creates
  struct Where {
/// for the sums over the neighbours without the contact matrix (see NeighborSums.cpp)
    std::string sums;
/// for the actions of the contact matrix: on the GPU only the gpu_openacc module has them
    std::string matrix;
/// for the actions that always run on the CPU
    std::string cpu;
/// the GPU backend, empty without USEGPU
    std::string backend;
  };
/// Reads USEGPU, GPU_BACKEND, MULTIGPU and SERIAL. needsMatrix is empty if the sums over the neighbours are computed without
/// the contact matrix, otherwise it is the reason for using it (for the errors)
  static Where readWhere( ActionShortcut* action, const std::string& needsMatrix );
/// To be added to the input of CONTACT_MATRIX after flags (USEGPU, or not): the actions that use the matrix with USEGPU have only the OpenACC version
  static std::string matrixBackend( const std::string& flags );
/// Creates the contact matrix lab_mat; flags (e.g. " USEGPU SERIAL") is added to its input
  static void expandMatrix( const bool& components, const std::string& lab, const std::string& sp_str,
                            const std::string& spa_str, const std::string& spb_str, ActionShortcut* action,
                            const std::string& flags="" );
  explicit CoordinationNumbers(const ActionOptions&);
};

}
}
#endif
