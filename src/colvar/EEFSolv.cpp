/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2016-2026 The plumed team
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

/* This class was originally written by Thomas Loehr */

#include "Colvar.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "core/PlumedMain.h"
#include "core/GenericMolInfo.h"
#include "tools/Communicator.h"
#include "tools/OpenMP.h"
#include "tools/LinkCells.h"
#include <algorithm>
#include <initializer_list>
#include <numeric>

#define INV_PI_SQRT_PI 0.179587122
#define KCAL_TO_KJ 4.184
#define ANG_TO_NM 0.1
#define ANG3_TO_NM3 0.001

namespace PLMD {
namespace colvar {

//+PLUMEDOC COLVAR EEFSOLV
/*
Calculates EEF1 solvation free energy for a group of atoms.

EEF1 is a solvent-accessible surface area based model, where the free energy of solvation is computed using a pairwise interaction term for non-hydrogen atoms:

$$
\Delta G^\mathrm{solv}_i = \Delta G_i^\mathrm{ref}-\sum _{j \neq i} f _i(r _{ij}) V_j
$$

where $\Delta G^\mathrm{solv}_i$ is the free energy of solvation, $\Delta G^\mathrm{ref}_i$ is the reference solvation free energy, $V_j$ is the volume of atom $j$ and

$$
    f_i(r) 4\pi r^2 = \frac{2}{\sqrt{\pi}} \frac{\Delta G^\mathrm{free}_i}{\lambda_i} \exp\left( - \frac{(r-R_i)^2}{\lambda^2_i}\right)
$$

where $\Delta G^\mathrm{free}_i$ is the solvation free energy of the isolated group, $\lambda_i$ is the correlation length equal to the width of the first solvation shell and $R_i$ is the van der Waals radius of atom $i$.

The output from this collective variable, the free energy of solvation, can be used with the [BIASVALUE](BIASVALUE.md) keyword to provide implicit solvation to a system. All parameters are designed to be used with a modified CHARMM36 force field. It takes only non-hydrogen atoms as input, these can be conveniently specified using the [GROUP](GROUP.md) action with the NDX_GROUP parameter. To speed up the calculation, EEFSOLV internally uses a neighbor list with a cutoff dependent on the type of atom (maximum of 1.95 nm). This cutoff can be extended further by using the NL_BUFFER keyword.

## Examples

```plumed
#SETTINGS MOLFILE=regtest/basic/rt77/peptide.pdb
MOLINFO MOLTYPE=protein STRUCTURE=regtest/basic/rt77/peptide.pdb
WHOLEMOLECULES ENTITY0=1-111

# This allows us to select only non-hydrogen atoms
#SETTINGS AUXFILE=regtest/basic/rt77/index.ndx
protein-h: GROUP NDX_FILE=index.ndx NDX_GROUP=Protein-H

# We extend the cutoff by 0.1 nm and update the neighbor list every 40 steps
solv: EEFSOLV ATOMS=protein-h

# Here we actually add our calculated energy back to the potential
bias: BIASVALUE ARG=solv

PRINT ARG=solv FILE=SOLV
```

*/
//+ENDPLUMEDOC

class EEFSolv : public Colvar {
private:
  bool pbc;
  bool serial;
  double delta_g_ref;
  double nl_buffer;
  unsigned nl_stride;
  unsigned nl_update;
  bool trialGeometry_=false;
  std::vector<std::vector<unsigned> > nl;
  std::vector<std::vector<bool> > nlexpo;
  std::vector<std::vector<double> > parameter;
  void setupConstants(const std::vector<AtomNumber> &atoms,
                      std::vector<std::vector<double> > &parameter,
                      bool tcorr);
  std::map<std::string, std::map<std::string, std::string> > setupTypeMap();
  std::map<std::string, std::vector<double> > setupValueMap();
  void update_neighb();

public:
  static void registerKeywords(Keywords& keys);
  explicit EEFSolv(const ActionOptions&);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(EEFSolv,"EEFSOLV")

void EEFSolv::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords(keys);
  keys.add("atoms", "ATOMS", "The atoms to be included in the calculation, e.g. the whole protein.");
  keys.add("compulsory", "NL_BUFFER", "0.1", "The buffer to the intrinsic cutoff used when calculating pairwise interactions.");
  keys.add("compulsory", "NL_STRIDE", "40", "The frequency with which the neighbor list is updated.");
  keys.addFlag("SERIAL",false,"Perform the calculation in serial - for debug purpose");
  keys.addFlag("TEMP_CORRECTION", false, "Correct free energy of solvation constants for temperatures different from 298.15 K");
  keys.setValueDescription("scalar","the EEF1 solvation free energy for the input atoms");
}

EEFSolv::EEFSolv(const ActionOptions&ao):
  PLUMED_COLVAR_INIT(ao),
  pbc(true),
  serial(false),
  delta_g_ref(0.),
  nl_buffer(0.1),
  nl_stride(40),
  nl_update(0) {
  std::vector<AtomNumber> atoms;
  parseAtomList("ATOMS", atoms);
  const unsigned size = atoms.size();
  bool tcorr = false;
  parseFlag("TEMP_CORRECTION", tcorr);
  parse("NL_BUFFER", nl_buffer);
  parse("NL_STRIDE", nl_stride);

  bool nopbc = !pbc;
  parseFlag("NOPBC", nopbc);
  pbc = !nopbc;

  parseFlag("SERIAL",serial);

  checkRead();

  log << "  Bibliography " << plumed.cite("Lazaridis T, Karplus M, Proteins Struct. Funct. Genet. 35, 133 (1999)");
  log << "\n";

  nl.resize(size);
  nlexpo.resize(size);
  parameter.resize(size, std::vector<double>(4, 0));
  setupConstants(atoms, parameter, tcorr);

  addValueWithDerivatives();
  setNotPeriodic();
  requestAtoms(atoms);
}

namespace {
/// The visitor of EEFSolv::update_neighb: the atoms i<j that have atom j in their
/// neighbor list, with the same tests as in a loop over the pairs (i,j)
struct EEFSolvNeighbors {
  unsigned* kept;
  std::size_t n;
  const unsigned j;
  const double lambda_j;
  const bool zero_j;
  // the correlation lengths of the atoms, and if their free energy is zero, in the order of the cells
  const double* lambda;
  const unsigned char* zero;
  const double nl_buffer;
  const unsigned* lists;
  void operator()(const std::size_t ii, const Vector& d) {
    constexpr double lower_c2 = 0.24 * 0.24; // this is the cut-off for bonded atoms
    const unsigned i = lists[ii];
    const double d2 = d.modulo2();
    // We choose the maximum lambda value and use a more conservative cutoff
    const double mlambda = (lambda_j > lambda[ii] ? lambda_j : lambda[ii]);
    const double c2 = (2. * mlambda + nl_buffer) * (2. * mlambda + nl_buffer);
    // no branch: the tests are not predictable (kept has one more element)
    kept[n] = i;
    n += (i < j) && !(zero[ii] && zero_j)
         // crude approximation for i-i+1/2 interactions,
         // we want to exclude atoms separated by less than three bonds
         && !((d2 < lower_c2) && (j < i+14))
         && (d2 < c2);
  }
};
}

void EEFSolv::update_neighb() {
  const unsigned size = getNumberOfAtoms();
  for (unsigned i=0; i<size; i++) {
    nl[i].clear();
    nlexpo[i].clear();
  }
  if(size==0) {
    return;
  }
  // The atoms are binned in cells as large as the largest cutoff (the molecules
  // are whole: no periodic boundary conditions)
  double maxlambda = 0.0;
  for (unsigned i=0; i<size; i++) {
    maxlambda = std::max(maxlambda, 1./parameter[i][2]);
  }
  const std::vector<Vector>& positions = getPositions();
  std::vector<unsigned> indices(size);
  std::iota(indices.begin(), indices.end(), 0);
  LinkCells cells;
  cells.setCutoff(2. * maxlambda + nl_buffer);
  cells.setSubdivision(LinkCells::maxSubdivision);
  cells.setLimitCellsByAtoms(true);
  cells.setupCells(positions);
  const auto collection = cells.getCollection(positions, indices, true);
  const LinkCellsView view = cells.getView(collection, false);
  std::vector<double> lambda(size);
  std::vector<unsigned char> zero(size);
  for (unsigned ii=0; ii<size; ii++) {
    const unsigned i = view.lists[ii];
    lambda[ii] = 1./parameter[i][2];
    zero[ii] = (parameter[i][1]==0);
  }
  const unsigned side = 2*view.nsub+1;
  std::vector<unsigned> kept(collection.getMaximimumCombination(side*side*side)+1);
  // The neighbors of atom j are added to the lists of the atoms i<j: with j in
  // increasing order the lists are sorted, as with a loop over the pairs
  for (unsigned j=0; j<size; j++) {
    EEFSolvNeighbors neighbors{kept.data(), 0, j, 1./parameter[j][2], parameter[j][1]==0,
                               lambda.data(), zero.data(), nl_buffer, view.lists};
    forEachCandidate(view, positions[j], neighbors);
    for (std::size_t k=0; k<neighbors.n; k++) {
      const unsigned i = kept[k];
      nl[i].push_back(j);
      nlexpo[i].push_back(parameter[i][2] == parameter[j][2] && parameter[i][3] == parameter[j][3]);
    }
  }
}

void EEFSolv::calculate() {
  if(pbc) {
    makeWhole();
  }
  const bool trial=isCalculationOnly();
  const bool refreshGeometry=isGeometryTrial() || trialGeometry_;
  trialGeometry_=isGeometryTrial();
  if(nl.empty() || refreshGeometry || (nl_update==0 && !isGeometryUnchanged())) {
    update_neighb();
  }

  const unsigned size=getNumberOfAtoms();
  std::vector<Vector> deriv(size, Vector(0,0,0));

  unsigned stride;
  unsigned rank;
  if(serial) {
    stride=1;
    rank=0;
  } else {
    stride=comm.Get_size();
    rank=comm.Get_rank();
  }

  // the energy is summed over fixed chunks of the atoms of this rank, in chunk order, and the
  // derivatives over the threads in thread order: the results do not change from run to run
  // atoms per chunk, for about 10 microseconds of work per chunk, the minimum for a thread
  // (measured with one thread on a peptide, 2026, Apple silicon: about 0.33 microseconds per atom)
  constexpr std::size_t chunkSize=32;
  const unsigned nlocal=rank<size ? (size-rank+stride-1)/stride : 0;
  const unsigned nt=OpenMP::getGoodNumThreads(nlocal,chunkSize);
  OpenMP::ChunkedSum<double> biasSum(nlocal,chunkSize);
  std::vector<std::vector<Vector>> threadDeriv(nt);
  OpenMP::parallel(nt,[&]() {
    std::vector<Vector> & deriv_omp(nt>1 ? threadDeriv[OpenMP::getThreadNum()] : deriv);
    if(nt>1) {
      deriv_omp.assign(size,Vector(0,0,0));
    }
    #pragma omp for schedule(static) nowait
    for(std::size_t chunk=0; chunk<biasSum.chunks(); ++chunk) {
      double omp_bias=0.0;
      for(std::size_t k=biasSum.begin(chunk); k<biasSum.end(chunk); ++k) {
        const unsigned i=rank+k*stride;
        const Vector posi = getPosition(i);
        double fedensity = 0.0;
        Vector deriv_i;
        const double vdw_volume_i   = parameter[i][0];
        const double delta_g_free_i = parameter[i][1];
        const double inv_lambda_i   = parameter[i][2];
        const double vdw_radius_i   = parameter[i][3];

        // The pairwise interactions are unsymmetric, but we can get away with calculating the distance only once
        for (unsigned i_nl=0; i_nl<nl[i].size(); i_nl++) {
          const unsigned j = nl[i][i_nl];
          const double vdw_volume_j   = parameter[j][0];
          const double delta_g_free_j = parameter[j][1];
          const double inv_lambda_j   = parameter[j][2];
          const double vdw_radius_j   = parameter[j][3];

          const Vector dist     = delta(posi, getPosition(j));
          const double rij      = dist.modulo();
          const double inv_rij  = 1.0 / rij;
          const double inv_rij2 = inv_rij * inv_rij;
          const double fact_ij  = inv_rij2 * delta_g_free_i * vdw_volume_j * INV_PI_SQRT_PI * inv_lambda_i;
          const double fact_ji  = inv_rij2 * delta_g_free_j * vdw_volume_i * INV_PI_SQRT_PI * inv_lambda_j;

          // in this case we can calculate a single exponential
          if(!nlexpo[i][i_nl]) {
            // i-j interaction
            if(inv_rij > 0.5*inv_lambda_i && delta_g_free_i!=0.) {
              const double e_arg = (rij - vdw_radius_i)*inv_lambda_i;
              const double expo  = std::exp(-e_arg*e_arg);
              const double fact  = expo*fact_ij;
              const double e_deriv = inv_rij*fact*(inv_rij + e_arg*inv_lambda_i);
              const Vector dd    = e_deriv*dist;
              fedensity    += fact;
              deriv_i      += dd;
              deriv_omp[j] -= dd;
            }

            // j-i interaction
            if(inv_rij > 0.5*inv_lambda_j && delta_g_free_j!=0.) {
              const double e_arg = (rij - vdw_radius_j)*inv_lambda_j;
              const double expo  = std::exp(-e_arg*e_arg);
              const double fact  = expo*fact_ji;
              const double e_deriv = inv_rij*fact*(inv_rij + e_arg*inv_lambda_j);
              const Vector dd    = e_deriv*dist;
              fedensity    += fact;
              deriv_i      += dd;
              deriv_omp[j] -= dd;
            }
          } else {
            // i-j interaction
            if(inv_rij > 0.5*inv_lambda_i) {
              const double e_arg = (rij - vdw_radius_i)*inv_lambda_i;
              const double expo  = std::exp(-e_arg*e_arg);
              const double fact  = expo*(fact_ij + fact_ji);
              const double e_deriv = inv_rij*fact*(inv_rij + e_arg*inv_lambda_i);
              const Vector dd    = e_deriv*dist;
              fedensity    += fact;
              deriv_i      += dd;
              deriv_omp[j] -= dd;
            }
          }

        }
        deriv_omp[i] += deriv_i;
        omp_bias += 0.5*fedensity;
      }
      biasSum[chunk]=omp_bias;
    }
    if(nt>1) {
      OpenMP::addThreadBuffers(threadDeriv,deriv.data(),size);
    }
  });
  double bias=biasSum.total();

  if(!serial) {
    comm.Sum(bias);
    if(!deriv.empty()) {
      comm.Sum(&deriv[0][0],3*deriv.size());
    }
  }

  Tensor virial;
  for(unsigned i=0; i<size; i++) {
    setAtomsDerivatives(i, -deriv[i]);
    virial += Tensor(getPosition(i), -deriv[i]);
  }
  setBoxDerivatives(-virial);
  setValue(delta_g_ref - bias);

  // Keep track of the neighbourlist updates
  if(!trial) {
    nl_update++;
    if (nl_update == nl_stride) {
      nl_update = 0;
    }
  }
}

void EEFSolv::setupConstants(const std::vector<AtomNumber> &atoms,
                             std::vector<std::vector<double> > &parameterlist,
                             bool tcorr) {
  const double t = tcorr ? getkBT() / getKBoltzmann() : 0.0;
  if (tcorr && (!(t > 0.0) || !std::isfinite(t))) {
    error("TEMP_CORRECTION needs a finite, positive temperature from the MD engine (or --kt with driver)");
  }
  std::vector<std::vector<double> > parameter_temp;
  parameter_temp.resize(atoms.size(), std::vector<double>(7,0));
  std::map<std::string, std::vector<double> > valuemap = setupValueMap();
  std::map<std::string, std::map<std::string, std::string> > typemap = setupTypeMap();
  auto * infomoldat = plumed.getActionSet().selectLatest<GenericMolInfo*>(this);
  bool cter=false;
  if (infomoldat) {
    log<<"  MOLINFO DATA found with label " <<infomoldat->getLabel()<<", using proper atom names\n";
    for(unsigned i=0; i<atoms.size(); ++i) {

      // Get atom and residue names
      std::string Aname = infomoldat->getAtomName(atoms[i]);
      std::string Rname = infomoldat->getResidueName(atoms[i]);
      std::string Atype = typemap[Rname][Aname];

      // Check for terminal COOH or COO- (different atomtypes & parameters!)
      if (Aname == "OT1" || Aname == "OXT") {
        // We create a temporary AtomNumber object to access future atoms
        unsigned ai = atoms[i].index();
        AtomNumber tmp_an;
        tmp_an.setIndex(ai + 2);
        if (infomoldat->checkForAtom(tmp_an) && infomoldat->getAtomName(tmp_an) == "HT2") {
          // COOH
          Atype = "OB";
        } else {
          // COO-
          Atype = "OC";
        }
        cter = true;
      }
      if (Aname == "OT2" || (cter == true && Aname == "O")) {
        unsigned ai = atoms[i].index();
        AtomNumber tmp_an;
        tmp_an.setIndex(ai + 1);
        if (infomoldat->checkForAtom(tmp_an) && infomoldat->getAtomName(tmp_an) == "HT2") {
          // COOH
          Atype = "OH1";
        } else {
          // COO-
          Atype = "OC";
        }
      }

      // Check for H-atoms
      char type;
      char first = Aname.at(0);

      // GOLDEN RULE: type is first letter, if not a number
      if (!isdigit(first)) {
        type = first;
        // otherwise is the second
      } else {
        type = Aname.at(1);
      }

      if (type == 'H') {
        error("EEF1-SB does not allow the use of hydrogen atoms!\n");
      }

      // Lookup atomtype in table or throw exception if its not there
      try {
        parameter_temp[i] = valuemap.at(Atype);
      } catch (const std::exception &e) {
        log << "Type: " << Atype << "  Name: " << Aname << "  Residue: " << Rname << "\n";
        error("Invalid atom type!\n");
      }

      // Temperature correction
      // (parameterlist is still zero here, the test must use the table value that was just read)
      if (tcorr && parameter_temp[i][1] != 0.0) {
        const double t0 = 298.15;
        const double delta_g_ref_t0 = parameter_temp[i][1];
        const double delta_h_ref_t0 = parameter_temp[i][3];
        // the table stores dCp in cal/(mol K) (times KCAL_TO_KJ), while dG and dH are in kcal/mol: rescale to the same energy unit
        const double delta_cp = 0.001 * parameter_temp[i][4];
        const double delta_s_ref_t0 = (delta_h_ref_t0 - delta_g_ref_t0) / t0;
        // Lazaridis & Karplus, Biophys. J. 76, 1999: dG(T) = dG(T0) - dS(T0)(T-T0) - dCp[T ln(T/T0) - T + T0]
        parameter_temp[i][1] -= delta_s_ref_t0 * (t - t0) + delta_cp * (t * std::log(t / t0) - (t - t0));
        parameter_temp[i][2] *= parameter_temp[i][1] / delta_g_ref_t0;
      }
      parameterlist[i][0] = parameter_temp[i][0];
      parameterlist[i][1] = parameter_temp[i][2];
      parameterlist[i][2] = parameter_temp[i][5];
      parameterlist[i][3] = parameter_temp[i][6];
    }
  } else {
    error("MOLINFO DATA not found\n");
  }
  for(unsigned i=0; i<atoms.size(); ++i) {
    delta_g_ref += parameter_temp[i][1];
  }
}

std::map<std::string, std::map<std::string, std::string> > EEFSolv::setupTypeMap()  {
  std::map<std::string, std::map<std::string, std::string> > typemap;
  typemap["ACE"] = {
    {"CH3", "CT3"},
    {"HH31","HA3"},
    {"HH32","HA3"},
    {"HH33","HA3"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["ALA"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT3"},
    {"HB1", "HA3"},
    {"HB2", "HA3"},
    {"HB3", "HA3"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["ARG"] = {
    {"N",    "NH1"},
    {"HN",   "H"  },
    {"CA",   "CT1"},
    {"HA",   "HB1"},
    {"CB",   "CT2"},
    {"HB1",  "HA2"},
    {"HB2",  "HA2"},
    {"CG",   "CT2"},
    {"HG1",  "HA2"},
    {"HG2",  "HA2"},
    {"CD",   "CT2"},
    {"HD1",  "HA2"},
    {"HD2",  "HA2"},
    {"NE",   "NC2"},
    {"HE",   "HC" },
    {"CZ",   "C"  },
    {"NH1",  "NC2"},
    {"HH11", "HC" },
    {"HH12", "HC" },
    {"NH2",  "NC2"},
    {"HH21", "HC" },
    {"HH22", "HC" },
    {"C",    "C"  },
    {"O",    "O"  }
  };
  typemap["ASN"] = {
    {"N",    "NH1"},
    {"HN",   "H"  },
    {"CA",   "CT1"},
    {"HA",   "HB1"},
    {"CB",   "CT2"},
    {"HB1",  "HA2"},
    {"HB2",  "HA2"},
    {"CG",   "CC" },
    {"OD1",  "O"  },
    {"ND2",  "NH2"},
    {"HD21", "H"  },
    {"HD22", "H"  },
    {"C",    "C"  },
    {"O",    "O"  }
  };
  typemap["ASPP"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CD" },
    {"OD1", "OB" },
    {"OD2", "OH1"},
    {"HD2", "H"  },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["ASP"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CC" },
    {"OD1", "OC" },
    {"OD2", "OC" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["CYS"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"SG",  "S"  },
    {"HG1", "HS" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["GLN"] = {
    {"N",    "NH1" },
    {"HN",   "H"   },
    {"CA",   "CT1" },
    {"HA",   "HB1" },
    {"CB",   "CT2" },
    {"HB1",  "HA2" },
    {"HB2",  "HA2" },
    {"CG",   "CT2" },
    {"HG1",  "HA2" },
    {"HG2",  "HA2" },
    {"CD",   "CC"  },
    {"OE1",  "O"   },
    {"NE2",  "NH2" },
    {"HE21", "H"   },
    {"HE22", "H"   },
    {"C",    "C"   },
    {"O",    "O"   }
  };
  typemap["GLUP"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CT2"},
    {"HG1", "HA2"},
    {"HG2", "HA2"},
    {"CD",  "CD" },
    {"OE1", "OB" },
    {"OE2", "OH1"},
    {"HE2", "H"  },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["GLU"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CT2"},
    {"HG1", "HA2"},
    {"HG2", "HA2"},
    {"CD",  "CC" },
    {"OE1", "OC" },
    {"OE2", "OC" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["GLY"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT2"},
    {"HA1", "HB2"},
    {"HA2", "HB2"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["HSD"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"ND1", "NR1"},
    {"HD1", "H"  },
    {"CG",  "CPH1"},
    {"CE1", "CPH2"},
    {"HE1", "HR1"},
    {"NE2", "NR2"},
    {"CD2", "CPH1"},
    {"HD2", "HR3"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["HIS"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"ND1", "NR2"},
    {"CG",  "CPH1"},
    {"CE1", "CPH2"},
    {"HE1", "HR1"},
    {"NE2", "NR1"},
    {"HE2", "H"  },
    {"CD2", "CPH1"},
    {"HD2", "HR3"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["HSE"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"ND1", "NR2"},
    {"CG",  "CPH1"},
    {"CE1", "CPH2"},
    {"HE1", "HR1"},
    {"NE2", "NR1"},
    {"HE2", "H"  },
    {"CD2", "CPH1"},
    {"HD2", "HR3"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["HSP"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CD2", "CPH1"},
    {"HD2", "HR1"},
    {"CG",  "CPH1"},
    {"NE2", "NR3"},
    {"HE2", "H"  },
    {"ND1", "NR3"},
    {"HD1", "H"  },
    {"CE1", "CPH2"},
    {"HE1", "HR2"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["ILE"] = {
    {"N",    "NH1"},
    {"HN",   "H"  },
    {"CA",   "CT1"},
    {"HA",   "HB1"},
    {"CB",   "CT1"},
    {"HB",   "HA1"},
    {"CG2",  "CT3"},
    {"HG21", "HA3"},
    {"HG22", "HA3"},
    {"HG23", "HA3"},
    {"CG1",  "CT2"},
    {"HG11", "HA2"},
    {"HG12", "HA2"},
    {"CD",   "CT3"},
    {"HD1",  "HA3"},
    {"HD2",  "HA3"},
    {"HD3",  "HA3"},
    {"C",    "C"  },
    {"O",    "O"  }
  };
  typemap["LEU"] = {
    {"N",    "NH1"},
    {"HN",   "H"  },
    {"CA",   "CT1"},
    {"HA",   "HB1"},
    {"CB",   "CT2"},
    {"HB1",  "HA2"},
    {"HB2",  "HA2"},
    {"CG",   "CT1"},
    {"HG",   "HA1"},
    {"CD1",  "CT3"},
    {"HD11", "HA3"},
    {"HD12", "HA3"},
    {"HD13", "HA3"},
    {"CD2",  "CT3"},
    {"HD21", "HA3"},
    {"HD22", "HA3"},
    {"HD23", "HA3"},
    {"C",    "C"  },
    {"O",    "O"  }
  };
  typemap["LYS"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CT2"},
    {"HG1", "HA2"},
    {"HG2", "HA2"},
    {"CD",  "CT2"},
    {"HD1", "HA2"},
    {"HD2", "HA2"},
    {"CE",  "CT2"},
    {"HE1", "HA2"},
    {"HE2", "HA2"},
    {"NZ",  "NH3"},
    {"HZ1", "HC" },
    {"HZ2", "HC" },
    {"HZ3", "HC" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["MET"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CT2"},
    {"HG1", "HA2"},
    {"HG2", "HA2"},
    {"SD",  "S"  },
    {"CE",  "CT3"},
    {"HE1", "HA3"},
    {"HE2", "HA3"},
    {"HE3", "HA3"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["NMA"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CH3", "CT3"},
    {"HH31","HA3"},
    {"HH32","HA3"},
    {"HH33","HA3"},
  };
  typemap["PHE"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CA" },
    {"CD1", "CA" },
    {"HD1", "HP" },
    {"CE1", "CA" },
    {"HE1", "HP" },
    {"CZ",  "CA" },
    {"HZ",  "HP" },
    {"CD2", "CA" },
    {"HD2", "HP" },
    {"CE2", "CA" },
    {"HE2", "HP" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["PRO"] = {
    {"N",   "N"  },
    {"CD",  "CP3"},
    {"HD1", "HA2"},
    {"HD2", "HA2"},
    {"CA",  "CP1"},
    {"HA",  "HB1"},
    {"CB",  "CP2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CP2"},
    {"HG1", "HA2"},
    {"HG2", "HA2"},
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["SER"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"OG",  "OH1"},
    {"HG1", "H"  },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["THR"] = {
    {"N",    "NH1"},
    {"HN",   "H"  },
    {"CA",   "CT1"},
    {"HA",   "HB1"},
    {"CB",   "CT1"},
    {"HB",   "HA1"},
    {"OG1",  "OH1"},
    {"HG1",  "H"  },
    {"CG2",  "CT3"},
    {"HG21", "HA3"},
    {"HG22", "HA3"},
    {"HG23", "HA3"},
    {"C",    "C"  },
    {"O",    "O"  }
  };
  typemap["TRP"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CY" },
    {"CD1", "CA" },
    {"HD1", "HP" },
    {"NE1", "NY" },
    {"HE1", "H"  },
    {"CE2", "CPT"},
    {"CD2", "CPT"},
    {"CE3", "CAI"},
    {"HE3", "HP" },
    {"CZ3", "CA" },
    {"HZ3", "HP" },
    {"CZ2", "CAI"},
    {"HZ2", "HP" },
    {"CH2", "CA" },
    {"HH2", "HP" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["TYR"] = {
    {"N",   "NH1"},
    {"HN",  "H"  },
    {"CA",  "CT1"},
    {"HA",  "HB1"},
    {"CB",  "CT2"},
    {"HB1", "HA2"},
    {"HB2", "HA2"},
    {"CG",  "CA" },
    {"CD1", "CA" },
    {"HD1", "HP" },
    {"CE1", "CA" },
    {"HE1", "HP" },
    {"CZ",  "CA" },
    {"OH",  "OH1"},
    {"HH",  "H"  },
    {"CD2", "CA" },
    {"HD2", "HP" },
    {"CE2", "CA" },
    {"HE2", "HP" },
    {"C",   "C"  },
    {"O",   "O"  }
  };
  typemap["VAL"] = {
    {"N",    "NH1"},
    {"HN",   "H"  },
    {"CA",   "CT1"},
    {"HA",   "HB1"},
    {"CB",   "CT1"},
    {"HB",   "HA1"},
    {"CG1",  "CT3"},
    {"HG11", "HA3"},
    {"HG12", "HA3"},
    {"HG13", "HA3"},
    {"CG2",  "CT3"},
    {"HG21", "HA3"},
    {"HG22", "HA3"},
    {"HG23", "HA3"},
    {"C",    "C"  },
    {"O",    "O"  }
  };
  return typemap;
}

std::map<std::string, std::vector<double> > EEFSolv::setupValueMap() {
  // Volume ∆Gref ∆Gfree ∆H ∆Cp λ vdw_radius
  std::map<std::string, std::vector<double> > valuemap;
  valuemap["C"] = {
    ANG3_TO_NM3 * 14.720,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.0,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["CD"] = {
    ANG3_TO_NM3 * 14.720,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.0,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["CT1"] = {
    ANG3_TO_NM3 * 11.507,
    KCAL_TO_KJ * -0.187,
    KCAL_TO_KJ * -0.187,
    KCAL_TO_KJ * 0.876,
    KCAL_TO_KJ * 0.0,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["CT2"] = {
    ANG3_TO_NM3 * 18.850,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * -0.610,
    KCAL_TO_KJ * 18.6,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["CT2A"] = {
    ANG3_TO_NM3 * 18.666,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * -0.610,
    KCAL_TO_KJ * 18.6,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["CT3"] = {
    ANG3_TO_NM3 * 27.941,
    KCAL_TO_KJ * 1.089,
    KCAL_TO_KJ * 1.089,
    KCAL_TO_KJ * -1.779,
    KCAL_TO_KJ * 35.6,
    1. / (ANG_TO_NM * 3.5),
    0.204,
  };
  valuemap["CPH1"] = {
    ANG3_TO_NM3 * 5.275,
    KCAL_TO_KJ * 0.057,
    KCAL_TO_KJ * 0.080,
    KCAL_TO_KJ * -0.973,
    KCAL_TO_KJ * 6.9,
    1. / (ANG_TO_NM * 3.5),
    0.18,
  };
  valuemap["CPH2"] = {
    ANG3_TO_NM3 * 11.796,
    KCAL_TO_KJ * 0.057,
    KCAL_TO_KJ * 0.080,
    KCAL_TO_KJ * -0.973,
    KCAL_TO_KJ * 6.9,
    1. / (ANG_TO_NM * 3.5),
    0.18,
  };
  valuemap["CPT"] = {
    ANG3_TO_NM3 * 4.669,
    KCAL_TO_KJ * -0.890,
    KCAL_TO_KJ * -0.890,
    KCAL_TO_KJ * 2.220,
    KCAL_TO_KJ * 6.9,
    1. / (ANG_TO_NM * 3.5),
    0.186,
  };
  valuemap["CY"] = {
    ANG3_TO_NM3 * 10.507,
    KCAL_TO_KJ * -0.890,
    KCAL_TO_KJ * -0.890,
    KCAL_TO_KJ * 2.220,
    KCAL_TO_KJ * 6.9,
    1. / (ANG_TO_NM * 3.5),
    0.199,
  };
  valuemap["CP1"] = {
    ANG3_TO_NM3 * 25.458,
    KCAL_TO_KJ * -0.187,
    KCAL_TO_KJ * -0.187,
    KCAL_TO_KJ * 0.876,
    KCAL_TO_KJ * 0.0,
    1. / (ANG_TO_NM * 3.5),
    0.227,
  };
  valuemap["CP2"] = {
    ANG3_TO_NM3 * 19.880,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * -0.610,
    KCAL_TO_KJ * 18.6,
    1. / (ANG_TO_NM * 3.5),
    0.217,
  };
  valuemap["CP3"] = {
    ANG3_TO_NM3 * 26.731,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * 0.372,
    KCAL_TO_KJ * -0.610,
    KCAL_TO_KJ * 18.6,
    1. / (ANG_TO_NM * 3.5),
    0.217,
  };
  valuemap["CC"] = {
    ANG3_TO_NM3 * 16.539,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.000,
    KCAL_TO_KJ * 0.0,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["CAI"] = {
    ANG3_TO_NM3 * 18.249,
    KCAL_TO_KJ * 0.057,
    KCAL_TO_KJ * 0.057,
    KCAL_TO_KJ * -0.973,
    KCAL_TO_KJ * 6.9,
    1. / (ANG_TO_NM * 3.5),
    0.199,
  };
  valuemap["CA"] = {
    ANG3_TO_NM3 * 18.249,
    KCAL_TO_KJ * 0.057,
    KCAL_TO_KJ * 0.057,
    KCAL_TO_KJ * -0.973,
    KCAL_TO_KJ * 6.9,
    1. / (ANG_TO_NM * 3.5),
    0.199,
  };
  valuemap["N"] = {
    ANG3_TO_NM3 * 0.000,
    KCAL_TO_KJ * -1.000,
    KCAL_TO_KJ * -1.000,
    KCAL_TO_KJ * -1.250,
    KCAL_TO_KJ * 8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NR1"] = {
    ANG3_TO_NM3 * 15.273,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -9.059,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NR2"] = {
    ANG3_TO_NM3 * 15.111,
    KCAL_TO_KJ * -3.820,
    KCAL_TO_KJ * -3.820,
    KCAL_TO_KJ * -4.654,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NR3"] = {
    ANG3_TO_NM3 * 15.071,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -9.059,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NH1"] = {
    ANG3_TO_NM3 * 10.197,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -9.059,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NH2"] = {
    ANG3_TO_NM3 * 18.182,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -9.059,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NH3"] = {
    ANG3_TO_NM3 * 18.817,
    KCAL_TO_KJ * -20.000,
    KCAL_TO_KJ * -20.000,
    KCAL_TO_KJ * -25.000,
    KCAL_TO_KJ * -18.0,
    1. / (ANG_TO_NM * 6.0),
    0.185,
  };
  valuemap["NC2"] = {
    ANG3_TO_NM3 * 18.215,
    KCAL_TO_KJ * -10.000,
    KCAL_TO_KJ * -10.000,
    KCAL_TO_KJ * -12.000,
    KCAL_TO_KJ * -7.0,
    1. / (ANG_TO_NM * 6.0),
    0.185,
  };
  valuemap["NY"] = {
    ANG3_TO_NM3 * 12.001,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -5.950,
    KCAL_TO_KJ * -9.059,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.185,
  };
  valuemap["NP"] = {
    ANG3_TO_NM3 * 4.993,
    KCAL_TO_KJ * -20.000,
    KCAL_TO_KJ * -20.000,
    KCAL_TO_KJ * -25.000,
    KCAL_TO_KJ * -18.0,
    1. / (ANG_TO_NM * 6.0),
    0.185,
  };
  valuemap["O"] = {
    ANG3_TO_NM3 * 11.772,
    KCAL_TO_KJ * -5.330,
    KCAL_TO_KJ * -5.330,
    KCAL_TO_KJ * -5.787,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.170,
  };
  valuemap["OB"] = {
    ANG3_TO_NM3 * 11.694,
    KCAL_TO_KJ * -5.330,
    KCAL_TO_KJ * -5.330,
    KCAL_TO_KJ * -5.787,
    KCAL_TO_KJ * -8.8,
    1. / (ANG_TO_NM * 3.5),
    0.170,
  };
  valuemap["OC"] = {
    ANG3_TO_NM3 * 12.003,
    KCAL_TO_KJ * -10.000,
    KCAL_TO_KJ * -10.000,
    KCAL_TO_KJ * -12.000,
    KCAL_TO_KJ * -9.4,
    1. / (ANG_TO_NM * 6.0),
    0.170,
  };
  valuemap["OH1"] = {
    ANG3_TO_NM3 * 15.528,
    KCAL_TO_KJ * -5.920,
    KCAL_TO_KJ * -5.920,
    KCAL_TO_KJ * -9.264,
    KCAL_TO_KJ * -11.2,
    1. / (ANG_TO_NM * 3.5),
    0.177,
  };
  valuemap["OS"] = {
    ANG3_TO_NM3 * 6.774,
    KCAL_TO_KJ * -2.900,
    KCAL_TO_KJ * -2.900,
    KCAL_TO_KJ * -3.150,
    KCAL_TO_KJ * -4.8,
    1. / (ANG_TO_NM * 3.5),
    0.177,
  };
  valuemap["S"] = {
    ANG3_TO_NM3 * 20.703,
    KCAL_TO_KJ * -3.240,
    KCAL_TO_KJ * -3.240,
    KCAL_TO_KJ * -4.475,
    KCAL_TO_KJ * -39.9,
    1. / (ANG_TO_NM * 3.5),
    0.20,
  };
  valuemap["SM"] = {
    ANG3_TO_NM3 * 21.306,
    KCAL_TO_KJ * -3.240,
    KCAL_TO_KJ * -3.240,
    KCAL_TO_KJ * -4.475,
    KCAL_TO_KJ * -39.9,
    1. / (ANG_TO_NM * 3.5),
    0.197,
  };
  return valuemap;
}
}
}
