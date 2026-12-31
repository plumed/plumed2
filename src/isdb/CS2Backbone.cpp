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

#define cutOffNB      0.60	// buffer distance for neighbour-lists 
#define cutOffDist    0.50  	// cut off distance for non-bonded pairwise forces
#define cutOnDist     0.32   	// cut off distance for non-bonded pairwise forces
#define cutOffNB2     cutOffNB*cutOffNB // squared buffer distance for neighbour-lists 
#define cutOffDist2   cutOffDist*cutOffDist
#define cutOnDist2    cutOnDist*cutOnDist
#define invswitch     1.0/((cutOffDist2-cutOnDist2)*(cutOffDist2-cutOnDist2)*(cutOffDist2-cutOnDist2))
#define cutOffDist4   cutOffDist2*cutOffDist2
#define cutMixed      cutOffDist2*cutOffDist2*cutOffDist2 -3.*cutOffDist2*cutOffDist2*cutOnDist2

#include <string>
#include <fstream>
#include <iterator>
#include <sstream>
#include <map>
#include <algorithm>

#include "MetainferenceBase.h"
#include "core/ActionRegister.h"
#include "core/ActionSet.h"
#include "core/GenericMolInfo.h"
#include "core/PlumedMain.h"
#include "tools/Pbc.h"
#include "tools/PDB.h"
#include "tools/FileTools.h"
#include "tools/Torsion.h"
#include "tools/Communicator.h"

namespace PLMD {
namespace isdb {

//+PLUMEDOC ISDB_COLVAR CS2BACKBONE
/*
Calculates the backbone chemical shifts for a protein.

The functional form is that of CamShift, which is discussed in the first paper cited below. The chemical shift
of the selected nuclei can be saved as components. Alternatively one can calculate either
the CAMSHIFT score (useful as a collective variable as you can see in the second paper cited below or as a scoring
function as discussed in the third paper cited below) or a [METAINFERENCE](METAINFERENCE.md) score (using DOSCORE).
For these two latter cases experimental chemical shifts must be provided.

CS2BACKBONE calculation can be relatively heavy because it often uses a large number of atoms, it can
be run in parallel using MPI and Openmp (see [here](actions.md) for more details).

As a general rule, when using [CS2BACKBONE](CS2BACKBONE.md) or other experimental restraints it may be better to
increase the accuracy of the constraint algorithm due to the increased strain on the bonded structure.
In the case of GROMACS it is safer to use lincs-iter=2 and lincs-order=6.

In general the system for which chemical shifts are calculated must be completely included in
ATOMS. A simple topology of the protein is generated from the atom names, residue names and chains of the
structure given to the latest [MOLINFO](MOLINFO.md) that precedes this action. The structure can contain more
atoms than those selected by ATOMS: only the atoms in ATOMS are used. If the names needed here differ from
those needed by the other actions, MOLINFO can be repeated: each action uses the latest MOLINFO defined before it.
The TEMPLATE keyword of the previous versions was removed: replace TEMPLATE=file.pdb with a
MOLINFO STRUCTURE=DATADIR/file.pdb placed before this action.
The system is made automatically whole unless NOPBC is used, in particular if the system is made
by multiple chains it is usually better to use NOPBC and make the molecule whole [WHOLEMOLECULES](WHOLEMOLECULES.md)
selecting an appropriate order of the atoms.
For histidine residues in protonation states different from D the HIE/HSE HIP/HSP name should be used.
GLH and ASH can be used for the alternative protonation of GLU and ASP. Non-standard amino acids and other
molecules are not yet supported, but in principle they can be named UNK. If multiple chains are present
the chain identifier must be in the standard PDB format, together with the TER keyword at the end of each chain.
Termini groups like ACE or NME are not recognized by CS2BACKBONE: leave their atoms out of ATOMS.

In addition to the structure one needs to provide a list of chemical shifts to be calculated using one
file per nucleus type (CAshifts.dat, CBshifts.dat, Cshifts.dat, Hshifts.dat, HAshifts.dat, Nshifts.dat),
add only the files for the nuclei you need, but each file should include all protein residues.
A chemical shift for a nucleus is calculated if a value greater than 0 is provided.
For practical purposes the value can correspond to the experimental value.
Residues numbers should match that used in the pdb file, but must be positive, so double check the pdb.
The first and last residue of each chain should be preceded by a # character.

````
CAshifts.dat:
#1 0.0
2 55.5
3 58.4
.
.
#last 0.0
#first of second chain
.
#last of second chain
````

The default behavior is to store the values for the active nuclei in components (ca-#, cb-#,
co-#, ha-#, hn-#, nh-# and expca-#, expcb-#, expco-#, expha-#, exphn-#, exp-nh#) with NOEXP it is possible
to only store the back-calculated values, where # includes a chain and residue number.

One additional file is always needed in the folder DATADIR: camshift.db. This file includes all the parameters needed to
calculate the chemical shifts and can be found in regtest/isdb/rt-cs2backbone/data/ .

Additional material and examples can be also found in the tutorials as well as in the cs2backbone regtests
in the isdb folder.

## Examples

In this first example the chemical shifts are used to calculate a collective variable to be used
in NMR driven Metadynamics that is similar to what was done in the second paper cited below:

```plumed
#SETTINGS
whole: GROUP ATOMS=2612-2514:-1,961-1:-1,2466-962:-1,2513-2467:-1
WHOLEMOLECULES ENTITY0=whole
MOLINFO STRUCTURE=regtest/isdb/rt-cs2backbone/data/template.pdb
cs: CS2BACKBONE ...
   ATOMS=1-2612
   DATADIR=regtest/isdb/rt-cs2backbone/data/
   CAMSHIFT NOPBC
...

metad: METAD ARG=cs HEIGHT=0.5 SIGMA=0.1 PACE=200 BIASFACTOR=10
PRINT ARG=cs,metad.bias FILE=COLVAR STRIDE=100
```

In this second example the chemical shifts are used as replica-averaged restrained as was done in the fourth and fifth paper cited below.

```plumed
#SETTINGS NREPLICAS=2
MOLINFO STRUCTURE=regtest/isdb/rt-cs2backbone/data/template.pdb
cs: CS2BACKBONE ATOMS=1-174 DATADIR=regtest/isdb/rt-cs2backbone/data/
encs: ENSEMBLE ARG=(cs\.hn-.*),(cs\.nh-.*)
stcs: STATS ARG=encs.* SQDEVSUM PARARG=(cs\.exphn-.*),(cs\.expnh-.*)
RESTRAINT ARG=stcs.sqdevsum AT=0 KAPPA=0 SLOPE=24

PRINT ARG=(cs\.hn-.*),(cs\.nh-.*) FILE=RESTRAINT STRIDE=100
```

This third example show how to use chemical shifts to calculate a [METAINFERENCE](METAINFERENCE.md) score .

```plumed
MOLINFO STRUCTURE=regtest/isdb/rt-cs2backbone/data/template.pdb
cs: CS2BACKBONE ...
   ATOMS=1-174
   DATADIR=regtest/isdb/rt-cs2backbone/data/
   SIGMA_MEAN0=1.0 DOSCORE
...
csbias: BIASVALUE ARG=cs.score

PRINT ARG=(cs\.hn-.*),(cs\.nh-.*) FILE=CS.dat STRIDE=1000
PRINT ARG=cs.score FILE=BIAS STRIDE=100
```

*/
//+ENDPLUMEDOC

class CS2BackboneDB {
  enum { STD, GLY, PRO};
  enum { HA_ATOM, H_ATOM, N_ATOM, CA_ATOM, CB_ATOM, C_ATOM };
  static const unsigned aa_kind = 3;
  static const unsigned atm_kind = 6;
  static const unsigned numXtraDists = 27;

  // ALA, ARG, ASN, ASP, CYS, GLU, GLN, GLY, HIS, ILE, LEU, LYS, MET, PHE, PRO, SER, THR, TRP, TYR, VAL
  double c_aa[aa_kind][atm_kind][20] {};
  double c_aa_prev[aa_kind][atm_kind][20] {};
  double c_aa_succ[aa_kind][atm_kind][20] {};
  double co_bb[aa_kind][atm_kind][16] {};
  double co_sc_[aa_kind][atm_kind][20][20] {};
  double co_xd[aa_kind][atm_kind][numXtraDists] {};
  double co_sphere[aa_kind][atm_kind][2][8] {};
  // for ring current effects
  // Phe, Tyr, Trp_1, Trp_2, His
  double co_ring[aa_kind][atm_kind][5] {};
  // for dihedral angles
  // co * (a * cos(3 * omega + c) + b * cos(omega + d))
  double co_da[aa_kind][atm_kind][3] {};
  double pars_da[aa_kind][atm_kind][3][5] {};

public:

  inline unsigned kind(const std::string &s) {
    if(s=="GLY") {
      return GLY;
    } else if(s=="PRO") {
      return PRO;
    }
    return STD;
  }

  inline unsigned atom_kind(const std::string &s) {
    if(s=="HA") {
      return HA_ATOM;
    } else if(s=="H") {
      return H_ATOM;
    } else if(s=="N") {
      return N_ATOM;
    } else if(s=="CA") {
      return CA_ATOM;
    } else if(s=="CB") {
      return CB_ATOM;
    } else if(s=="C") {
      return C_ATOM;
    }
    return -1;
  }

  unsigned get_numXtraDists() {
    return numXtraDists;
  }

  //PARAMETERS
  inline double * CONSTAACURR(const unsigned a_kind, const unsigned at_kind) {
    return c_aa[a_kind][at_kind];
  }
  inline double * CONSTAANEXT(const unsigned a_kind, const unsigned at_kind) {
    return c_aa_succ[a_kind][at_kind];
  }
  inline double * CONSTAAPREV(const unsigned a_kind, const unsigned at_kind) {
    return c_aa_prev[a_kind][at_kind];
  }
  inline double * CONST_BB2(const unsigned a_kind, const unsigned at_kind) {
    return co_bb[a_kind][at_kind];
  }
  inline double * CONST_SC2(const unsigned a_kind, const unsigned at_kind, unsigned res_type) {
    return co_sc_[a_kind][at_kind][res_type];
  }
  inline double * CONST_XD(const unsigned a_kind, const unsigned at_kind) {
    return co_xd[a_kind][at_kind];
  }
  inline double * CO_SPHERE(const unsigned a_kind, const unsigned at_kind, unsigned exp_type) {
    return co_sphere[a_kind][at_kind][exp_type];
  }
  inline double * CO_RING(const unsigned a_kind, const unsigned at_kind) {
    return co_ring[a_kind][at_kind];
  }
  inline double * CO_DA(const unsigned a_kind, const unsigned at_kind) {
    return co_da[a_kind][at_kind];
  }
  inline double * PARS_DA(const unsigned a_kind, const unsigned at_kind, const unsigned ang_kind) {
    return pars_da[a_kind][at_kind][ang_kind];
  }

  void parse(const std::string &file, const double dscale) {
    std::ifstream in;
    in.open(pathFromUTF8(file));
    if(!in) {
      plumed_merror("Unable to open DB file: " + file);
    }

    unsigned c_kind = 0;
    unsigned c_atom = 0;

    for(unsigned i=0; i<3; i++)
      for(unsigned j=0; j<6; j++) {
        for(unsigned k=0; k<20; k++) {
          c_aa[i][j][k]=0.;
          c_aa_prev[i][j][k]=0.;
          c_aa_succ[i][j][k]=0.;
          for(unsigned m=0; m<20; m++) {
            co_sc_[i][j][k][m]=0.;
          }
        }
        for(unsigned k=0; k<16; k++) {
          co_bb[i][j][k]=0.;
        }
        for(unsigned k=0; k<8; k++) {
          co_sphere[i][j][0][k]=0.;
          co_sphere[i][j][1][k]=0.;
        }
        for(unsigned k=0; k<3; k++) {
          co_da[i][j][k]=0.;
          for(unsigned l=0; l<5; l++) {
            pars_da[i][j][k][l]=0.;
          }
        }
        for(unsigned k=0; k<5; k++) {
          co_ring[i][j][k]=0.;
        }
        for(unsigned k=0; k<numXtraDists; k++) {
          co_xd[i][j][k]=0.;
        }
      }

    while(!in.eof()) {
      std::string line;
      getline(in,line);
      if(line.compare(0,1,"#")==0) {
        continue;
      }
      std::vector<std::string> tok;
      std::vector<std::string> tmp;
      tok = split(line,' ');
      for(unsigned q=0; q<tok.size(); q++)
        if(tok[q].size()) {
          tmp.push_back(tok[q]);
        }
      tok = tmp;
      if(tok.size()==0) {
        continue;
      }
      if(tok[0]=="PAR") {
        c_kind = kind(tok[2]);
        c_atom = atom_kind(tok[1]);
        continue;
      } else if(tok[0]=="WEIGHT") {
        continue;
      } else if(tok[0]=="FLATBTM") {
        continue;
      } else if (tok[0] == "SCALEHARM") {
        continue;
      } else if (tok[0] == "TANHAMPLI") {
        continue;
      } else if (tok[0] == "ENDHARMON") {
        continue;
      } else if (tok[0] == "MAXRCDEVI") {
        continue;
      } else if (tok[0] == "RANDCOIL") {
        continue;
      } else if (tok[0] == "CONST") {
        continue;
      } else if (tok[0] == "CONSTAA") {
        assign(c_aa[c_kind][c_atom],tok,1);
        continue;
      } else if (tok[0] == "CONSTAA-1") {
        assign(c_aa_prev[c_kind][c_atom],tok,1);
        continue;
      } else if (tok[0] == "CONSTAA+1") {
        assign(c_aa_succ[c_kind][c_atom],tok,1);
        continue;
      } else if (tok[0] == "COBB1") {
        continue;
      } else if (tok[0] == "COBB2") {
        //angstrom to nm
        assign(co_bb[c_kind][c_atom],tok,dscale);
        continue;
      } else if (tok[0] == "SPHERE1") {
        // angstrom^-3 to nm^-3
        assign(co_sphere[c_kind][c_atom][0],tok,1./(dscale*dscale*dscale));
        continue;
      } else if (tok[0] == "SPHERE2") {
        //angstrom to nm
        assign(co_sphere[c_kind][c_atom][1],tok,dscale);
        continue;
      } else if (tok[0] == "DIHEDRALS") {
        assign(co_da[c_kind][c_atom],tok,1);
        continue;
      } else if (tok[0] == "RINGS") {
        // angstrom^-3 to nm^-3
        assign(co_ring[c_kind][c_atom],tok,1./(dscale*dscale*dscale));
        for(unsigned i=1; i<tok.size(); i++) {
          co_ring[c_kind][c_atom][i-1] *= 1000;
        }
        continue;
      } else if (tok[0] == "HBONDS") {
        continue;
      } else if (tok[0] == "XTRADISTS") {
        //angstrom to nm
        assign(co_xd[c_kind][c_atom],tok,dscale);
        continue;
      } else if(tok[0]=="DIHEDPHI") {
        assign(pars_da[c_kind][c_atom][0],tok,1);
        continue;
      } else if(tok[0]=="DIHEDPSI") {
        assign(pars_da[c_kind][c_atom][1],tok,1);
        continue;
      } else if(tok[0]=="DIHEDCHI1") {
        assign(pars_da[c_kind][c_atom][2],tok,1);
        continue;
      }

      bool ok = false;
      const std::string scIdent1 [] = {"COSCALA1", "COSCARG1", "COSCASN1", "COSCASP1", "COSCCYS1", "COSCGLN1", "COSCGLU1",
                                       "COSCGLY1", "COSCHIS1", "COSCILE1", "COSCLEU1", "COSCLYS1", "COSCMET1", "COSCPHE1",
                                       "COSCPRO1", "COSCSER1", "COSCTHR1", "COSCTRP1", "COSCTYR1", "COSCVAL1"
                                      };

      for(unsigned scC = 0; scC < 20; scC++) {
        if(tok[0]==scIdent1[scC]) {
          ok = true;
          break;
        }
      }
      if(ok) {
        continue;
      }

      const std::string scIdent2 [] = {"COSCALA2", "COSCARG2", "COSCASN2", "COSCASP2", "COSCCYS2", "COSCGLN2", "COSCGLU2",
                                       "COSCGLY2", "COSCHIS2", "COSCILE2", "COSCLEU2", "COSCLYS2", "COSCMET2", "COSCPHE2",
                                       "COSCPRO2", "COSCSER2", "COSCTHR2", "COSCTRP2", "COSCTYR2", "COSCVAL2"
                                      };

      for(unsigned scC = 0; scC < 20; scC++) {
        if(tok[0]==scIdent2[scC]) {
          //angstrom to nm
          assign(co_sc_[c_kind][c_atom][scC],tok,dscale);
          ok = true;
          break;
        }
      }
      if(ok) {
        continue;
      }

      if(tok.size()) {
        std::string str_err = "DB WARNING: unrecognized token: " + tok[0];
        plumed_merror(str_err);
      }
    }
    in.close();
  }

private:

  std::vector<std::string> &split(const std::string &s, char delim, std::vector<std::string> &elems) {
    std::stringstream ss(s);
    std::string item;
    while (getline(ss, item, delim)) {
      elems.push_back(item);
    }
    return elems;
  }

  std::vector<std::string> split(const std::string &s, char delim) {
    std::vector<std::string> elems;
    split(s, delim, elems);
    return elems;
  }

  void assign(double * f, const std::vector<std::string> & v, const double scale) {
    for(unsigned i=1; i<v.size(); i++) {
      f[i-1] = scale*(atof(v[i].c_str()));
      if(std::abs(f[i-1])<0.000001) {
        f[i-1]=0.;
      }
    }
  }
};

class CS2Backbone : public MetainferenceBase {
  struct ChemicalShift {
    double exp_cs;              // a reference chemical shifts
    Value *comp;                // a pointer to the component
    unsigned res_kind;          // residue type (STD/GLY/PRO)
    unsigned atm_kind;          // nuclues (HA/CA/CB/CO/NH/HN)
    unsigned res_type_prev;     // previous residue (ALA/VAL/..)
    unsigned res_type_curr;     // current residue (ALA/VAL/..)
    unsigned res_type_next;     // next residue (ALA/VAL/..)
    std::string res_name;       // residue name
    std::string nucleus;        // chemical shift
    bool has_chi1;              // does we have a chi1
    unsigned csatoms;           // fixed number of atoms used
    unsigned totcsatoms;        // number of atoms used
    int res_num;                // residue number
    unsigned chain;             // chain number
    unsigned ipos;              // index of the atom for which we are calculating the chemical shifts
    std::vector<unsigned> bb;        // atoms for the previous, current and next backbone
    std::vector<unsigned> side_chain;// atoms for the current sidechain
    std::vector<int> xd1;            // additional couple of atoms
    std::vector<int> xd2;            // additional couple of atoms
    std::vector<unsigned> box_nb;    // non-bonded atoms

    ChemicalShift():
      exp_cs(0.),
      comp(NULL),
      res_kind(0),
      atm_kind(0),
      res_type_prev(0),
      res_type_curr(0),
      res_type_next(0),
      res_name(""),
      nucleus(""),
      has_chi1(true),
      csatoms(0),
      totcsatoms(0),
      res_num(0),
      chain(0),
      ipos(0) {
      xd1.reserve(26);
      xd2.reserve(26);
      box_nb.reserve(150);
    }
  };

  struct RingInfo {
    enum {R_PHE, R_TYR, R_TRP1, R_TRP2, R_HIS};
    unsigned rtype;    // one out of five different types
    unsigned atom[6];  // up to six member per ring
    unsigned numAtoms; // number of ring members (5 or 6)
    Vector position;   // center of ring coordinates
    Vector normVect;   // ring plane normal std::vector
    Vector g[6];       // std::vector of the std::vectors used for normVect
    double lengthN2;   // square of length of normVect
    double lengthNV;   // length of normVect
    RingInfo():
      rtype(0),
      numAtoms(0),
      lengthN2(NAN),
      lengthNV(NAN) {
      for(unsigned i=0; i<6; i++) {
        atom[i]=0;
      }
    }
  };

  enum aa_t {ALA, ARG, ASN, ASP, CYS, GLN, GLU, GLY, HIS, ILE, LEU, LYS, MET, PHE, PRO, SER, THR, TRP, TYR, VAL, UNK};
  enum sequence_t {Np, CAp, HAp, Cp, Op, Nc, Hc, CAc, HAc, Cc, Oc, Nn, Hn, CAn, HAn, Cn, CBc, CGc};

  CS2BackboneDB    db;
  std::vector<ChemicalShift> chemicalshifts;

  std::vector<RingInfo> ringInfo;
  std::vector<unsigned> type;
  std::vector<int> res_num;
  // chain of each atom (an index), used together with res_num
  std::vector<unsigned> res_chain;
  // position in the ATOMS list of each atom of the template (by AtomNumber::index())
  std::vector<int> atom_pos_;
  // the derivatives of chemical shift cs are stored in [cs_offset_[cs],cs_offset_[cs+1])
  std::vector<unsigned> cs_offset_;
  // the atom of each derivative (it changes only when the neighbour list is updated)
  std::vector<unsigned> cs_atoms_;
  // the chemical shifts computed by this rank are [cs_begin_,cs_end_)
  unsigned         cs_begin_;
  unsigned         cs_end_;
  unsigned         box_nupdate;
  unsigned         box_count;
  bool             trialGeometry_=false;
  bool             neighborInitialized_=false;
  bool             camshift;
  bool             pbc;
  bool             serial;

  void init_cs(const std::string &file, const std::string &k, const PDB &pdb);
  void update_neighb();
  void set_layout(const unsigned cs);
  void get_block(const unsigned r, const unsigned size, unsigned &b, unsigned &e) const;
  unsigned atomPos(const AtomNumber &a) const;
  void compute_ring_parameters();
  void init_types(const PDB &pdb);
  void init_rings(const PDB &pdb);
  static aa_t frag2enum(const std::string &aa);
  static std::vector<std::string> side_chain_atoms(const std::string &s);
  static bool isSP2(const std::string & resType, const std::string & atomName);
  static bool is_chi1_cx(const std::string & frg, const std::string & atm);
  static void xdist_name_map(std::string & name);

public:

  explicit CS2Backbone(const ActionOptions&);
  static void registerKeywords( Keywords& keys );
  void calculate() override;
};

PLUMED_REGISTER_ACTION(CS2Backbone,"CS2BACKBONE")

void CS2Backbone::registerKeywords( Keywords& keys ) {
  MetainferenceBase::registerKeywords( keys );
  keys.addFlag("NOPBC",false,"ignore the periodic boundary conditions when calculating distances");
  keys.addFlag("SERIAL",false,"Perform the calculation in serial - for debug purpose");
  keys.add("atoms","ATOMS","The atoms to be included in the calculation, e.g. the whole protein.");
  keys.add("compulsory","DATADIR","data/","The folder with the experimental chemical shifts.");
  keys.add("hidden","TEMPLATE","Removed. The topology of the protein is taken from MOLINFO: replace TEMPLATE=file.pdb with a MOLINFO STRUCTURE=DATADIR/file.pdb placed before this action");
  keys.add("compulsory","NEIGH_FREQ","20","Period in step for neighbor list update.");
  keys.addFlag("CAMSHIFT",false,"Set to TRUE if you to calculate a single CamShift score.");
  keys.addFlag("NOEXP",false,"Set to TRUE if you don't want to have fixed components with the experimental values.");
  keys.addOutputComponent("ha","default","scalar","the calculated Ha hydrogen chemical shifts");
  keys.addOutputComponent("hn","default","scalar","the calculated H hydrogen chemical shifts");
  keys.addOutputComponent("nh","default","scalar","the calculated N nitrogen chemical shifts");
  keys.addOutputComponent("ca","default","scalar","the calculated Ca carbon chemical shifts");
  keys.addOutputComponent("cb","default","scalar","the calculated Cb carbon chemical shifts");
  keys.addOutputComponent("co","default","scalar","the calculated C' carbon chemical shifts");
  keys.addOutputComponent("expha","default","scalar","the experimental Ha hydrogen chemical shifts");
  keys.addOutputComponent("exphn","default","scalar","the experimental H hydrogen chemical shifts");
  keys.addOutputComponent("expnh","default","scalar","the experimental N nitrogen chemical shifts");
  keys.addOutputComponent("expca","default","scalar","the experimental Ca carbon chemical shifts");
  keys.addOutputComponent("expcb","default","scalar","the experimental Cb carbon chemical shifts");
  keys.addOutputComponent("expco","default","scalar","the experimental C' carbon chemical shifts");
  keys.setValueDescription("scalar","the backbone chemical shifts");
  keys.addDOI("10.1021/ja903772t");
  keys.addDOI("10.1073/pnas.1218350110");
  keys.addDOI("10.1016/j.str.2010.04.016");
  keys.addDOI("10.1021/ja210951z");
  keys.addDOI("10.1021/jp3106666");
}

CS2Backbone::CS2Backbone(const ActionOptions&ao):
  PLUMED_METAINF_INIT(ao),
  cs_begin_(0),
  cs_end_(0),
  camshift(false),
  pbc(true),
  serial(false) {
  std::vector<AtomNumber> used_atoms;
  parseAtomList("ATOMS",used_atoms);
  if(used_atoms.empty()) {
    error("ATOMS is needed: the atoms of the protein");
  }

  parseFlag("CAMSHIFT",camshift);
  if(camshift&&getDoScore()) {
    plumed_merror("It is not possible to use CAMSHIFT and DOSCORE at the same time");
  }

  bool nopbc=!pbc;
  parseFlag("NOPBC",nopbc);
  pbc=!nopbc;

  parseFlag("SERIAL",serial);

  bool noexp=false;
  parseFlag("NOEXP",noexp);

  std::string stringa_data;
  parse("DATADIR",stringa_data);

  std::string stringa_template;
  parse("TEMPLATE",stringa_template);

  box_count=0;
  box_nupdate=20;
  parse("NEIGH_FREQ", box_nupdate);

  if(stringa_template.length()>0) {
    const std::string oldpdb = stringa_data + ((stringa_data.empty() || stringa_data.back()=='/') ? "" : "/") + stringa_template;
    plumed_merror("the TEMPLATE keyword has been removed: the topology of the protein is now taken from MOLINFO. "
                  "Remove TEMPLATE=" + stringa_template + " from this action and put MOLINFO STRUCTURE=" + oldpdb +
                  " before it. If a MOLINFO with the same atom and residue names is already there, just remove TEMPLATE: "
                  "the structure given to MOLINFO can contain more atoms than those selected by ATOMS");
  }

  std::string stringadb  = stringa_data + std::string("/camshift.db");

  /* Length conversion (parameters are tuned for angstrom) */
  double scale=1.;
  if(!usingNaturalUnits()) {
    scale = 10.*getUnits().getLength();
  }

  log.printf("  Initialization of the predictor ...\n");
  db.parse(stringadb,scale);

  // the topology comes from MOLINFO, restricted to the atoms in ATOMS:
  // the atoms are then addressed by their position in ATOMS
  auto* moldat=plumed.getActionSet().selectLatest<GenericMolInfo*>(this);
  if( !moldat || moldat->getPDBsize()==0 ) {
    plumed_merror("CS2BACKBONE requires a MOLINFO with a STRUCTURE before this action: the topology of the protein is built from its atom and residue names");
  }
  {
    unsigned maxindex=0;
    for(const auto & a : used_atoms) {
      maxindex=std::max(maxindex,a.index());
    }
    atom_pos_.assign(maxindex+1,-1);
    for(unsigned i=0; i<used_atoms.size(); i++) {
      if(atom_pos_[used_atoms[i].index()]!=-1) {
        plumed_merror("an atom is listed twice in ATOMS");
      }
      if( !moldat->checkForAtom(used_atoms[i]) ) {
        plumed_merror("atom " + std::to_string(used_atoms[i].serial()) + " is selected by ATOMS but is not in the structure given to MOLINFO");
      }
      atom_pos_[used_atoms[i].index()]=i;
    }
  }
  log.printf("  Topology built from the structure of MOLINFO %s\n", moldat->getLabel().c_str());
  const PDB pdb = moldat->getPDB().selectAtoms(used_atoms);

  // first of all we build the list of chemical shifts we want to predict
  log.printf("  Reading experimental data ...\n");
  log.flush();
  stringadb = stringa_data + std::string("/CAshifts.dat");
  log.printf("  Initializing CA shifts %s\n", stringadb.c_str());
  init_cs(stringadb, "CA", pdb);
  stringadb = stringa_data + std::string("/CBshifts.dat");
  log.printf("  Initializing CB shifts %s\n", stringadb.c_str());
  init_cs(stringadb, "CB", pdb);
  stringadb = stringa_data + std::string("/Cshifts.dat");
  log.printf("  Initializing C' shifts %s\n", stringadb.c_str());
  init_cs(stringadb, "C", pdb);
  stringadb = stringa_data + std::string("/HAshifts.dat");
  log.printf("  Initializing HA shifts %s\n", stringadb.c_str());
  init_cs(stringadb, "HA", pdb);
  stringadb = stringa_data + std::string("/Hshifts.dat");
  log.printf("  Initializing H shifts %s\n", stringadb.c_str());
  init_cs(stringadb, "H", pdb);
  stringadb = stringa_data + std::string("/Nshifts.dat");
  log.printf("  Initializing N shifts %s\n", stringadb.c_str());
  init_cs(stringadb, "N", pdb);

  if(chemicalshifts.size()==0) {
    plumed_merror("There are no chemical shifts to calculate, there must be at least a not empty file (CA|CB|C|HA|H|N|shifts.dat)");
  }

  init_types(pdb);
  init_rings(pdb);

  log<<"  Bibliography "
     <<plumed.cite("Kohlhoff K, Robustelli P, Cavalli A, Salvatella A, Vendruscolo M, J. Am. Chem. Soc. 131, 13894 (2009)");
  if(camshift) {
    log<<plumed.cite("Granata D, Camilloni C, Vendruscolo M, Laio A, Proc. Natl. Acad. Sci. USA 110, 6817 (2013)");
  } else {
    log<<plumed.cite("Camilloni C, Robustelli P, De Simone A, Cavalli A, Vendruscolo M, J. Am. Chem. Soc. 134, 3968 (2012)");
  }
  log<<plumed.cite("Bonomi M, Camilloni C, Bioinformatics, 33, 3999 (2017)");
  log<<"\n";

  if(camshift) {
    noexp = true;
    addValueWithDerivatives();
    setNotPeriodic();
  } else {
    for(unsigned cs=0; cs<chemicalshifts.size(); cs++) {
      std::string num;
      Tools::convert(chemicalshifts[cs].res_num,num);
      std::string chain_num;
      Tools::convert(chemicalshifts[cs].chain,chain_num);
      if(getDoScore()) {
        addComponent(chemicalshifts[cs].nucleus+chain_num+"-"+num);
        componentIsNotPeriodic(chemicalshifts[cs].nucleus+chain_num+"-"+num);
        chemicalshifts[cs].comp = getPntrToComponent(chemicalshifts[cs].nucleus+chain_num+"-"+num);
        setParameter(chemicalshifts[cs].exp_cs);
      } else {
        addComponentWithDerivatives(chemicalshifts[cs].nucleus+chain_num+"-"+num);
        componentIsNotPeriodic(chemicalshifts[cs].nucleus+chain_num+"-"+num);
        chemicalshifts[cs].comp = getPntrToComponent(chemicalshifts[cs].nucleus+chain_num+"-"+num);
      }
    }
    if(getDoScore()) {
      Initialise(chemicalshifts.size());
    }
  }

  if(!noexp) {
    for(unsigned cs=0; cs<chemicalshifts.size(); cs++) {
      std::string num;
      Tools::convert(chemicalshifts[cs].res_num,num);
      std::string chain_num;
      Tools::convert(chemicalshifts[cs].chain,chain_num);
      addComponent("exp"+chemicalshifts[cs].nucleus+chain_num+"-"+num);
      componentIsNotPeriodic("exp"+chemicalshifts[cs].nucleus+chain_num+"-"+num);
      Value* comp=getPntrToComponent("exp"+chemicalshifts[cs].nucleus+chain_num+"-"+num);
      comp->set(chemicalshifts[cs].exp_cs);
    }
  }

  requestAtoms(used_atoms, false);
  setDerivatives();
  checkRead();
}

void CS2Backbone::init_cs(const std::string &file, const std::string &nucl, const PDB &pdb) {
  // number of chains
  std::vector<std::string> chains;
  pdb.getChainNames( chains );
  unsigned ichain=0;

  std::ifstream in;
  in.open(pathFromUTF8(file));
  if(!in) {
    return;
  }
  std::istream_iterator<std::string> iter(in), end;
  unsigned begin=0;

  while(iter!=end) {
    std::string tok = *iter;
    ++iter;
    if(tok[0]=='#') {
      ++iter;
      if(begin==1) {
        begin=0;
        ichain++;
      } else {
        begin=1;
      }
      continue;
    }
    const int resnum = atoi(tok.c_str());
    tok = *iter;
    ++iter;
    double cs = atof(tok.c_str());
    if(cs==0) {
      continue;
    }
    if(ichain>=chains.size()) {
      error("the chemical shifts in " + file + " are for more chains than the " + std::to_string(chains.size()) +
            " of the protein structure. The first and the last residue of each chain should be annotated as #");
    }

    int fres, lres;
    std::string errmsg;
    pdb.getResidueRange(chains[ichain], fres, lres, errmsg);
    if(resnum==fres||resnum==lres) {
      plumed_merror("First and Last residue of each chain should be annotated as # in " + file + " Remember that residue numbers should match");
    }

    // check in the PDB for the chain/residue/atom and enable the chemical shift
    std::string RES = pdb.getResidueName(resnum, chains[ichain]);
    if(RES=="HIE"||RES=="HIP"||RES=="HIS"||RES=="HSP"||RES=="HSE"||RES=="CYS"||RES=="GLH"||RES=="ASH"||RES=="UNK") {
      continue;
    }
    if(RES=="GLN"&&nucl=="CB") {
      continue;
    }
    if(RES=="ILE"&&nucl=="CB") {
      continue;
    }
    if(RES=="PRO"&&nucl=="N") {
      continue;
    }
    if(RES=="PRO"&&nucl=="H") {
      continue;
    }
    if(RES=="PRO"&&nucl=="CB") {
      continue;
    }
    if(RES=="GLY"&&nucl=="HA") {
      continue;
    }
    if(RES=="GLY"&&nucl=="CB") {
      continue;
    }

    ChemicalShift tmp_cs;

    tmp_cs.exp_cs = cs;
    if(nucl=="CA") {
      tmp_cs.nucleus = "ca-";
    } else if(nucl=="CB") {
      tmp_cs.nucleus = "cb-";
    } else if(nucl=="C") {
      tmp_cs.nucleus = "co-";
    } else if(nucl=="HA") {
      tmp_cs.nucleus = "ha-";
    } else if(nucl=="H") {
      tmp_cs.nucleus = "hn-";
    } else if(nucl=="N") {
      tmp_cs.nucleus = "nh-";
    }
    tmp_cs.chain = ichain;
    tmp_cs.res_num = resnum;
    tmp_cs.res_type_curr = frag2enum(RES);
    tmp_cs.res_type_prev = frag2enum(pdb.getResidueName(resnum-1, chains[ichain]));
    tmp_cs.res_type_next = frag2enum(pdb.getResidueName(resnum+1, chains[ichain]));
    tmp_cs.res_name = RES;
    tmp_cs.res_kind = db.kind(RES);
    tmp_cs.atm_kind = db.atom_kind(nucl);
    if(RES!="ALA"&&RES!="GLY") {
      tmp_cs.bb.resize(18);
      tmp_cs.has_chi1=true;
    } else {
      tmp_cs.bb.resize(16);
      tmp_cs.has_chi1=false;
    }

    std::vector<AtomNumber> res_atoms = pdb.getAtomsInResidue(resnum, chains[ichain]);
    // find the position of the nucleus and of the other backbone atoms as well as for phi/psi/chi
    for(unsigned a=0; a<res_atoms.size(); a++) {
      std::string AN = pdb.getAtomName(res_atoms[a]);
      if(nucl=="HA"&&(AN=="HA"||AN=="HA1"||AN=="HA3")) {
        tmp_cs.ipos = atomPos(res_atoms[a]);
      } else if(nucl=="H"&&(AN=="H"||AN=="HN")) {
        tmp_cs.ipos = atomPos(res_atoms[a]);
      } else if(nucl=="N"&&AN=="N") {
        tmp_cs.ipos = atomPos(res_atoms[a]);
      } else if(nucl=="CA"&&AN=="CA") {
        tmp_cs.ipos = atomPos(res_atoms[a]);
      } else if(nucl=="CB"&&AN=="CB") {
        tmp_cs.ipos = atomPos(res_atoms[a]);
      } else if(nucl=="C"&&AN=="C" ) {
        tmp_cs.ipos = atomPos(res_atoms[a]);
      }
    }

    std::vector<AtomNumber> prev_res_atoms = pdb.getAtomsInResidue(resnum-1, chains[ichain]);
    // find the position of the previous residues backbone atoms
    for(unsigned a=0; a<prev_res_atoms.size(); a++) {
      std::string AN = pdb.getAtomName(prev_res_atoms[a]);
      if(AN=="N")                             {
        tmp_cs.bb[Np]  = atomPos(prev_res_atoms[a]);
      } else if(AN=="CA")                       {
        tmp_cs.bb[CAp] = atomPos(prev_res_atoms[a]);
      } else if(AN=="HA"||AN=="HA1"||AN=="HA3") {
        tmp_cs.bb[HAp] = atomPos(prev_res_atoms[a]);
      } else if(AN=="C" )                       {
        tmp_cs.bb[Cp]  = atomPos(prev_res_atoms[a]);
      } else if(AN=="O" )                       {
        tmp_cs.bb[Op]  = atomPos(prev_res_atoms[a]);
      }
    }

    for(unsigned a=0; a<res_atoms.size(); a++) {
      std::string AN = pdb.getAtomName(res_atoms[a]);
      if(AN=="N")                                         {
        tmp_cs.bb[Nc]  = atomPos(res_atoms[a]);
      } else if(AN=="H" ||AN=="HN"||(AN=="CD"&&RES=="PRO")) {
        tmp_cs.bb[Hc]  = atomPos(res_atoms[a]);
      } else if(AN=="CA")                                   {
        tmp_cs.bb[CAc] = atomPos(res_atoms[a]);
      } else if(AN=="HA"||AN=="HA1"||AN=="HA3")             {
        tmp_cs.bb[HAc] = atomPos(res_atoms[a]);
      } else if(AN=="C" )                                   {
        tmp_cs.bb[Cc]  = atomPos(res_atoms[a]);
      } else if(AN=="O" )                                   {
        tmp_cs.bb[Oc]  = atomPos(res_atoms[a]);
      }

      if(RES!="ALA"&&RES!="GLY") {
        if(AN=="CB") {
          tmp_cs.bb[CBc] = atomPos(res_atoms[a]);
        }
        if(is_chi1_cx(RES,AN)) {
          tmp_cs.bb[CGc] = atomPos(res_atoms[a]);
        }
      }
    }

    std::vector<AtomNumber> next_res_atoms = pdb.getAtomsInResidue(resnum+1, chains[ichain]);
    std::string NRES = pdb.getResidueName(resnum+1, chains[ichain]);
    // find the position of the previous residues backbone atoms
    for(unsigned a=0; a<next_res_atoms.size(); a++) {
      std::string AN = pdb.getAtomName(next_res_atoms[a]);
      if(AN=="N")                                          {
        tmp_cs.bb[Nn]  = atomPos(next_res_atoms[a]);
      } else if(AN=="H" ||AN=="HN"||(AN=="CD"&&NRES=="PRO")) {
        tmp_cs.bb[Hn]  = atomPos(next_res_atoms[a]);
      } else if(AN=="CA")                                    {
        tmp_cs.bb[CAn] = atomPos(next_res_atoms[a]);
      } else if(AN=="HA"||AN=="HA1"||AN=="HA3")              {
        tmp_cs.bb[HAn] = atomPos(next_res_atoms[a]);
      } else if(AN=="C" )                                    {
        tmp_cs.bb[Cn]  = atomPos(next_res_atoms[a]);
      }
    }

    // set sidechain atoms
    std::vector<std::string> sc_atm = side_chain_atoms(RES);

    for(unsigned sc=0; sc<sc_atm.size(); sc++) {
      for(unsigned aa=0; aa<res_atoms.size(); aa++) {
        if(pdb.getAtomName(res_atoms[aa])==sc_atm[sc]) {
          tmp_cs.side_chain.push_back(atomPos(res_atoms[aa]));
        }
      }
    }

    // find atoms for extra distances
    const std::string atomsP1[] =  {"H", "H", "H", "C", "C", "C", "O", "O", "O", "N", "N", "N", "O", "O", "O", "N", "N", "N", "CG", "CG", "CG", "CG", "CG", "CG", "CG", "CA"};
    const int resOffsetP1[] = { 0,   0,   0,  -1,  -1,  -1,   0,   0,   0,   1,   1,   1,   -1,  -1,  -1,  0,   0,   0,   0,    0,    0,    0,    0,    -1,   1,    -1};

    const std::string atomsP2[] =  {"HA", "C", "CB", "HA", "C", "CB", "HA", "N", "CB", "HA", "N", "CB", "HA", "N", "CB", "HA", "N", "CB", "HA", "N", "C", "C", "N", "CA", "CA", "CA"};
    const int resOffsetP2[] = { 0,    0,   0,    0,    0,   0,    0,    0,   0,    0,    0,   0,    -1,  -1,   -1,   -1,  -1,   -1,   0,    0,   0,   -1,  1,   0,    0,    1};

    for(unsigned q=0; q<db.get_numXtraDists()-1; q++) {
      std::vector<AtomNumber> at1;
      if(resOffsetP1[q]== 0) {
        at1 = res_atoms;
      }
      if(resOffsetP1[q]==-1) {
        at1 = prev_res_atoms;
      }
      if(resOffsetP1[q]==+1) {
        at1 = next_res_atoms;
      }

      std::vector<AtomNumber> at2;
      if(resOffsetP2[q]== 0) {
        at2 = res_atoms;
      }
      if(resOffsetP2[q]==-1) {
        at2 = prev_res_atoms;
      }
      if(resOffsetP2[q]==+1) {
        at2 = next_res_atoms;
      }

      int tmp1 = -1;
      for(unsigned a=0; a<at1.size(); a++) {
        std::string name = pdb.getAtomName(at1[a]);
        xdist_name_map(name);

        if(name==atomsP1[q]) {
          tmp1 = atomPos(at1[a]);
          break;
        }
      }

      int tmp2 = -1;
      for(unsigned a=0; a<at2.size(); a++) {
        std::string name = pdb.getAtomName(at2[a]);
        xdist_name_map(name);

        if(name==atomsP2[q]) {
          tmp2 = atomPos(at2[a]);
          break;
        }
      }

      tmp_cs.xd1.push_back(tmp1);
      tmp_cs.xd2.push_back(tmp2);
    }

    // ready to add a new chemical shifts
    tmp_cs.csatoms = 1 + 16 + tmp_cs.side_chain.size() + 2*tmp_cs.xd1.size();
    if(tmp_cs.res_name!="ALA"&&tmp_cs.res_name!="GLY") {
      tmp_cs.csatoms += 2;
    }
    chemicalshifts.push_back(tmp_cs);
  }

  in.close();
}

// this assigns an atom-type to each atom of the pdb
void CS2Backbone::init_types(const PDB &pdb) {
  enum atom_t {D_C, D_H, D_N, D_O, D_S, D_C2, D_N2, D_O2};
  std::vector<AtomNumber> aa = pdb.getAtomNumbers();
  // these are indexed by the position of the atom in ATOMS
  res_num.assign(aa.size(),0);
  res_chain.assign(aa.size(),0);
  type.assign(aa.size(),0);
  std::map<std::string,unsigned> chain_index;
  for(unsigned i=0; i<aa.size(); i++) {
    const unsigned ipos = atomPos(aa[i]);
    const std::string chain = pdb.getChainID(aa[i]);
    if(chain_index.find(chain)==chain_index.end()) {
      const unsigned nchains=chain_index.size();
      chain_index[chain]=nchains;
    }
    res_chain[ipos] = chain_index[chain];
    const int frag = pdb.getResidueNumber(aa[i]);
    std::string fragName = pdb.getResidueName(aa[i]);
    std::string atom_name = pdb.getAtomName(aa[i]);
    char atom_type = atom_name[0];
    if(isdigit(atom_name[0])) {
      atom_type = atom_name[1];
    }
    res_num[ipos] = frag;
    unsigned t = 0;
    if (!isSP2(fragName, atom_name)) {
      if (atom_type == 'C') {
        t = D_C;
      } else if (atom_type == 'O') {
        t = D_O;
      } else if (atom_type == 'H') {
        t = D_H;
      } else if (atom_type == 'N') {
        t = D_N;
      } else if (atom_type == 'S') {
        t = D_S;
      } else {
        plumed_merror("Unknown atom type: " + atom_name);
      }
    } else {
      if (atom_type == 'C') {
        t = D_C2;
      } else if (atom_type == 'O') {
        t = D_O2;
      } else if (atom_type == 'N') {
        t = D_N2;
      } else {
        plumed_merror("Unknown atom type: " + atom_name);
      }
    }
    type[ipos] = t;
  }
}

void CS2Backbone::init_rings(const PDB &pdb) {
  const std::string pheTyr_n[] = {"CG","CD1","CE1","CZ","CE2","CD2"};
  const std::string trp1_n[]   = {"CD2","CE2","CZ2","CH2","CZ3","CE3"};
  const std::string trp2_n[]   = {"CG","CD1","NE1","CE2","CD2"};
  const std::string his_n[]    = {"CG","ND1","CD2","CE1","NE2"};

  // number of chains
  std::vector<std::string> chains;
  pdb.getChainNames( chains );
  unsigned total_rings_atoms = 0;

  // cycle over chains
  for(unsigned i=0; i<chains.size(); i++) {
    // cycle over the residues present in the chain, excluding the last one
    // (this works also with negative residue numbers and with gaps in the numbering)
    const std::vector<int> chain_res = pdb.getResiduesInChain( chains[i] );
    for(std::size_t ires=0; ires+1<chain_res.size(); ires++) {
      const int res = chain_res[ires];
      std::string frg = pdb.getResidueName(res, chains[i]);
      if(!((frg=="PHE")||(frg=="TYR")||(frg=="TRP")||
           (frg=="HIS")||(frg=="HIP")||(frg=="HID")||
           (frg=="HIE")||(frg=="HSD")||(frg=="HSE")||
           (frg=="HSP"))) {
        continue;
      }

      std::vector<AtomNumber> frg_atoms = pdb.getAtomsInResidue(res,chains[i]);

      if(frg=="PHE"||frg=="TYR") {
        RingInfo ri;
        for(unsigned a=0; a<frg_atoms.size(); a++) {
          unsigned atm = atomPos(frg_atoms[a]);
          for(unsigned aa=0; aa<6; aa++) {
            if(pdb.getAtomName(frg_atoms[a])==pheTyr_n[aa]) {
              ri.atom[aa] = atm;
              break;
            }
          }
        }
        ri.numAtoms = 6;
        total_rings_atoms += 6;
        if(frg=="PHE") {
          ri.rtype = RingInfo::R_PHE;
        }
        if(frg=="TYR") {
          ri.rtype = RingInfo::R_TYR;
        }
        ringInfo.push_back(ri);

      } else if(frg=="TRP") {
        //First ring
        RingInfo ri;
        for(unsigned a=0; a<frg_atoms.size(); a++) {
          unsigned atm = atomPos(frg_atoms[a]);
          for(unsigned aa=0; aa<6; aa++) {
            if(pdb.getAtomName(frg_atoms[a])==trp1_n[aa]) {
              ri.atom[aa] = atm;
              break;
            }
          }
        }
        ri.numAtoms = 6;
        total_rings_atoms += 6;
        ri.rtype = RingInfo::R_TRP1;
        ringInfo.push_back(ri);
        //Second Ring
        RingInfo ri2;
        for(unsigned a=0; a<frg_atoms.size(); a++) {
          unsigned atm = atomPos(frg_atoms[a]);
          for(unsigned aa=0; aa<5; aa++) {
            if(pdb.getAtomName(frg_atoms[a])==trp2_n[aa]) {
              ri2.atom[aa] = atm;
              break;
            }
          }
        }
        ri2.numAtoms = 5;
        total_rings_atoms += 3;
        ri2.rtype = RingInfo::R_TRP2;
        ringInfo.push_back(ri2);

      } else if((frg=="HIS")||(frg=="HIP")||(frg=="HID")||
                (frg=="HIE")||(frg=="HSD")||(frg=="HSE")||
                (frg=="HSP")) {//HIS case
        RingInfo ri;
        for(unsigned a=0; a<frg_atoms.size(); a++) {
          unsigned atm = atomPos(frg_atoms[a]);
          for(unsigned aa=0; aa<5; aa++) {
            if(pdb.getAtomName(frg_atoms[a])==his_n[aa]) {
              ri.atom[aa] = atm;
              break;
            }
          }
        }
        ri.numAtoms = 5;
        total_rings_atoms += 3;
        ri.rtype = RingInfo::R_HIS;
        ringInfo.push_back(ri);
      } else {
        plumed_merror("Unknown Ring Fragment: " + frg);
      }
    }
  }

  for(unsigned cs=0; cs<chemicalshifts.size(); cs++) {
    chemicalshifts[cs].csatoms += total_rings_atoms;
  }
}

void CS2Backbone::calculate() {
  if(pbc) {
    makeWhole();
  }
  const bool trial=isCalculationOnly();
  if(!neighborInitialized_ || isGeometryTrial() || trialGeometry_ || (box_count==0 && !isGeometryUnchanged())) {
    update_neighb();
    neighborInitialized_=true;
  }
  trialGeometry_=isGeometryTrial();
  compute_ring_parameters();

  std::vector<double> camshift_sigma2(6);
  camshift_sigma2[0] = 0.08; // HA
  camshift_sigma2[1] = 0.30; // HN
  camshift_sigma2[2] = 9.00; // NH
  camshift_sigma2[3] = 1.30; // CA
  camshift_sigma2[4] = 1.56; // CB
  camshift_sigma2[5] = 1.70; // CO

  // derivatives of each chemical shift, with the layout set in update_neighb
  std::vector<Vector>   cs_derivs(cs_offset_.back(),Vector(0,0,0));
  std::vector<Vector>   aa_derivs;
  std::vector<double>   all_shifts(chemicalshifts.size(),0);
  if(camshift||getDoScore()) {
    aa_derivs.resize(getNumberOfAtoms(),Vector(0,0,0));
  }

  const unsigned stride = serial ? 1 : comm.Get_size();
  const unsigned rank   = serial ? 0 : comm.Get_rank();

  unsigned nt=OpenMP::getNumThreads();
  if(static_cast<std::size_t>(nt)*stride*2>chemicalshifts.size()) {
    nt=1;
  }

  // a single loop over the chemical shifts of this rank
  OpenMP::parallel(nt,[&]() {
    #pragma omp for schedule(dynamic)
    for(unsigned cs=cs_begin_; cs<cs_end_; cs++) {
      const unsigned kdx=cs_offset_[cs];
      const ChemicalShift *myfrag = &chemicalshifts[cs];
      const unsigned aa_kind = myfrag->res_kind;
      const unsigned at_kind = myfrag->atm_kind;

      double shift = db.CONSTAAPREV(aa_kind,at_kind)[myfrag->res_type_prev] +
                     db.CONSTAACURR(aa_kind,at_kind)[myfrag->res_type_curr] +
                     db.CONSTAANEXT(aa_kind,at_kind)[myfrag->res_type_next];

      const unsigned ipos = myfrag->ipos;
      unsigned atom_counter = 1;

      //BACKBONE (PREV CURR NEXT)
      const double * CONST_BB2 = db.CONST_BB2(aa_kind,at_kind);
      const unsigned bbsize = 16;
      for(unsigned q=0; q<bbsize; q++) {
        const double cb2q = CONST_BB2[q];
        if(cb2q==0.) {
          continue;
        }
        const unsigned jpos = myfrag->bb[q];
        if(ipos==jpos) {
          continue;
        }
        const Vector distance = delta(getPosition(jpos),getPosition(ipos));
        const double d = distance.modulo();
        const double fact = cb2q/d;

        shift += cb2q*d;
        const Vector der = fact*distance;

        cs_derivs[kdx+0] += der;
        cs_derivs[kdx+q+atom_counter] = -der;
      }

      atom_counter += bbsize;

      //DIHEDRAL ANGLES
      const double *CO_DA = db.CO_DA(aa_kind,at_kind);
      //Phi
      {
        const Vector d0 = delta(getPosition(myfrag->bb[Nc]), getPosition(myfrag->bb[Cp]));
        const Vector d1 = delta(getPosition(myfrag->bb[CAc]), getPosition(myfrag->bb[Nc]));
        const Vector d2 = delta(getPosition(myfrag->bb[Cc]), getPosition(myfrag->bb[CAc]));
        Torsion t;
        Vector dd0, dd1, dd2;
        const double t_phi = t.compute(d0,d1,d2,dd0,dd1,dd2);
        const double *PARS_DA = db.PARS_DA(aa_kind,at_kind,0);
        const double val1 = 3.*t_phi+PARS_DA[3];
        const double val2 = t_phi+PARS_DA[4];
        shift += CO_DA[0]*(PARS_DA[0]*std::cos(val1)+PARS_DA[1]*std::cos(val2)+PARS_DA[2]);
        const double fact = -CO_DA[0]*(+3.*PARS_DA[0]*std::sin(val1)+PARS_DA[1]*std::sin(val2));

        cs_derivs[kdx+Cp+1] += fact*dd0;
        cs_derivs[kdx+Nc+1] += fact*(dd1-dd0);
        cs_derivs[kdx+CAc+1]+= fact*(dd2-dd1);
        cs_derivs[kdx+Cc+1] += -fact*dd2;
      }

      //Psi
      {
        const Vector d0 = delta(getPosition(myfrag->bb[CAc]), getPosition(myfrag->bb[Nc]));
        const Vector d1 = delta(getPosition(myfrag->bb[Cc]), getPosition(myfrag->bb[CAc]));
        const Vector d2 = delta(getPosition(myfrag->bb[Nn]), getPosition(myfrag->bb[Cc]));
        Torsion t;
        Vector dd0, dd1, dd2;
        const double t_psi = t.compute(d0,d1,d2,dd0,dd1,dd2);
        const double *PARS_DA = db.PARS_DA(aa_kind,at_kind,1);
        const double val1 = 3.*t_psi+PARS_DA[3];
        const double val2 = t_psi+PARS_DA[4];
        shift += CO_DA[1]*(PARS_DA[0]*std::cos(val1)+PARS_DA[1]*std::cos(val2)+PARS_DA[2]);
        const double fact = -CO_DA[1]*(+3.*PARS_DA[0]*std::sin(val1)+PARS_DA[1]*std::sin(val2));

        cs_derivs[kdx+Nc+1] += fact*dd0;
        cs_derivs[kdx+CAc+1] += fact*(dd1-dd0);
        cs_derivs[kdx+Cc+1] += fact*(dd2-dd1);
        cs_derivs[kdx+Nn+1] += -fact*dd2;
      }

      //Chi
      if(myfrag->has_chi1) {
        const Vector d0 = delta(getPosition(myfrag->bb[CAc]), getPosition(myfrag->bb[Nc]));
        const Vector d1 = delta(getPosition(myfrag->bb[CBc]), getPosition(myfrag->bb[CAc]));
        const Vector d2 = delta(getPosition(myfrag->bb[CGc]), getPosition(myfrag->bb[CBc]));
        Torsion t;
        Vector dd0, dd1, dd2;
        const double t_chi1 = t.compute(d0,d1,d2,dd0,dd1,dd2);
        const double *PARS_DA = db.PARS_DA(aa_kind,at_kind,2);
        const double val1 = 3.*t_chi1+PARS_DA[3];
        const double val2 = t_chi1+PARS_DA[4];
        shift += CO_DA[2]*(PARS_DA[0]*std::cos(val1)+PARS_DA[1]*std::cos(val2)+PARS_DA[2]);
        const double fact = -CO_DA[2]*(+3.*PARS_DA[0]*std::sin(val1)+PARS_DA[1]*std::sin(val2));

        cs_derivs[kdx+Nc+1] += fact*dd0;
        cs_derivs[kdx+CAc+1] += fact*(dd1-dd0);
        cs_derivs[kdx+CBc+1] += fact*(dd2-dd1);
        cs_derivs[kdx+CGc+1] += -fact*dd2;

        atom_counter += 2;
      }
      //END OF DIHE

      //SIDE CHAIN
      const double * CONST_SC2 = db.CONST_SC2(aa_kind,at_kind,myfrag->res_type_curr);
      const unsigned sidsize = myfrag->side_chain.size();
      for(unsigned q=0; q<sidsize; q++) {
        const double cs2q = CONST_SC2[q];
        if(cs2q==0.) {
          continue;
        }
        const unsigned jpos = myfrag->side_chain[q];
        if(ipos==jpos) {
          continue;
        }
        const Vector distance = delta(getPosition(jpos),getPosition(ipos));
        const double d = distance.modulo();
        const double fact = cs2q/d;

        shift += cs2q*d;
        const Vector der = fact*distance;
        cs_derivs[kdx+0] += der;
        cs_derivs[kdx+q+atom_counter] = -der;
      }

      atom_counter += sidsize;

      //EXTRA DIST
      const double * CONST_XD  = db.CONST_XD(aa_kind,at_kind);
      const unsigned xdsize=myfrag->xd1.size();
      for(unsigned q=0; q<xdsize; q++) {
        const double cxdq = CONST_XD[q];
        if(cxdq==0.) {
          continue;
        }
        if(myfrag->xd1[q]==-1||myfrag->xd2[q]==-1) {
          continue;
        }
        const Vector distance = delta(getPosition(myfrag->xd1[q]),getPosition(myfrag->xd2[q]));
        const double d = distance.modulo();
        const double fact = cxdq/d;

        shift += cxdq*d;
        const Vector der = fact*distance;
        cs_derivs[kdx+2*q+atom_counter  ] = der;
        cs_derivs[kdx+2*q+atom_counter+1] = -der;
      }

      atom_counter += 2*xdsize;

      //RINGS
      const double *rc = db.CO_RING(aa_kind,at_kind);
      const unsigned rsize = ringInfo.size();
      // cycle over the list of rings
      for(unsigned q=0; q<rsize; q++) {
        // compute angle from ring middle point to current atom position
        // get distance std::vector from query atom to ring center and normal std::vector to ring plane
        const Vector n   = ringInfo[q].normVect;
        const double nL  = ringInfo[q].lengthNV;
        const double inL2 = ringInfo[q].lengthN2;

        const Vector d = delta(ringInfo[q].position, getPosition(ipos));
        const double dL2 = d.modulo2();
        double dL  = std::sqrt(dL2);
        const double idL3 = 1./(dL2*dL);

        const double dn    = dotProduct(d,n);
        const double dn2   = dn*dn;
        const double dLnL  = dL*nL;
        const double dL_nL = dL/nL;

        const double ang2 = dn2*inL2/dL2;
        const double u    = 1.-3.*ang2;
        const double cc   = rc[ringInfo[q].rtype];

        shift += cc*u*idL3;

        const double fUU    = -6.*dn*inL2;
        const double fUQ    = fUU/dL;
        const Vector gradUQ = fUQ*(dL2*n - dn*d);
        const Vector gradVQ = (3.*dL*u)*d;

        const double fact   = cc*idL3*idL3;
        cs_derivs[kdx+0] += fact*(gradUQ - gradVQ);

        const double fU       = fUU/nL;
        double OneOverN = 1./6.;
        if(ringInfo[q].numAtoms==5) {
          OneOverN=1./3.;
        }
        const Vector factor2  = OneOverN*n;
        const Vector factor4  = (OneOverN/dL_nL)*d;

        const Vector gradV    = -OneOverN*gradVQ;

        if(ringInfo[q].numAtoms==6) {
          // update forces on ring atoms
          for(unsigned at=0; at<6; at++) {
            const Vector ab = crossProduct(d,ringInfo[q].g[at]);
            const Vector c  = crossProduct(n,ringInfo[q].g[at]);
            const Vector factor3 = 0.5*dL_nL*c;
            const Vector factor1 = 0.5*ab;
            const Vector gradU   = fU*( dLnL*(factor1 - factor2) -dn*(factor3 - factor4) );
            cs_derivs[kdx+at+atom_counter] = fact*(gradU - gradV);
          }
          atom_counter += 6;
        }  else {
          for(unsigned at=0; at<3; at++) {
            const Vector ab = crossProduct(d,ringInfo[q].g[at]);
            const Vector c  = crossProduct(n,ringInfo[q].g[at]);
            const Vector factor3 = dL_nL*c;
            const Vector factor1 = ab;
            const Vector gradU   = fU*( dLnL*(factor1 - factor2) -dn*(factor3 - factor4) );
            cs_derivs[kdx+at+atom_counter] = fact*(gradU - gradV);
          }
          atom_counter += 3;
        }
      }
      //END OF RINGS

      //NON BOND
      const double * CONST_CO_SPHERE3 = db.CO_SPHERE(aa_kind,at_kind,0);
      const double * CONST_CO_SPHERE  = db.CO_SPHERE(aa_kind,at_kind,1);
      const unsigned boxsize = myfrag->box_nb.size();
      for(unsigned q=0; q<boxsize; q++) {
        const unsigned jpos = myfrag->box_nb[q];
        const Vector distance = delta(getPosition(jpos),getPosition(ipos));
        const double d2 = distance.modulo2();

        if(d2<cutOffDist2) {
          double factor1  = std::sqrt(d2);
          double dfactor1 = 1./factor1;
          double factor3  = dfactor1*dfactor1*dfactor1;
          double dfactor3 = -3.*factor3*dfactor1*dfactor1;

          if(d2>cutOnDist2) {
            const double af = cutOffDist2 - d2;
            const double bf = cutOffDist2 - 3.*cutOnDist2 + 2.*d2;
            const double cf = invswitch*af;
            const double df = cf*af*bf;
            factor1 *= df;
            factor3 *= df;

            const double d4  = d2*d2;
            const double af1 = 15.*cutOnDist2*d2;
            const double bf1 = -14.*d4;
            const double cf1 = -3.*cutOffDist2*cutOnDist2 + cutOffDist2*d2;
            const double df1 = af1+bf1+cf1;
            dfactor1 *= cf*(cutOffDist4+df1);

            const double af3 = +2.*cutOffDist2*cutOnDist2;
            const double bf3 = d2*(cutOffDist2+cutOnDist2);
            const double cf3 = -2.*d4;
            const double df3 = (af3+bf3+cf3)*d2;
            dfactor3 *= invswitch*(cutMixed+df3);
          }

          const unsigned t = type[jpos];
          shift += factor1*CONST_CO_SPHERE[t] + factor3*CONST_CO_SPHERE3[t] ;
          const double fact = dfactor1*CONST_CO_SPHERE[t]+dfactor3*CONST_CO_SPHERE3[t];
          const Vector der  = fact*distance;

          cs_derivs[kdx+0] += der;
          cs_derivs[kdx+q+atom_counter] = -der;
        }
      }
      //END NON BOND

      atom_counter += boxsize;
      all_shifts[cs] = shift;
    }
  });

  if(!trial) {
    ++box_count;
    if(box_count == box_nupdate) {
      box_count = 0;
    }
  }

  // every rank owns a contiguous block of chemical shifts: gather the blocks
  // (the atoms of the derivatives are known on every rank)
  if(!serial && stride>1) {
    const unsigned size=comm.Get_size();
    std::vector<int> counts(size), displ(size);
    for(unsigned r=0; r<size; r++) {
      unsigned b, e;
      get_block(r,size,b,e);
      counts[r]=e-b;
      displ[r]=b;
    }
    const std::vector<double> my_shifts(all_shifts.begin()+cs_begin_, all_shifts.begin()+cs_end_);
    comm.Allgatherv(my_shifts.data(), cs_end_-cs_begin_, all_shifts.data(), counts.data(), displ.data());
    if(!camshift && !getDoScore()) {
      for(unsigned r=0; r<size; r++) {
        unsigned b, e;
        get_block(r,size,b,e);
        counts[r]=3*(cs_offset_[e]-cs_offset_[b]);
        displ[r]=3*cs_offset_[b];
      }
      const std::vector<Vector> my_derivs(cs_derivs.begin()+cs_offset_[cs_begin_], cs_derivs.begin()+cs_offset_[cs_end_]);
      comm.Allgatherv(&my_derivs[0][0], 3*(cs_offset_[cs_end_]-cs_offset_[cs_begin_]), &cs_derivs[0][0], counts.data(), displ.data());
    }
  }

  if(!camshift) {
    for(unsigned cs=0; cs<chemicalshifts.size(); cs++) {
      Value *comp = chemicalshifts[cs].comp;
      comp->set(all_shifts[cs]);
      if(getDoScore()) {
        setCalcData(cs, all_shifts[cs]);
      } else {
        Tensor csvirial;
        for(unsigned i=cs_offset_[cs]; i<cs_offset_[cs+1]; i++) {
          setAtomsDerivatives(comp,cs_atoms_[i],cs_derivs[i]);
          csvirial-=Tensor(getPosition(cs_atoms_[i]),cs_derivs[i]);
        }
        setBoxDerivatives(comp,csvirial);
      }
    }
    if(!getDoScore()) {
      return;
    }
  }

  double score = 0.;

  /* Metainference */
  if(getDoScore()) {
    score = getScore();
    for(unsigned cs=cs_begin_; cs<cs_end_; cs++) {
      const double fact = getMetaDer(cs);
      for(unsigned i=cs_offset_[cs]; i<cs_offset_[cs+1]; i++) {
        aa_derivs[cs_atoms_[i]] += cs_derivs[i]*fact;
      }
    }
  }

  /* camshift */
  if(camshift) {
    for(unsigned cs=cs_begin_; cs<cs_end_; cs++) {
      score += (all_shifts[cs] - chemicalshifts[cs].exp_cs)*(all_shifts[cs] - chemicalshifts[cs].exp_cs)/camshift_sigma2[chemicalshifts[cs].atm_kind];
      double fact = 2.0*(all_shifts[cs] - chemicalshifts[cs].exp_cs)/camshift_sigma2[chemicalshifts[cs].atm_kind];
      for(unsigned i=cs_offset_[cs]; i<cs_offset_[cs+1]; i++) {
        aa_derivs[cs_atoms_[i]] += cs_derivs[i]*fact;
      }
    }
  }

  if(!serial) {
    comm.Sum(&aa_derivs[0][0], 3*aa_derivs.size());
    if(camshift) {
      comm.Sum(&score, 1);
    }
  }

  Tensor virial;
  for(unsigned i=rank; i<getNumberOfAtoms(); i+=stride) {
    virial += Tensor(getPosition(i), aa_derivs[i]);
  }

  if(!serial) {
    comm.Sum(&virial[0][0], 9);
  }

  /* calculate final derivatives */
  Value* val;
  if(getDoScore()) {
    val=getPntrToComponent("score");
    setScore(score);
  } else {
    val=getPntrToValue();
    setValue(score);
  }

  /* at this point we cycle over all atoms */
  for(unsigned i=0; i<getNumberOfAtoms(); i++) {
    setAtomsDerivatives(val, i,  aa_derivs[i]);
  }
  setBoxDerivatives(val,-virial);
}

unsigned CS2Backbone::atomPos(const AtomNumber &a) const {
  plumed_assert(a.index()<atom_pos_.size() && atom_pos_[a.index()]>=0);
  return atom_pos_[a.index()];
}

void CS2Backbone::get_block(const unsigned r, const unsigned size, unsigned &b, unsigned &e) const {
  // contiguous blocks of chemical shifts with about the same number of derivatives
  const unsigned ncs = chemicalshifts.size();
  const unsigned long long total = cs_offset_.back();
  auto bound=[&](const unsigned k) {
    if(k==0) {
      return 0U;
    }
    if(k>=size) {
      return ncs;
    }
    const unsigned long long target = (total*k)/size;
    const unsigned pos = std::lower_bound(cs_offset_.begin(), cs_offset_.end(), target) - cs_offset_.begin();
    return std::min(pos, ncs);
  };
  b = bound(r);
  e = bound(r+1);
}

void CS2Backbone::set_layout(const unsigned cs) {
  // the atom of each derivative, in the same order used in calculate()
  const ChemicalShift & myfrag = chemicalshifts[cs];
  unsigned * atoms = &cs_atoms_[cs_offset_[cs]];
  atoms[0] = myfrag.ipos;
  // backbone distances and dihedrals (slots 1-16)
  for(unsigned q=0; q<16; q++) {
    atoms[q+1] = myfrag.bb[q];
  }
  unsigned atom_counter = 17;
  if(myfrag.has_chi1) {
    atoms[CBc+1] = myfrag.bb[CBc];
    atoms[CGc+1] = myfrag.bb[CGc];
    atom_counter += 2;
  }
  for(unsigned q=0; q<myfrag.side_chain.size(); q++) {
    atoms[q+atom_counter] = myfrag.side_chain[q];
  }
  atom_counter += myfrag.side_chain.size();
  for(unsigned q=0; q<myfrag.xd1.size(); q++) {
    if(myfrag.xd1[q]==-1||myfrag.xd2[q]==-1) {
      continue;
    }
    atoms[2*q+atom_counter]   = myfrag.xd2[q];
    atoms[2*q+atom_counter+1] = myfrag.xd1[q];
  }
  atom_counter += 2*myfrag.xd1.size();
  for(unsigned q=0; q<ringInfo.size(); q++) {
    if(ringInfo[q].numAtoms==6) {
      for(unsigned at=0; at<6; at++) {
        atoms[at+atom_counter] = ringInfo[q].atom[at];
      }
      atom_counter += 6;
    } else {
      atoms[atom_counter]   = ringInfo[q].atom[0];
      atoms[atom_counter+1] = ringInfo[q].atom[2];
      atoms[atom_counter+2] = ringInfo[q].atom[3];
      atom_counter += 3;
    }
  }
  for(unsigned q=0; q<myfrag.box_nb.size(); q++) {
    atoms[q+atom_counter] = myfrag.box_nb[q];
  }
  atom_counter += myfrag.box_nb.size();
  plumed_assert(atom_counter==myfrag.totcsatoms);
}

void CS2Backbone::update_neighb() {
  // cycle over chemical shifts
  const unsigned nt=OpenMP::getNumThreads();
  OpenMP::parallelFor(chemicalshifts.size(),nt,[&](unsigned cs) {
    const unsigned boxsize = getNumberOfAtoms();
    chemicalshifts[cs].box_nb.clear();
    chemicalshifts[cs].box_nb.reserve(150);
    const unsigned ipos = chemicalshifts[cs].ipos;
    const int res_curr = res_num[ipos];
    for(unsigned bat=0; bat<boxsize; bat++) {
      // atoms of the same and of the adjacent residues of the same chain are excluded
      if(res_chain[bat]==res_chain[ipos] && std::abs(res_curr-res_num[bat])<2) {
        continue;
      }
      const Vector distance = delta(getPosition(bat),getPosition(ipos));
      const double d2=distance.modulo2();
      if(d2<cutOffNB2) {
        chemicalshifts[cs].box_nb.push_back(bat);
      }
    }
    chemicalshifts[cs].totcsatoms = chemicalshifts[cs].csatoms + chemicalshifts[cs].box_nb.size();
  });
  // layout of the derivatives
  cs_offset_.assign(chemicalshifts.size()+1,0);
  for(unsigned cs=0; cs<chemicalshifts.size(); cs++) {
    cs_offset_[cs+1] = cs_offset_[cs] + chemicalshifts[cs].totcsatoms;
  }
  cs_atoms_.assign(cs_offset_.back(),0);
  OpenMP::parallelFor(chemicalshifts.size(),nt,[&](unsigned cs) {
    set_layout(cs);
  });
  // chemical shifts computed by this rank
  if(serial) {
    cs_begin_ = 0;
    cs_end_ = chemicalshifts.size();
  } else {
    get_block(comm.Get_rank(),comm.Get_size(),cs_begin_,cs_end_);
  }
}

void CS2Backbone::compute_ring_parameters() {
  for(unsigned i=0; i<ringInfo.size(); i++) {
    const unsigned size = ringInfo[i].numAtoms;
    if(size==6) {
      ringInfo[i].g[0] = delta(getPosition(ringInfo[i].atom[4]),getPosition(ringInfo[i].atom[2]));
      ringInfo[i].g[1] = delta(getPosition(ringInfo[i].atom[5]),getPosition(ringInfo[i].atom[3]));
      ringInfo[i].g[2] = delta(getPosition(ringInfo[i].atom[0]),getPosition(ringInfo[i].atom[4]));
      ringInfo[i].g[3] = delta(getPosition(ringInfo[i].atom[1]),getPosition(ringInfo[i].atom[5]));
      ringInfo[i].g[4] = delta(getPosition(ringInfo[i].atom[2]),getPosition(ringInfo[i].atom[0]));
      ringInfo[i].g[5] = delta(getPosition(ringInfo[i].atom[3]),getPosition(ringInfo[i].atom[1]));
      // ring center
      Vector midP = getPosition(ringInfo[i].atom[0]);
      for(unsigned j=1; j<size; j++) {
        midP += getPosition(ringInfo[i].atom[j]);
      }
      ringInfo[i].position = midP/6.;
      // compute normal std::vector to plane
      Vector n1 = crossProduct(ringInfo[i].g[2], -ringInfo[i].g[4]);
      Vector n2 = crossProduct(ringInfo[i].g[5], -ringInfo[i].g[1]);
      ringInfo[i].normVect = 0.5*(n1 + n2);
    }  else {
      ringInfo[i].g[0] = delta(getPosition(ringInfo[i].atom[3]),getPosition(ringInfo[i].atom[2]));
      ringInfo[i].g[1] = delta(getPosition(ringInfo[i].atom[0]),getPosition(ringInfo[i].atom[3]));
      ringInfo[i].g[2] = delta(getPosition(ringInfo[i].atom[2]),getPosition(ringInfo[i].atom[0]));
      // ring center
      ringInfo[i].position = (getPosition(ringInfo[i].atom[0])+getPosition(ringInfo[i].atom[2])+getPosition(ringInfo[i].atom[3]))/3.;
      // ring plane normal std::vector
      ringInfo[i].normVect = crossProduct(ringInfo[i].g[1],-ringInfo[i].g[2]);

    }
    // calculate squared length and length of normal std::vector
    ringInfo[i].lengthN2 = 1./ringInfo[i].normVect.modulo2();
    ringInfo[i].lengthNV = 1./std::sqrt(ringInfo[i].lengthN2);
  }
}

CS2Backbone::aa_t CS2Backbone::frag2enum(const std::string &aa) {
  aa_t type = ALA;
  if (aa == "ALA") {
    type = ALA;
  } else if (aa == "ARG") {
    type = ARG;
  } else if (aa == "ASN") {
    type = ASN;
  } else if (aa == "ASP") {
    type = ASP;
  } else if (aa == "ASH") {
    type = ASP;
  } else if (aa == "CYS") {
    type = CYS;
  } else if (aa == "CYM") {
    type = CYS;
  } else if (aa == "GLN") {
    type = GLN;
  } else if (aa == "GLU") {
    type = GLU;
  } else if (aa == "GLH") {
    type = GLU;
  } else if (aa == "GLY") {
    type = GLY;
  } else if (aa == "HIS") {
    type = HIS;
  } else if (aa == "HSE") {
    type = HIS;
  } else if (aa == "HIE") {
    type = HIS;
  } else if (aa == "HSP") {
    type = HIS;
  } else if (aa == "HIP") {
    type = HIS;
  } else if (aa == "HSD") {
    type = HIS;
  } else if (aa == "HID") {
    type = HIS;
  } else if (aa == "ILE") {
    type = ILE;
  } else if (aa == "LEU") {
    type = LEU;
  } else if (aa == "LYS") {
    type = LYS;
  } else if (aa == "MET") {
    type = MET;
  } else if (aa == "PHE") {
    type = PHE;
  } else if (aa == "PRO") {
    type = PRO;
  } else if (aa == "SER") {
    type = SER;
  } else if (aa == "THR") {
    type = THR;
  } else if (aa == "TRP") {
    type = TRP;
  } else if (aa == "TYR") {
    type = TYR;
  } else if (aa == "VAL") {
    type = VAL;
  } else if (aa == "UNK") {
    type = UNK;
  } else {
    plumed_merror("Error converting std::string " + aa + " into amino acid index: not a valid 3-letter code");
  }
  return type;
}

std::vector<std::string> CS2Backbone::side_chain_atoms(const std::string &s) {
  std::vector<std::string> sc;

  if(s=="ALA") {
    sc.push_back( "CB" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    return sc;
  } else if(s=="ARG") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD" );
    sc.push_back( "NE" );
    sc.push_back( "CZ" );
    sc.push_back( "NH1" );
    sc.push_back( "NH2" );
    sc.push_back( "NH3" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG2" );
    sc.push_back( "HG3" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HD3" );
    sc.push_back( "HE" );
    sc.push_back( "HH11" );
    sc.push_back( "HH12" );
    sc.push_back( "HH21" );
    sc.push_back( "HH22" );
    sc.push_back( "1HH1" );
    sc.push_back( "2HH1" );
    sc.push_back( "1HH2" );
    sc.push_back( "2HH2" );
    return sc;
  } else if(s=="ASN") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "OD1" );
    sc.push_back( "ND2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HD21" );
    sc.push_back( "HD22" );
    sc.push_back( "1HD2" );
    sc.push_back( "2HD2" );
    return sc;
  } else if(s=="ASP"||s=="ASH") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "OD1" );
    sc.push_back( "OD2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    return sc;
  } else if(s=="CYS"||s=="CYM") {
    sc.push_back( "CB" );
    sc.push_back( "SG" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG" );
    return sc;
  } else if(s=="GLN") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD" );
    sc.push_back( "OE1" );
    sc.push_back( "NE2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG2" );
    sc.push_back( "HG3" );
    sc.push_back( "HE21" );
    sc.push_back( "HE22" );
    sc.push_back( "1HE2" );
    sc.push_back( "2HE2" );
    return sc;
  } else if(s=="GLU"||s=="GLH") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD" );
    sc.push_back( "OE1" );
    sc.push_back( "OE2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG2" );
    sc.push_back( "HG3" );
    return sc;
  } else if(s=="GLY") {
    sc.push_back( "HA2" );
    return sc;
  } else if(s=="HIS"||s=="HSE"||s=="HIE"||s=="HSD"||s=="HID"||s=="HIP"||s=="HSP") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "ND1" );
    sc.push_back( "CD2" );
    sc.push_back( "CE1" );
    sc.push_back( "NE2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HE1" );
    sc.push_back( "HE2" );
    return sc;
  } else if(s=="ILE") {
    sc.push_back( "CB" );
    sc.push_back( "CG1" );
    sc.push_back( "CG2" );
    sc.push_back( "CD" );
    sc.push_back( "HB" );
    sc.push_back( "HG11" );
    sc.push_back( "HG12" );
    sc.push_back( "HG21" );
    sc.push_back( "HG22" );
    sc.push_back( "HG23" );
    sc.push_back( "1HG1" );
    sc.push_back( "2HG1" );
    sc.push_back( "1HG2" );
    sc.push_back( "2HG2" );
    sc.push_back( "3HG2" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HD3" );
    return sc;
  } else if(s=="LEU") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD1" );
    sc.push_back( "CD2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG" );
    sc.push_back( "HD11" );
    sc.push_back( "HD12" );
    sc.push_back( "HD13" );
    sc.push_back( "HD21" );
    sc.push_back( "HD22" );
    sc.push_back( "HD23" );
    sc.push_back( "1HD1" );
    sc.push_back( "2HD1" );
    sc.push_back( "3HD1" );
    sc.push_back( "1HD2" );
    sc.push_back( "2HD2" );
    sc.push_back( "3HD2" );
    return sc;
  } else if(s=="LYS") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD" );
    sc.push_back( "CE" );
    sc.push_back( "NZ" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG2" );
    sc.push_back( "HG3" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HD3" );
    sc.push_back( "HE1" );
    sc.push_back( "HE2" );
    sc.push_back( "HE3" );
    sc.push_back( "HZ1" );
    sc.push_back( "HZ2" );
    sc.push_back( "HZ3" );
    return sc;
  } else if(s=="MET") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "SD" );
    sc.push_back( "CE" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG2" );
    sc.push_back( "HG3" );
    sc.push_back( "HE1" );
    sc.push_back( "HE2" );
    sc.push_back( "HE3" );
    return sc;
  } else if(s=="PHE") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD1" );
    sc.push_back( "CD2" );
    sc.push_back( "CE1" );
    sc.push_back( "CE2" );
    sc.push_back( "CZ" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HD3" );
    sc.push_back( "HE1" );
    sc.push_back( "HE2" );
    sc.push_back( "HE3" );
    sc.push_back( "HZ" );
    return sc;
  } else if(s=="PRO") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG2" );
    sc.push_back( "HG3" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HD3" );
    return sc;
  } else if(s=="SER") {
    sc.push_back( "CB" );
    sc.push_back( "OG" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HG1" );
    sc.push_back( "HG" );
    return sc;
  } else if(s=="THR") {
    sc.push_back( "CB" );
    sc.push_back( "OG1" );
    sc.push_back( "CG2" );
    sc.push_back( "HB" );
    sc.push_back( "HG1" );
    sc.push_back( "HG21" );
    sc.push_back( "HG22" );
    sc.push_back( "HG23" );
    sc.push_back( "1HG2" );
    sc.push_back( "2HG2" );
    sc.push_back( "3HG2" );
    return sc;
  } else if(s=="TRP") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD1" );
    sc.push_back( "CD2" );
    sc.push_back( "NE1" );
    sc.push_back( "CE2" );
    sc.push_back( "CE3" );
    sc.push_back( "CZ2" );
    sc.push_back( "CZ3" );
    sc.push_back( "CH2" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HD1" );
    sc.push_back( "HE1" );
    sc.push_back( "HE3" );
    sc.push_back( "HZ2" );
    sc.push_back( "HZ3" );
    sc.push_back( "HH2" );
    return sc;
  } else if(s=="TYR") {
    sc.push_back( "CB" );
    sc.push_back( "CG" );
    sc.push_back( "CD1" );
    sc.push_back( "CD2" );
    sc.push_back( "CE1" );
    sc.push_back( "CE2" );
    sc.push_back( "CZ" );
    sc.push_back( "OH" );
    sc.push_back( "HB1" );
    sc.push_back( "HB2" );
    sc.push_back( "HB3" );
    sc.push_back( "HD1" );
    sc.push_back( "HD2" );
    sc.push_back( "HD3" );
    sc.push_back( "HE1" );
    sc.push_back( "HE2" );
    sc.push_back( "HE3" );
    sc.push_back( "HH" );
    return sc;
  } else if(s=="VAL") {
    sc.push_back( "CB" );
    sc.push_back( "CG1" );
    sc.push_back( "CG2" );
    sc.push_back( "HB" );
    sc.push_back( "HG11" );
    sc.push_back( "HG12" );
    sc.push_back( "HG13" );
    sc.push_back( "HG21" );
    sc.push_back( "HG22" );
    sc.push_back( "HG23" );
    sc.push_back( "1HG1" );
    sc.push_back( "2HG1" );
    sc.push_back( "3HG1" );
    sc.push_back( "1HG2" );
    sc.push_back( "2HG2" );
    sc.push_back( "3HG2" );
    return sc;
  } else {
    plumed_merror("Sidechain atoms unknown: " + s);
  }
}

bool CS2Backbone::isSP2(const std::string & resType, const std::string & atomName) {
  bool sp2 = false;
  if (atomName == "C") {
    return true;
  }
  if (atomName == "O") {
    return true;
  }

  if(resType == "TRP") {
    if      (atomName == "CG") {
      sp2 = true;
    } else if (atomName == "CD1") {
      sp2 = true;
    } else if (atomName == "CD2") {
      sp2 = true;
    } else if (atomName == "CE2") {
      sp2 = true;
    } else if (atomName == "CE3") {
      sp2 = true;
    } else if (atomName == "CZ2") {
      sp2 = true;
    } else if (atomName == "CZ3") {
      sp2 = true;
    } else if (atomName == "CH2") {
      sp2 = true;
    }
  } else if (resType == "ASP") {
    if      (atomName == "CG") {
      sp2 = true;
    } else if (atomName == "OD1") {
      sp2 = true;
    } else if (atomName == "OD2") {
      sp2 = true;
    }
  } else if (resType == "GLU") {
    if      (atomName == "CD") {
      sp2 = true;
    } else if (atomName == "OE1") {
      sp2 = true;
    } else if (atomName == "OE2") {
      sp2 = true;
    }
  } else if (resType == "ARG") {
    if (atomName == "CZ") {
      sp2 = true;
    }
  } else if (resType == "HIS") {
    if      (atomName == "CG") {
      sp2 = true;
    } else if (atomName == "ND1") {
      sp2 = true;
    } else if (atomName == "CD2") {
      sp2 = true;
    } else if (atomName == "CE1") {
      sp2 = true;
    } else if (atomName == "NE2") {
      sp2 = true;
    }
  } else if (resType == "PHE") {
    if      (atomName == "CG") {
      sp2 = true;
    } else if (atomName == "CD1") {
      sp2 = true;
    } else if (atomName == "CD2") {
      sp2 = true;
    } else if (atomName == "CE1") {
      sp2 = true;
    } else if (atomName == "CE2") {
      sp2 = true;
    } else if (atomName == "CZ") {
      sp2 = true;
    }
  } else if (resType == "TYR") {
    if      (atomName == "CG") {
      sp2 = true;
    } else if (atomName == "CD1") {
      sp2 = true;
    } else if (atomName == "CD2") {
      sp2 = true;
    } else if (atomName == "CE1") {
      sp2 = true;
    } else if (atomName == "CE2") {
      sp2 = true;
    } else if (atomName == "CZ") {
      sp2 = true;
    }
  } else if (resType == "ASN") {
    if      (atomName == "CG") {
      sp2 = true;
    } else if (atomName == "OD1") {
      sp2 = true;
    }
  } else if (resType == "GLN") {
    if      (atomName == "CD") {
      sp2 = true;
    } else if (atomName == "OE1") {
      sp2 = true;
    }
  }

  return sp2;
}

bool CS2Backbone::is_chi1_cx(const std::string & frg, const std::string & atm) {
  if(atm=="CG") {
    return true;
  }
  if((frg == "CYS")&&(atm =="SG")) {
    return true;
  }
  if(((frg == "ILE")||(frg == "VAL"))&&(atm == "CG1")) {
    return true;
  }
  if((frg == "SER")&&(atm == "OG")) {
    return true;
  }
  if((frg == "THR")&&(atm == "OG1")) {
    return true;
  }

  return false;
}

void CS2Backbone::xdist_name_map(std::string & name) {
  if((name == "OT1")||(name == "OC1")) {
    name = "O";
  } else if ((name == "HN") || (name == "HT1") || (name == "H1")) {
    name = "H";
  } else if ((name == "CG1")|| (name == "OG")||
             (name == "SG") || (name == "OG1")) {
    name = "CG";
  } else if ((name == "HA1")|| (name == "HA3")) {
    name = "HA";
  }
}

}
}
