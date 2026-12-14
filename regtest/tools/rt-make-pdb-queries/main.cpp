// PDB queries: chains, residues with insertion codes, the errors for atoms and
// residues that are not in the file, and the residue names known for each molecule type.
#include "plumed/tools/PDB.h"
#include "plumed/tools/Exception.h"
#include <fstream>
#include <functional>
#include <string>
#include <vector>

using namespace PLMD;

static std::ofstream ofs;

static void check(bool ok,const std::string& what) {
  ofs<<(ok?"OK   ":"FAIL ")<<what<<std::endl;
}

static void expectError(const std::string& what,const std::string& key,const std::function<void()>& f) {
  try {
    f();
  } catch(const Exception& e) {
    const std::string msg=e.what();
    check(msg.find(key)!=std::string::npos,what+" -> \""+key+"\"");
    return;
  }
  check(false,what+" (no error)");
}

int main() {
  ofs.open("logfile");
  PDB pdb;
  check(pdb.read("test.pdb",false,0.1),"read");
  check(pdb.size()==10,"size");

  std::vector<std::string> chains;
  pdb.getChainNames(chains);
  // chain A appears again after chain B
  check(chains==std::vector<std::string>({"A","B","A"}),"getChainNames lists the chains in order");
  int rs=-1,re=-1;
  std::string err;
  pdb.getResidueRange("B",rs,re,err);
  check(rs==5 && re==6 && err.empty(),"getResidueRange of chain B");
  pdb.getResidueRange("A",rs,re,err);
  check(err=="found second start of chain named A","getResidueRange of a chain that starts twice: "+err);
  check(pdb.getResiduesInChain("A")==std::vector<int>({1,2,7}),"getResiduesInChain (2 and 2A are the same number)");
  const auto ids=pdb.getResidueIdsInChain("A");
  check(ids.size()==4 && ids[2].first==2 && ids[2].second=="A","getResidueIdsInChain keeps the insertion code");

  // residues with an insertion code
  check(pdb.getResidueName(2,"A","")=="GLY" && pdb.getResidueName(2,"A","A")=="SER","getResidueName with insertion code");
  check(pdb.getResidueName(2,"A")=="GLY","getResidueName without insertion code gives the first residue");
  check(pdb.getNamedAtomFromResidueAndChain("CA",2,"A","A").serial()==6,"getNamedAtomFromResidueAndChain with insertion code");
  check(pdb.getNamedAtomFromResidueAndChain("CA",2,"*","*").serial()==4,"getNamedAtomFromResidueAndChain with any chain");
  check(pdb.getAtomsInResidue(2,"A","A").size()==2 && pdb.getAtomsInResidue(2,"A").size()==4,"getAtomsInResidue");
  const AtomNumber a6=AtomNumber::serial(6);
  check(pdb.getInsertionCode(a6)=="A" && pdb.getElement(a6)=="C" && pdb.getChainID(a6)=="A","insertion code, element and chain of an atom");
  check(pdb.getAtomName(a6)=="CA" && pdb.getResidueNumber(a6)==2 && pdb.getResidueName(a6)=="SER","name and residue of an atom");
  check(pdb.checkForAtom(a6) && !pdb.checkForAtom(AtomNumber::serial(11)),"checkForAtom");

  // errors
  expectError("getResidueName of a missing residue with insertion code","residue 2B not found in chain A",[&]() {
    pdb.getResidueName(2,"A","B");
  });
  expectError("getResidueName of a missing residue","residue 9 not found in chain B",[&]() {
    pdb.getResidueName(9,"B");
  });
  expectError("getNamedAtomFromResidueAndChain, missing atom","residue 2A from chain A does not contain an atom named CB",[&]() {
    pdb.getNamedAtomFromResidueAndChain("CB",2,"A","A");
  });
  expectError("getAtomsInResidue, missing residue","Cannot find residue 3B from chain A",[&]() {
    pdb.getAtomsInResidue(3,"A","B");
  });
  const AtomNumber a11=AtomNumber::serial(11);
  expectError("getAtomName of a missing atom","Name of atom 11 not found",[&]() {
    pdb.getAtomName(a11);
  });
  expectError("getResidueNumber of a missing atom","Residue for atom 11 not found",[&]() {
    pdb.getResidueNumber(a11);
  });
  expectError("getResidueName of a missing atom","Residue for atom 11 not found",[&]() {
    pdb.getResidueName(a11);
  });
  expectError("getInsertionCode of a missing atom","Insertion code for atom 11 not found",[&]() {
    pdb.getInsertionCode(a11);
  });
  expectError("getElement of a missing atom","Element for atom 11 not found",[&]() {
    pdb.getElement(a11);
  });
  expectError("getChainID of a missing atom","Chain for atom 11 not found",[&]() {
    pdb.getChainID(a11);
  });
  expectError("getPosition of a missing atom","atom not available",[&]() {
    pdb.getPosition(a11);
  });

  // setPositions
  std::vector<Vector> pos(10,Vector(1,2,3));
  pdb.setPositions(pos);
  check(modulo(pdb.getPosition(a6)-Vector(1,2,3))==0.0,"setPositions");
  expectError("setPositions with the wrong number of atoms","v.size()==positions.size()",[&]() {
    pdb.setPositions(std::vector<Vector>(3));
  });

  // residue names recognized for each molecule type
  const std::vector<std::string> names= {"A","A3","A5","ACE","ALA","AN","ARG","ASH","ASN","ASP","C","C3","C5","CA","CL","CN","CS","CYS","CYX",
                                         "DA","DA3","DA5","DAN","DC","DC3","DC5","DCN","DG","DG3","DG5","DGN","DT","DT3","DT5","DTN","G","G3","G5",
                                         "GLH","GLN","GLU","GLY","GN","HID","HIE","HIP","HIS","HSD","HSE","HSP","IB+","ILE","K","LEU","LI","LYS",
                                         "MET","MG","NA","NH2","NLE","NME","PHE","PRO","RA","RA3","RA5","RAN","RB","RC","RC3","RC5","RCN","RG","RG3",
                                         "RG5","RGN","RU","RU3","RU5","RUN","SER","SFO","SOL","T","T3","T5","THR","TN","TRP","TYR","U","U3","U5","UN",
                                         "VAL","WAT","ZN","XXX"
                                        };
  for(const std::string type: {
        "protein","dna","rna","water","ion","lipid"
      }) {
    ofs<<type<<":";
    for(const auto& n: names) {
      if(pdb.allowedResidue(type,n)) {
        ofs<<" "<<n;
      }
    }
    ofs<<std::endl;
  }
  return 0;
}
