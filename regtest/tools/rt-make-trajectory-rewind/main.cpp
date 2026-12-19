// TrajectoryParser: the names of the formats, the errors of init(), the readers from an open FILE*
// (the driver with "-" as trajectory file), and rewind(), used by the benchmark to loop over a
// trajectory (fileTraj): after a rewind the frames are read again from the first one.
#include "plumed/tools/TrajectoryParser.h"
#include "plumed/tools/AtomDistributionFiles.h"
#include "plumed/tools/Exception.h"
#include "plumed/tools/Random.h"
#include "plumed/tools/Vector.h"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

using namespace PLMD;

static std::ofstream ofs;

static void check(bool ok,const std::string& what) {
  ofs<<(ok?"OK   ":"FAIL ")<<what<<std::endl;
}

static void checkMessage(const std::string& what,const std::optional<std::string>& msg,const std::string& key) {
  if(!msg) {
    check(false,what+" (no error)");
    return;
  }
  check(msg->find(key)!=std::string::npos,what+" -> \""+key+"\""+(msg->find(key)!=std::string::npos ? "" : " (got \""+*msg+"\")"));
}

struct Frame {
  std::vector<double> pos;
  std::vector<double> box;
  bool operator==(const Frame& o) const {
    return pos==o.pos && box==o.box;
  }
};

// reads at most maxframes frames (all of them with maxframes<0); stops at the first error
static std::vector<Frame> readFrames(TrajectoryParser& p,int maxframes,std::optional<std::string>& last) {
  std::vector<Frame> frames;
  while(maxframes<0 || int(frames.size())<maxframes) {
    TrajectoryFrame<double> f;
    last=p.readHeader(f);
    if(last) {
      break;
    }
    Frame fr;
    fr.pos.assign(3*p.nOfAtoms(),0.0);
    fr.box.assign(9,0.0);
    std::vector<double> masses(p.nOfAtoms()),charges(p.nOfAtoms());
    f.positions=fr.pos.data();
    f.box=fr.box.data();
    f.masses=masses.data();
    f.charges=charges.data();
    last=p.readAtoms(f);
    if(last) {
      break;
    }
    frames.push_back(fr);
  }
  return frames;
}

static void testNames() {
  for(const auto & f : TrajectoryParser::trajectoryOptions()) {
    check(TrajectoryParser::toString(TrajectoryParser::FMTfromString(f))==f,"format name "+f);
  }
  check(TrajectoryParser::toString(TrajectoryParser::FMTfromString("crd"))=="error","format name crd -> error");
}

static void testInitErrors() {
  {
    TrajectoryParser p;
    checkMessage("unknown format",p.init("crd","trajectory.xyz"),"wrong input format");
  }
  {
    TrajectoryParser p;
    checkMessage("--traj-format without --itraj",p.init("xyz","trajectory.xyz","XYZ"),"can only be given with --itraj");
  }
  if(!TrajectoryParser::hasChemfiles()) {
    TrajectoryParser p;
    checkMessage("--itraj without chemfiles",p.init("traj","trajectory.xyz"),"compiled without chemfiles");
  } else {
    // the same line in the output with and without chemfiles
    check(true,"--itraj without chemfiles -> \"compiled without chemfiles\"");
  }
  for(const std::string fmt : {"xyz","gro","dlp4","pdb","dcd","xtc","trr"}) {
    TrajectoryParser p;
    checkMessage("missing file, "+fmt,p.init(fmt,"missing."+fmt),"Error opening trajectory file missing."+fmt);
  }
  // from an open file (standard input for the driver)
  std::unique_ptr<FILE,int(*)(FILE*)> in(std::fopen("trajectory.xyz","r"),std::fclose);
  {
    TrajectoryParser p;
    checkMessage("FILE*: unknown format",p.init("crd",in.get()),"wrong input format");
  }
  {
    TrajectoryParser p;
    checkMessage("FILE*: chemfiles",p.init("traj",in.get()),"cannot be read from standard input");
  }
  for(const std::string fmt : {"dcd","xtc","trr"}) {
    TrajectoryParser p;
    checkMessage("FILE*: "+fmt,p.init(fmt,in.get()),"cannot be read from standard input");
  }
}

// the frames read from an open FILE* are the frames read from the file name
static void testFromFILE(const std::string& fmt,const std::string& file) {
  TrajectoryParser byName;
  check(!byName.init(fmt,file),fmt+": init from the file name");
  std::optional<std::string> last;
  const auto ref=readFrames(byName,-1,last);
  std::unique_ptr<FILE,int(*)(FILE*)> in(std::fopen(file.c_str(),"r"),std::fclose);
  TrajectoryParser byFILE;
  check(!byFILE.init(fmt,in.get()),fmt+": init from FILE*");
  const auto frames=readFrames(byFILE,-1,last);
  check(!ref.empty() && frames==ref,fmt+": same frames from FILE* ("+std::to_string(frames.size())+" frames)");
}

// read two frames, rewind, then the whole file: it starts again from the first frame
static void testRewind(const std::string& fmt,const std::string& file) {
  TrajectoryParser p;
  check(!p.init(fmt,file),fmt+" "+file+": init");
  std::optional<std::string> last;
  const auto first=readFrames(p,2,last);
  check(!p.rewind(),fmt+" "+file+": rewind");
  const auto all=readFrames(p,-1,last);
  check(last && *last=="EOF",fmt+" "+file+": EOF after the last frame");
  bool same=!first.empty() && all.size()>=first.size();
  for(unsigned i=0; same && i<first.size(); i++) {
    same=(all[i]==first[i]);
  }
  check(same,fmt+" "+file+": same frames after the rewind ("+std::to_string(all.size())+" frames)");
  // a rewind at the end of the file
  check(!p.rewind(),fmt+" "+file+": rewind at the end of the file");
  const auto again=readFrames(p,-1,last);
  check(again==all,fmt+" "+file+": same frames after the second rewind");
}

// fileTraj (the atom distribution of the benchmark from a trajectory) rewinds the file at its end
static void testFileTraj(const std::string& fmt,const std::string& file) {
  TrajectoryParser p;
  p.init(fmt,file);
  std::optional<std::string> last;
  const auto frames=readFrames(p,-1,last);
  const unsigned n=frames.size();
  fileTraj traj(fmt,file);
  unsigned natoms=0;
  check(traj.overrideNat(natoms) && 3*natoms==frames[0].pos.size(),fmt+": fileTraj number of atoms");
  std::vector<Vector> pos(natoms);
  std::vector<double> box(9);
  Random rng;
  bool same=true;
  for(unsigned step=0; step<2*n+1; step++) {
    traj.frame(make_view(pos),View<double,9>(box.data()),step,rng);
    const Frame& f=frames[step%n];
    for(unsigned i=0; i<natoms; i++)
      for(unsigned k=0; k<3; k++) {
        same=same && pos[i][k]==f.pos[3*i+k];
      }
    same=same && box==f.box;
  }
  check(same,fmt+": fileTraj loops over the "+std::to_string(n)+" frames");
}

static void testNoRewind(const std::string& fmt,const std::string& file) {
  TrajectoryParser p;
  p.init(fmt,file);
  checkMessage(fmt+": rewind",p.rewind(),"rewind not (yet) implemented");
  // fileTraj stops at the end of the file
  try {
    fileTraj traj(fmt,file);
    unsigned natoms=0;
    traj.overrideNat(natoms);
    std::vector<Vector> pos(natoms);
    std::vector<double> box(9);
    Random rng;
    for(unsigned step=0; step<1000; step++) {
      traj.frame(make_view(pos),View<double,9>(box.data()),step,rng);
    }
    check(false,fmt+": fileTraj at the end of the file (no error)");
  } catch(const Exception& e) {
    check(std::string(e.what()).find("rewind not (yet) implemented")!=std::string::npos,fmt+": fileTraj at the end of the file -> error");
  }
}

int main() {
  ofs.open("logfile");
  // a pdb file with two frames
  {
    std::ofstream pdb("two.pdb");
    pdb<<"CRYST1   20.000   21.000   22.000  90.00  90.00  90.00 P 1           1\n";
    pdb<<"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n";
    pdb<<"ATOM      2  CB  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n";
    pdb<<"END\n";
    pdb<<"ATOM      1  CA  ALA A   1       1.500   2.500   3.500  1.00  0.00           C\n";
    pdb<<"ATOM      2  CB  ALA A   1       4.500   5.500   6.500  1.00  0.00           C\n";
    pdb<<"END\n";
  }
  testNames();
  testInitErrors();
  testFromFILE("xyz","trajectory.xyz");
  testFromFILE("gro","traj_10dec.gro");
  testFromFILE("dlp4","HISTORY");
  testFromFILE("pdb","two.pdb");
  testRewind("xyz","trajectory.xyz");
  testRewind("gro","traj_10dec.gro");
  testRewind("dlp4","HISTORY");
  testRewind("pdb","two.pdb");
  testRewind("pdb","test0.pdb");
  testRewind("dcd","traj.dcd");
  testRewind("dcd","fixed_le.dcd");
  testFileTraj("xyz","trajectory.xyz");
  testFileTraj("dlp4","HISTORY");
  testFileTraj("pdb","two.pdb");
  testFileTraj("dcd","fixed_le.dcd");
  testNoRewind("xtc","traj.xtc");
  testNoRewind("trr","test_traj.trr");
  return 0;
}
