/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2017-2026 The plumed team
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

#include "SAXS.h"
#include "tools/Tools.h"

#include <algorithm>
#include <cctype>
#include <cmath>

namespace PLMD {
namespace isdb {

void SAXS::getOnebeadparam(std::vector<std::vector<long double> > &parameter_vac, std::vector<std::vector<long double> > &parameter_mix, std::vector<std::vector<long double> > &parameter_solv) {
  // Populate one-bead SAXS parameter tables for all supported residue types.
  //
  // Output layout:
  //   - parameter_vac : coefficients for vacuum form-factor representation
  //   - parameter_mix : coefficients for mixed/combined representation
  //   - parameter_solv: coefficients for solvent-related contribution
  //
  // For each residue index (e.g. TRP, TYR, ...), we append a fixed-length,
  // order-dependent set of coefficients. The numeric constants are calibrated
  // reference values and must remain in this exact order to preserve model
  // compatibility and reproducibility.
  //
  // Maintenance note:
  //   This function is intentionally data-heavy. When updating values, keep
  //   per-residue grouping intact and preserve coefficient ordering.

  // Solvent-parameter coefficients (7-term series) by residue.
  parameter_solv[TRP].push_back(60737.60249988003);
  parameter_solv[TRP].push_back(-77.75716755173752);
  parameter_solv[TRP].push_back(-205962.98557711052);
  parameter_solv[TRP].push_back(-62013.46984155453);
  parameter_solv[TRP].push_back(680710.7592231638);
  parameter_solv[TRP].push_back(-681336.8777362367);
  parameter_solv[TRP].push_back(211473.65530642506);

  parameter_solv[TYR].push_back(46250.80359987982);
  parameter_solv[TYR].push_back(-45.8287864681578);
  parameter_solv[TYR].push_back(-143872.91752817619);
  parameter_solv[TYR].push_back(-39049.68736409533);
  parameter_solv[TYR].push_back(441321.71874090104);
  parameter_solv[TYR].push_back(-434478.0972346327);
  parameter_solv[TYR].push_back(133179.3694641212);

  parameter_solv[PHE].push_back(42407.164900118914);
  parameter_solv[PHE].push_back(-159.1980754191431);
  parameter_solv[PHE].push_back(-123847.86192757386);
  parameter_solv[PHE].push_back(-41797.69041575073);
  parameter_solv[PHE].push_back(380283.7035277073);
  parameter_solv[PHE].push_back(-361432.67247521743);
  parameter_solv[PHE].push_back(107750.64978068044);

  parameter_solv[HIP].push_back(24473.47360011923);
  parameter_solv[HIP].push_back(-111.64156672747428);
  parameter_solv[HIP].push_back(-65826.16993707925);
  parameter_solv[HIP].push_back(-23305.91329798928);
  parameter_solv[HIP].push_back(194795.11911635034);
  parameter_solv[HIP].push_back(-180454.49458095312);
  parameter_solv[HIP].push_back(52699.374196745615);

  parameter_solv[ARG].push_back(34106.70239988039);
  parameter_solv[ARG].push_back(152.7472727640246);
  parameter_solv[ARG].push_back(-117086.49392248681);
  parameter_solv[ARG].push_back(-19664.229479267167);
  parameter_solv[ARG].push_back(364454.0909203641);
  parameter_solv[ARG].push_back(-382075.8018312776);
  parameter_solv[ARG].push_back(122775.75036605193);

  parameter_solv[LYS].push_back(32292.090000118922);
  parameter_solv[LYS].push_back(-111.97371180593888);
  parameter_solv[LYS].push_back(-91953.10997619898);
  parameter_solv[LYS].push_back(-30690.807047993283);
  parameter_solv[LYS].push_back(282092.40760143084);
  parameter_solv[LYS].push_back(-269503.2592457489);
  parameter_solv[LYS].push_back(80777.81552915688);

  parameter_solv[CYS].push_back(11352.902500119093);
  parameter_solv[CYS].push_back(-45.5226331859686);
  parameter_solv[CYS].push_back(-20925.085562607524);
  parameter_solv[CYS].push_back(-5662.685408989286);
  parameter_solv[CYS].push_back(38559.10376731146);
  parameter_solv[CYS].push_back(-27885.23426006181);
  parameter_solv[CYS].push_back(6280.15058191397);

  parameter_solv[CYX].push_back(10281.960000119348);
  parameter_solv[CYX].push_back(-42.315998754511);
  parameter_solv[CYX].push_back(-19328.174487327480);
  parameter_solv[CYX].push_back(-5523.191775626829);
  parameter_solv[CYX].push_back(38185.463172673335);
  parameter_solv[CYX].push_back(-28940.174693042034);
  parameter_solv[CYX].push_back(6925.390014187676);

  parameter_solv[ASP].push_back(13511.73760011933);
  parameter_solv[ASP].push_back(-59.929111107656595);
  parameter_solv[ASP].push_back(-25849.869639655575);
  parameter_solv[ASP].push_back(-7541.669448872824);
  parameter_solv[ASP].push_back(50760.92045144903);
  parameter_solv[ASP].push_back(-37677.87583269734);
  parameter_solv[ASP].push_back(8745.7056219399);

  parameter_solv[GLU].push_back(20443.280400119456);
  parameter_solv[GLU].push_back(-113.77561814283207);
  parameter_solv[GLU].push_back(-45587.79314626863);
  parameter_solv[GLU].push_back(-16187.556837331254);
  parameter_solv[GLU].push_back(112609.65830609271);
  parameter_solv[GLU].push_back(-93362.05323205091);
  parameter_solv[GLU].push_back(24519.557866124724);

  parameter_solv[ILE].push_back(27858.948100119596);
  parameter_solv[ILE].push_back(-159.27355145839834);
  parameter_solv[ILE].push_back(-61571.43463039565);
  parameter_solv[ILE].push_back(-21324.879474559468);
  parameter_solv[ILE].push_back(144070.7572894681);
  parameter_solv[ILE].push_back(-115021.81959095894);
  parameter_solv[ILE].push_back(28939.085108838968);

  parameter_solv[LEU].push_back(27858.948100119596);
  parameter_solv[LEU].push_back(-165.61892007509647);
  parameter_solv[LEU].push_back(-62564.568746500125);
  parameter_solv[LEU].push_back(-22465.332149768525);
  parameter_solv[LEU].push_back(151616.79489291538);
  parameter_solv[LEU].push_back(-122905.6119395393);
  parameter_solv[LEU].push_back(31436.664377885514);

  parameter_solv[MET].push_back(25609.60090011981);
  parameter_solv[MET].push_back(-135.38857843066708);
  parameter_solv[MET].push_back(-67771.01108177133);
  parameter_solv[MET].push_back(-25228.934337676077);
  parameter_solv[MET].push_back(199649.95030712147);
  parameter_solv[MET].push_back(-182251.94895101967);
  parameter_solv[MET].push_back(52502.88444247481);

  parameter_solv[ASN].push_back(14376.010000119095);
  parameter_solv[ASN].push_back(-67.65579048748472);
  parameter_solv[ASN].push_back(-28302.87809850141);
  parameter_solv[ASN].push_back(-8577.439830985548);
  parameter_solv[ASN].push_back(57532.879075695324);
  parameter_solv[ASN].push_back(-43261.79286366774);
  parameter_solv[ASN].push_back(10186.448634149085);

  parameter_solv[PRO].push_back(16866.21690011944);
  parameter_solv[PRO].push_back(-70.84327801054884);
  parameter_solv[PRO].push_back(-31465.84064925844);
  parameter_solv[PRO].push_back(-8653.3693368317);
  parameter_solv[PRO].push_back(58032.28250733714);
  parameter_solv[PRO].push_back(-41521.01146771431);
  parameter_solv[PRO].push_back(9184.530596102064);

  parameter_solv[GLN].push_back(21503.289600119);
  parameter_solv[GLN].push_back(-121.30164008960246);
  parameter_solv[GLN].push_back(-50468.580981118175);
  parameter_solv[GLN].push_back(-18462.49098408308);
  parameter_solv[GLN].push_back(132718.44904081387);
  parameter_solv[GLN].push_back(-113787.22666510186);
  parameter_solv[GLN].push_back(30920.348610969988);

  parameter_solv[SER].push_back(9181.472400119354);
  parameter_solv[SER].push_back(-28.77519915767741);
  parameter_solv[SER].push_back(-15205.543144104717);
  parameter_solv[SER].push_back(-3377.782176346411);
  parameter_solv[SER].push_back(23345.555771001076);
  parameter_solv[SER].push_back(-15312.694356014094);
  parameter_solv[SER].push_back(3013.8428466148);

  parameter_solv[THR].push_back(15020.953600119403);
  parameter_solv[THR].push_back(-61.91004832631006);
  parameter_solv[THR].push_back(-27814.537889259853);
  parameter_solv[THR].push_back(-7532.227289701552);
  parameter_solv[THR].push_back(50586.30566118166);
  parameter_solv[THR].push_back(-35943.866131120165);
  parameter_solv[THR].push_back(7880.093558764326);

  parameter_solv[VAL].push_back(19647.628900119355);
  parameter_solv[VAL].push_back(-89.04983250107853);
  parameter_solv[VAL].push_back(-38050.09958470928);
  parameter_solv[VAL].push_back(-10921.427112288537);
  parameter_solv[VAL].push_back(72774.32322962297);
  parameter_solv[VAL].push_back(-52689.060152305225);
  parameter_solv[VAL].push_back(11806.492503632868);

  parameter_solv[ALA].push_back(7515.156100119276);
  parameter_solv[ALA].push_back(-20.226381685697746);
  parameter_solv[ALA].push_back(-11761.841094237716);
  parameter_solv[ALA].push_back(-2341.4929468980367);
  parameter_solv[ALA].push_back(16545.385777961936);
  parameter_solv[ALA].push_back(-10397.175253025776);
  parameter_solv[ALA].push_back(1921.5264606725107);

  parameter_solv[GLY].push_back(3594.002500119159);
  parameter_solv[GLY].push_back(-6.910836154887606);
  parameter_solv[GLY].push_back(-4937.354220666574);
  parameter_solv[GLY].push_back(-785.4549468992149);
  parameter_solv[GLY].push_back(5852.854429532936);
  parameter_solv[GLY].push_back(-3391.2927115487832);
  parameter_solv[GLY].push_back(552.3280571490722);

  parameter_solv[HIS].push_back(22888.664100119073);
  parameter_solv[HIS].push_back(-133.86265270962434);
  parameter_solv[HIS].push_back(-57533.51591635819);
  parameter_solv[HIS].push_back(-21767.293192014684);
  parameter_solv[HIS].push_back(161255.14120001195);
  parameter_solv[HIS].push_back(-142176.64081149307);
  parameter_solv[HIS].push_back(39642.61185646193);

  parameter_mix[TRP].push_back(48294.0117571196);
  parameter_mix[TRP].push_back(-205.45879626487798);
  parameter_mix[TRP].push_back(-148816.1858118254);
  parameter_mix[TRP].push_back(-54968.030079609875);
  parameter_mix[TRP].push_back(491793.79967057955);
  parameter_mix[TRP].push_back(-476312.9117969879);
  parameter_mix[TRP].push_back(144159.96165644142);

  parameter_mix[TYR].push_back(36984.20240312081);
  parameter_mix[TYR].push_back(-83.86380083812203);
  parameter_mix[TYR].push_back(-108820.52211887162);
  parameter_mix[TYR].push_back(-33934.69818901515);
  parameter_mix[TYR].push_back(341504.736372253);
  parameter_mix[TYR].push_back(-334008.1748614056);
  parameter_mix[TYR].push_back(102033.08077851454);

  parameter_mix[PHE].push_back(32119.469231338233);
  parameter_mix[PHE].push_back(-172.96940450568917);
  parameter_mix[PHE].push_back(-85831.4326887122);
  parameter_mix[PHE].push_back(-33193.32405438845);
  parameter_mix[PHE].push_back(262940.64471909316);
  parameter_mix[PHE].push_back(-243540.06898907054);
  parameter_mix[PHE].push_back(71084.54387480798);

  parameter_mix[HIP].push_back(22833.36414923898);
  parameter_mix[HIP].push_back(-134.0493955562186);
  parameter_mix[HIP].push_back(-55325.55607328898);
  parameter_mix[HIP].push_back(-21898.314938881984);
  parameter_mix[HIP].push_back(159995.6912885654);
  parameter_mix[HIP].push_back(-142968.19796084083);
  parameter_mix[HIP].push_back(40417.44581470003);

  parameter_mix[ARG].push_back(31385.401600920715);
  parameter_mix[ARG].push_back(36.114094042884254);
  parameter_mix[ARG].push_back(-103730.44467490204);
  parameter_mix[ARG].push_back(-27036.249157905615);
  parameter_mix[ARG].push_back(347011.0339314942);
  parameter_mix[ARG].push_back(-358879.9736802336);
  parameter_mix[ARG].push_back(114432.18361399164);

  parameter_mix[LYS].push_back(25511.35812671878);
  parameter_mix[LYS].push_back(-130.4381491986372);
  parameter_mix[LYS].push_back(-69258.61236879184);
  parameter_mix[LYS].push_back(-27066.36783798707);
  parameter_mix[LYS].push_back(220092.65231165203);
  parameter_mix[LYS].push_back(-207794.5056092443);
  parameter_mix[LYS].push_back(61665.57004630315);

  parameter_mix[CYS].push_back(11505.517261618916);
  parameter_mix[CYS].push_back(-33.60468076978334);
  parameter_mix[CYS].push_back(-18328.882710004465);
  parameter_mix[CYS].push_back(-3956.9113649567626);
  parameter_mix[CYS].push_back(27546.35146501212);
  parameter_mix[CYS].push_back(-18024.826330595406);
  parameter_mix[CYS].push_back(3551.2207387570024);

  parameter_mix[CYX].push_back(10746.617793719070);
  parameter_mix[CYX].push_back(-37.082746200650);
  parameter_mix[CYX].push_back(-17871.552278655203);
  parameter_mix[CYX].push_back(-4512.203184574789);
  parameter_mix[CYX].push_back(30605.726711712588);
  parameter_mix[CYX].push_back(-21530.684072275839);
  parameter_mix[CYX].push_back(4694.601090758420);

  parameter_mix[ASP].push_back(13713.858501879382);
  parameter_mix[ASP].push_back(-51.33286241257164);
  parameter_mix[ASP].push_back(-23807.8549764091);
  parameter_mix[ASP].push_back(-6153.667315935503);
  parameter_mix[ASP].push_back(41296.118377286424);
  parameter_mix[ASP].push_back(-28740.28391184026);
  parameter_mix[ASP].push_back(6132.671533319127);

  parameter_mix[GLU].push_back(19156.03660739947);
  parameter_mix[GLU].push_back(-110.90600703589246);
  parameter_mix[GLU].push_back(-40319.3351514524);
  parameter_mix[GLU].push_back(-14679.813393816446);
  parameter_mix[GLU].push_back(96769.28565573556);
  parameter_mix[GLU].push_back(-77909.09315520026);
  parameter_mix[GLU].push_back(19770.047062759568);

  parameter_mix[ILE].push_back(20693.06215917923);
  parameter_mix[ILE].push_back(-102.87208880594848);
  parameter_mix[ILE].push_back(-41080.44036311675);
  parameter_mix[ILE].push_back(-12874.439649378206);
  parameter_mix[ILE].push_back(84947.33147117581);
  parameter_mix[ILE].push_back(-63779.07871450237);
  parameter_mix[ILE].push_back(14938.919981690511);

  parameter_mix[LEU].push_back(20693.062159179233);
  parameter_mix[LEU].push_back(-114.09539845409269);
  parameter_mix[LEU].push_back(-42417.3431074524);
  parameter_mix[LEU].push_back(-14393.801090829746);
  parameter_mix[LEU].push_back(93640.48403643962);
  parameter_mix[LEU].push_back(-71990.10354816525);
  parameter_mix[LEU].push_back(17299.01082057651);

  parameter_mix[MET].push_back(22400.800002738917);
  parameter_mix[MET].push_back(-138.14469221559762);
  parameter_mix[MET].push_back(-53013.97694299946);
  parameter_mix[MET].push_back(-21079.899452619244);
  parameter_mix[MET].push_back(148607.1089339919);
  parameter_mix[MET].push_back(-129827.63962878387);
  parameter_mix[MET].push_back(35882.3297822684);

  parameter_mix[ASN].push_back(14384.287416519475);
  parameter_mix[ASN].push_back(-55.24976731179147);
  parameter_mix[ASN].push_back(-25372.978199926372);
  parameter_mix[ASN].push_back(-6646.452004616925);
  parameter_mix[ASN].push_back(44594.5027556148);
  parameter_mix[ASN].push_back(-31202.511764907107);
  parameter_mix[ASN].push_back(6703.764135873442);

  parameter_mix[PRO].push_back(13503.797145659117);
  parameter_mix[PRO].push_back(-38.58316011847087);
  parameter_mix[PRO].push_back(-21446.17847324053);
  parameter_mix[PRO].push_back(-4480.55896170459);
  parameter_mix[PRO].push_back(31274.287350083254);
  parameter_mix[PRO].push_back(-19984.249229169505);
  parameter_mix[PRO].push_back(3782.272312712745);

  parameter_mix[GLN].push_back(19938.23724683901);
  parameter_mix[GLN].push_back(-121.24884503048865);
  parameter_mix[GLN].push_back(-43928.589472297834);
  parameter_mix[GLN].push_back(-16805.069757865473);
  parameter_mix[GLN].push_back(112831.61348476357);
  parameter_mix[GLN].push_back(-93979.08819184235);
  parameter_mix[GLN].push_back(24741.563493163732);

  parameter_mix[SER].push_back(8813.67020471935);
  parameter_mix[SER].push_back(-18.291615317790175);
  parameter_mix[SER].push_back(-12585.074732466266);
  parameter_mix[SER].push_back(-2064.454891600786);
  parameter_mix[SER].push_back(15273.905065790364);
  parameter_mix[SER].push_back(-8813.056005263466);
  parameter_mix[SER].push_back(1404.9812302289881);

  parameter_mix[THR].push_back(13233.997179639062);
  parameter_mix[THR].push_back(-39.40454157416847);
  parameter_mix[THR].push_back(-21430.58717233547);
  parameter_mix[THR].push_back(-4566.332853710876);
  parameter_mix[THR].push_back(31717.497780073558);
  parameter_mix[THR].push_back(-20299.614304281313);
  parameter_mix[THR].push_back(3837.207224537505);

  parameter_mix[VAL].push_back(15135.438016299158);
  parameter_mix[VAL].push_back(-51.415141550353205);
  parameter_mix[VAL].push_back(-25859.078442379723);
  parameter_mix[VAL].push_back(-6007.697291593915);
  parameter_mix[VAL].push_back(40997.969600345634);
  parameter_mix[VAL].push_back(-27036.257386814148);
  parameter_mix[VAL].push_back(5328.922363811635);

  parameter_mix[ALA].push_back(6586.942863819189);
  parameter_mix[ALA].push_back(-10.96713559950907);
  parameter_mix[ALA].push_back(-8758.836131731925);
  parameter_mix[ALA].push_back(-1223.1723720922605);
  parameter_mix[ALA].push_back(9475.182453543037);
  parameter_mix[ALA].push_back(-5124.611191433804);
  parameter_mix[ALA].push_back(721.7625962949869);

  parameter_mix[GLY].push_back(3596.0718542192762);
  parameter_mix[GLY].push_back(-4.079285964028122);
  parameter_mix[GLY].push_back(-4089.4217504382686);
  parameter_mix[GLY].push_back(-450.9650932154967);
  parameter_mix[GLY].push_back(3737.026778223427);
  parameter_mix[GLY].push_back(-1862.9856575810572);
  parameter_mix[GLY].push_back(222.97288276257262);

  parameter_mix[HIS].push_back(21779.124723299232);
  parameter_mix[HIS].push_back(-131.4603421188538);
  parameter_mix[HIS].push_back(-49068.74667421681);
  parameter_mix[HIS].push_back(-18685.909496392127);
  parameter_mix[HIS].push_back(127724.60792384286);
  parameter_mix[HIS].push_back(-107419.22159440348);
  parameter_mix[HIS].push_back(28577.228634530744);

  parameter_vac[TRP].push_back(9599.949107368187);
  parameter_vac[TRP].push_back(-66.35331786175249);
  parameter_vac[TRP].push_back(-26311.640290970638);
  parameter_vac[TRP].push_back(-11577.314600529338);
  parameter_vac[TRP].push_back(85847.52554160352);
  parameter_vac[TRP].push_back(-79417.17065742958);
  parameter_vac[TRP].push_back(23090.348430572863);

  parameter_vac[TYR].push_back(7393.553846412945);
  parameter_vac[TYR].push_back(-27.51954035778316);
  parameter_vac[TYR].push_back(-20329.10485615286);
  parameter_vac[TYR].push_back(-7444.276340508767);
  parameter_vac[TYR].push_back(66343.22315132803);
  parameter_vac[TYR].push_back(-64470.58721639446);
  parameter_vac[TYR].push_back(19614.63563898146);

  parameter_vac[PHE].push_back(6081.874997705279);
  parameter_vac[PHE].push_back(-40.474695969500104);
  parameter_vac[PHE].push_back(-14354.627390498901);
  parameter_vac[PHE].push_back(-6156.69750315959);
  parameter_vac[PHE].push_back(42580.84239395237);
  parameter_vac[PHE].push_back(-37704.09749809582);
  parameter_vac[PHE].push_back(10543.005717478625);

  parameter_vac[HIP].push_back(5325.791987063724);
  parameter_vac[HIP].push_back(-35.512112257530156);
  parameter_vac[HIP].push_back(-11488.443296477566);
  parameter_vac[HIP].push_back(-4916.724935318093);
  parameter_vac[HIP].push_back(32134.338675979947);
  parameter_vac[HIP].push_back(-27388.387595464188);
  parameter_vac[HIP].push_back(7359.899986748838);

  parameter_vac[ARG].push_back(7220.306892248294);
  parameter_vac[ARG].push_back(-20.65912886190997);
  parameter_vac[ARG].push_back(-22700.70129646048);
  parameter_vac[ARG].push_back(-8696.901551172636);
  parameter_vac[ARG].push_back(83641.36257312517);
  parameter_vac[ARG].push_back(-85237.33676336925);
  parameter_vac[ARG].push_back(26899.162688310953);

  parameter_vac[LYS].push_back(5038.613120729022);
  parameter_vac[LYS].push_back(-34.08366887546492);
  parameter_vac[LYS].push_back(-12812.921120433106);
  parameter_vac[LYS].push_back(-5843.761329082788);
  parameter_vac[LYS].push_back(42419.08427856609);
  parameter_vac[LYS].push_back(-39460.49038159249);
  parameter_vac[LYS].push_back(11542.320830663035);

  parameter_vac[CYS].push_back(2915.0458981763995);
  parameter_vac[CYS].push_back(-5.380571839804511);
  parameter_vac[CYS].push_back(-3865.366285883624);
  parameter_vac[CYS].push_back(-602.3275271136284);
  parameter_vac[CYS].push_back(4524.133086072617);
  parameter_vac[CYS].push_back(-2537.87137720241);
  parameter_vac[CYS].push_back(381.52870758240016);

  parameter_vac[CYX].push_back(2808.068549348085);
  parameter_vac[CYX].push_back(-7.372260063948);
  parameter_vac[CYX].push_back(-4017.492317531980);
  parameter_vac[CYX].push_back(-840.151815748375);
  parameter_vac[CYX].push_back(5800.074437790741);
  parameter_vac[CYX].push_back(-3637.868824045027);
  parameter_vac[CYX].push_back(659.528934122407);

  parameter_vac[ASP].push_back(3479.750728224898);
  parameter_vac[ASP].push_back(-10.33897891836596);
  parameter_vac[ASP].push_back(-5382.628188436401);
  parameter_vac[ASP].push_back(-1183.8060939576694);
  parameter_vac[ASP].push_back(8100.082378727997);
  parameter_vac[ASP].push_back(-5162.630696148773);
  parameter_vac[ASP].push_back(958.993022379732);

  parameter_vac[GLU].push_back(4487.461543955491);
  parameter_vac[GLU].push_back(-26.671865751817936);
  parameter_vac[GLU].push_back(-8829.738168429001);
  parameter_vac[GLU].push_back(-3297.668395415257);
  parameter_vac[GLU].push_back(20686.457747123466);
  parameter_vac[GLU].push_back(-16030.814134196151);
  parameter_vac[GLU].push_back(3858.4457728083275);

  parameter_vac[ILE].push_back(3842.5968201937776);
  parameter_vac[ILE].push_back(-13.848165050578492);
  parameter_vac[ILE].push_back(-6480.062699452774);
  parameter_vac[ILE].push_back(-1636.3888925440413);
  parameter_vac[ILE].push_back(10967.333210698738);
  parameter_vac[ILE].push_back(-7483.704914714421);
  parameter_vac[ILE].push_back(1548.5696047594895);

  parameter_vac[LEU].push_back(3842.5968201937785);
  parameter_vac[LEU].push_back(-16.2745108270949);
  parameter_vac[LEU].push_back(-6807.110269770606);
  parameter_vac[LEU].push_back(-1926.6303434106014);
  parameter_vac[LEU].push_back(12577.952756390941);
  parameter_vac[LEU].push_back(-8829.40489330961);
  parameter_vac[LEU].push_back(1882.919316016889);

  parameter_vac[MET].push_back(4898.512892967389);
  parameter_vac[MET].push_back(-30.588244886468207);
  parameter_vac[MET].push_back(-10159.093665859045);
  parameter_vac[MET].push_back(-4025.0261508449653);
  parameter_vac[MET].push_back(26007.394369425827);
  parameter_vac[MET].push_back(-21199.218680206573);
  parameter_vac[MET].push_back(5423.004225853842);

  parameter_vac[ASN].push_back(3598.1423998115492);
  parameter_vac[ASN].push_back(-10.357995638888545);
  parameter_vac[ASN].push_back(-5565.603011562138);
  parameter_vac[ASN].push_back(-1190.3294930971967);
  parameter_vac[ASN].push_back(8227.920711951123);
  parameter_vac[ASN].push_back(-5222.61541118056);
  parameter_vac[ASN].push_back(968.593406702772);

  parameter_vac[PRO].push_back(2702.925890807494);
  parameter_vac[PRO].push_back(-4.11690159421177);
  parameter_vac[PRO].push_back(-3395.325331307625);
  parameter_vac[PRO].push_back(-458.95242128002894);
  parameter_vac[PRO].push_back(3584.3640448715823);
  parameter_vac[PRO].push_back(-1921.4140769384692);
  parameter_vac[PRO].push_back(267.08577848319516);

  parameter_vac[GLN].push_back(4621.773132292556);
  parameter_vac[GLN].push_back(-29.511778489038818);
  parameter_vac[GLN].push_back(-9486.077450010192);
  parameter_vac[GLN].push_back(-3768.5756897489828);
  parameter_vac[GLN].push_back(23828.07111260487);
  parameter_vac[GLN].push_back(-19110.205836780202);
  parameter_vac[GLN].push_back(4791.718204894083);

  parameter_vac[SER].push_back(2115.1504654043965);
  parameter_vac[SER].push_back(-2.4158378234251234);
  parameter_vac[SER].push_back(-2488.1131972903822);
  parameter_vac[SER].push_back(-263.64072945387693);
  parameter_vac[SER].push_back(2251.376687850687);
  parameter_vac[SER].push_back(-1066.0790768852626);
  parameter_vac[SER].push_back(105.5155397911316);

  parameter_vac[THR].push_back(2914.9061707158835);
  parameter_vac[THR].push_back(-5.032844592364407);
  parameter_vac[THR].push_back(-3903.2546253886653);
  parameter_vac[THR].push_back(-559.4734271244915);
  parameter_vac[THR].push_back(4315.044828297787);
  parameter_vac[THR].push_back(-2331.211908177365);
  parameter_vac[THR].push_back(323.76849758109853);

  parameter_vac[VAL].push_back(2914.8744247581953);
  parameter_vac[VAL].push_back(-5.847217106105881);
  parameter_vac[VAL].push_back(-4096.370479502377);
  parameter_vac[VAL].push_back(-655.2917606620404);
  parameter_vac[VAL].push_back(4888.77261250007);
  parameter_vac[VAL].push_back(-2765.7552774385167);
  parameter_vac[VAL].push_back(421.9081598033515);

  parameter_vac[ALA].push_back(1443.3438146824446);
  parameter_vac[ALA].push_back(-1.1234573178567506);
  parameter_vac[ALA].push_back(-1492.4547663363514);
  parameter_vac[ALA].push_back(-121.47935619968672);
  parameter_vac[ALA].push_back(1139.689871538201);
  parameter_vac[ALA].push_back(-483.8336547914466);
  parameter_vac[ALA].push_back(32.48231950404626);

  parameter_vac[GLY].push_back(899.5356000422925);
  parameter_vac[GLY].push_back(-0.5200880084066986);
  parameter_vac[GLY].push_back(-787.5892053280859);
  parameter_vac[GLY].push_back(-56.07596224884467);
  parameter_vac[GLY].push_back(546.4212287680981);
  parameter_vac[GLY].push_back(-222.2667666932616);
  parameter_vac[GLY].push_back(12.474587265791476);

  parameter_vac[HIS].push_back(5180.842705000207);
  parameter_vac[HIS].push_back(-29.578973475252766);
  parameter_vac[HIS].push_back(-10323.417251934066);
  parameter_vac[HIS].push_back(-3788.977215582307);
  parameter_vac[HIS].push_back(24427.720792289427);
  parameter_vac[HIS].push_back(-19307.35836837878);
  parameter_vac[HIS].push_back(4780.831414992477);

  // NUCLEIC ACIDS
  parameter_solv[BB_PO3].push_back(1464.5929001192262);
  parameter_solv[BB_PO3].push_back(-2.316908934494931);
  parameter_solv[BB_PO3].push_back(-1882.4844584696532);
  parameter_solv[BB_PO3].push_back(-258.8660305554736);
  parameter_solv[BB_PO3].push_back(2007.5216385943972);
  parameter_solv[BB_PO3].push_back(-1087.6423562424877);
  parameter_solv[BB_PO3].push_back(154.89236486681165);

  parameter_solv[BB_PO2].push_back(575.5201001192197);
  parameter_solv[BB_PO2].push_back(-0.6126595489733868);
  parameter_solv[BB_PO2].push_back(-623.3371092254897);
  parameter_solv[BB_PO2].push_back(-68.05795957022156);
  parameter_solv[BB_PO2].push_back(561.8052621243662);
  parameter_solv[BB_PO2].push_back(-283.39573309540344);
  parameter_solv[BB_PO2].push_back(35.55001698010027);

  parameter_solv[BB_DNA].push_back(21211.009600118316);
  parameter_solv[BB_DNA].push_back(-90.18805990529991);
  parameter_solv[BB_DNA].push_back(-39731.1337351215);
  parameter_solv[BB_DNA].push_back(-10920.373563712878);
  parameter_solv[BB_DNA].push_back(72882.21702424977);
  parameter_solv[BB_DNA].push_back(-51747.487078112754);
  parameter_solv[BB_DNA].push_back(11308.67842901876);

  parameter_solv[BB_DNA_5].push_back(22737.624100119025);
  parameter_solv[BB_DNA_5].push_back(-102.72714886664163);
  parameter_solv[BB_DNA_5].push_back(-43685.329677789705);
  parameter_solv[BB_DNA_5].push_back(-12564.259374093454);
  parameter_solv[BB_DNA_5].push_back(83454.87540484876);
  parameter_solv[BB_DNA_5].push_back(-60367.15652138888);
  parameter_solv[BB_DNA_5].push_back(13507.33372986899);

  parameter_solv[BB_DNA_3].push_back(22737.62410011902);
  parameter_solv[BB_DNA_3].push_back(-101.57816684452263);
  parameter_solv[BB_DNA_3].push_back(-43488.53670557616);
  parameter_solv[BB_DNA_3].push_back(-12345.056184958417);
  parameter_solv[BB_DNA_3].push_back(81963.5236411489);
  parameter_solv[BB_DNA_3].push_back(-58791.59443618196);
  parameter_solv[BB_DNA_3].push_back(13003.199362335576);

  parameter_solv[BB_RNA].push_back(23953.752900120977);
  parameter_solv[BB_RNA].push_back(-117.35779348824401);
  parameter_solv[BB_RNA].push_back(-47644.41735332837);
  parameter_solv[BB_RNA].push_back(-14641.556643789863);
  parameter_solv[BB_RNA].push_back(96893.48627050382);
  parameter_solv[BB_RNA].push_back(-72249.62534169314);
  parameter_solv[BB_RNA].push_back(16792.05552105538);

  parameter_solv[BB_RNA_5].push_back(25574.406400119024);
  parameter_solv[BB_RNA_5].push_back(-131.99642772933734);
  parameter_solv[BB_RNA_5].push_back(-52136.51404531249);
  parameter_solv[BB_RNA_5].push_back(-16682.14273917604);
  parameter_solv[BB_RNA_5].push_back(110278.019216394);
  parameter_solv[BB_RNA_5].push_back(-83715.92027818545);
  parameter_solv[BB_RNA_5].push_back(19875.891337706045);

  parameter_solv[BB_RNA_3].push_back(25574.406400119024);
  parameter_solv[BB_RNA_3].push_back(-127.96875237036166);
  parameter_solv[BB_RNA_3].push_back(-51407.183917584385);
  parameter_solv[BB_RNA_3].push_back(-15922.900669975606);
  parameter_solv[BB_RNA_3].push_back(105078.58889106264);
  parameter_solv[BB_RNA_3].push_back(-78289.16276190648);
  parameter_solv[BB_RNA_3].push_back(18156.83214344118);

  parameter_solv[BASE_A].push_back(13282.562500119211);
  parameter_solv[BASE_A].push_back(-76.45124168404048);
  parameter_solv[BASE_A].push_back(-28376.06994108963);
  parameter_solv[BASE_A].push_back(-9972.910773722022);
  parameter_solv[BASE_A].push_back(65873.86341939073);
  parameter_solv[BASE_A].push_back(-52064.33492910885);
  parameter_solv[BASE_A].push_back(12931.608989412513);

  parameter_solv[BASE_C].push_back(10600.76160011891);
  parameter_solv[BASE_C].push_back(-49.1670871249108);
  parameter_solv[BASE_C].push_back(-20239.818742072875);
  parameter_solv[BASE_C].push_back(-6020.278780090207);
  parameter_solv[BASE_C].push_back(39632.13288981881);
  parameter_solv[BASE_C].push_back(-28954.779736165576);
  parameter_solv[BASE_C].push_back(6551.541109526305);

  parameter_solv[BASE_G].push_back(15470.384400119934);
  parameter_solv[BASE_G].push_back(-93.8013620200972);
  parameter_solv[BASE_G].push_back(-36188.29687013545);
  parameter_solv[BASE_G].push_back(-13717.685098209471);
  parameter_solv[BASE_G].push_back(95658.18473657136);
  parameter_solv[BASE_G].push_back(-81262.37811451119);
  parameter_solv[BASE_G].push_back(21841.903930943085);

  parameter_solv[BASE_T].push_back(17210.81610011936);
  parameter_solv[BASE_T].push_back(-93.10189802920208);
  parameter_solv[BASE_T].push_back(-36466.51927689957);
  parameter_solv[BASE_T].push_back(-12425.55615716932);
  parameter_solv[BASE_T].push_back(83847.427808925);
  parameter_solv[BASE_T].push_back(-66735.64997846584);
  parameter_solv[BASE_T].push_back(16757.3463987507);

  parameter_solv[BASE_U].push_back(10909.802500119395);
  parameter_solv[BASE_U].push_back(-46.17712672768298);
  parameter_solv[BASE_U].push_back(-20149.67695512526);
  parameter_solv[BASE_U].push_back(-5590.242961204435);
  parameter_solv[BASE_U].push_back(37169.2740983132);
  parameter_solv[BASE_U].push_back(-26475.631627167604);
  parameter_solv[BASE_U].push_back(5808.201015156168);

  parameter_mix[BB_PO3].push_back(3061.4050527391964);
  parameter_mix[BB_PO3].push_back(-2.022452986623699);
  parameter_mix[BB_PO3].push_back(-2998.2603666141363);
  parameter_mix[BB_PO3].push_back(-218.44256405859076);
  parameter_mix[BB_PO3].push_back(2113.3633950628328);
  parameter_mix[BB_PO3].push_back(-868.4021757095805);
  parameter_mix[BB_PO3].push_back(52.19052064107954);

  parameter_mix[BB_PO2].push_back(1487.2888381188868);
  parameter_mix[BB_PO2].push_back(-0.6155376265599789);
  parameter_mix[BB_PO2].push_back(-1181.5076027691764);
  parameter_mix[BB_PO2].push_back(-66.25027450710594);
  parameter_mix[BB_PO2].push_back(697.0421991965113);
  parameter_mix[BB_PO2].push_back(-261.8559466354847);
  parameter_mix[BB_PO2].push_back(9.974337082362194);

  parameter_mix[BB_DNA].push_back(17766.29474499878);
  parameter_mix[BB_DNA].push_back(-48.97330188566253);
  parameter_mix[BB_DNA].push_back(-28199.563596327207);
  parameter_mix[BB_DNA].push_back(-5623.82085602494);
  parameter_mix[BB_DNA].push_back(39646.22954828498);
  parameter_mix[BB_DNA].push_back(-24658.81157651943);
  parameter_mix[BB_DNA].push_back(4453.73906293146);

  parameter_mix[BB_DNA_5].push_back(18696.09744203927);
  parameter_mix[BB_DNA_5].push_back(-56.29408880833802);
  parameter_mix[BB_DNA_5].push_back(-30486.108599707608);
  parameter_mix[BB_DNA_5].push_back(-6524.195857141158);
  parameter_mix[BB_DNA_5].push_back(45280.80142686446);
  parameter_mix[BB_DNA_5].push_back(-29007.98616567993);
  parameter_mix[BB_DNA_5].push_back(5488.566965501818);

  parameter_mix[BB_DNA_3].push_back(18696.097442039274);
  parameter_mix[BB_DNA_3].push_back(-55.5645003501971);
  parameter_mix[BB_DNA_3].push_back(-30422.262113654506);
  parameter_mix[BB_DNA_3].push_back(-6409.659659309089);
  parameter_mix[BB_DNA_3].push_back(44605.76043515699);
  parameter_mix[BB_DNA_3].push_back(-28295.62152988411);
  parameter_mix[BB_DNA_3].push_back(5262.5765863484);

  parameter_mix[BB_RNA].push_back(21356.177105457366);
  parameter_mix[BB_RNA].push_back(-76.73490647754872);
  parameter_mix[BB_RNA].push_back(-36845.234814782816);
  parameter_mix[BB_RNA].push_back(-9066.559625582728);
  parameter_mix[BB_RNA].push_back(61167.998793390485);
  parameter_mix[BB_RNA].push_back(-41467.23384423218);
  parameter_mix[BB_RNA].push_back(8518.937793863257);

  parameter_mix[BB_RNA_5].push_back(22386.63276427916);
  parameter_mix[BB_RNA_5].push_back(-85.70426456933487);
  parameter_mix[BB_RNA_5].push_back(-39490.50298502025);
  parameter_mix[BB_RNA_5].push_back(-10223.702594972712);
  parameter_mix[BB_RNA_5].push_back(68450.60459618448);
  parameter_mix[BB_RNA_5].push_back(-47409.91098159006);
  parameter_mix[BB_RNA_5].push_back(10031.136138513202);

  parameter_mix[BB_RNA_3].push_back(22386.63276427916);
  parameter_mix[BB_RNA_3].push_back(-81.93760812351479);
  parameter_mix[BB_RNA_3].push_back(-39031.70571520093);
  parameter_mix[BB_RNA_3].push_back(-9666.316086142708);
  parameter_mix[BB_RNA_3].push_back(65120.07128126262);
  parameter_mix[BB_RNA_3].push_back(-44110.13603681317);
  parameter_mix[BB_RNA_3].push_back(9036.76498256983);

  parameter_mix[BASE_A].push_back(15897.31116611889);
  parameter_mix[BASE_A].push_back(-67.86385832953485);
  parameter_mix[BASE_A].push_back(-28851.754660951636);
  parameter_mix[BASE_A].push_back(-8144.431687170413);
  parameter_mix[BASE_A].push_back(53606.39082954489);
  parameter_mix[BASE_A].push_back(-38083.51243782253);
  parameter_mix[BASE_A].push_back(8293.47107993253);

  parameter_mix[BASE_C].push_back(11733.2828871599);
  parameter_mix[BASE_C].push_back(-38.76775400274115);
  parameter_mix[BASE_C].push_back(-19318.84666423464);
  parameter_mix[BASE_C].push_back(-4507.915522704176);
  parameter_mix[BASE_C].push_back(30576.57671286052);
  parameter_mix[BASE_C].push_back(-20132.46696910844);
  parameter_mix[BASE_C].push_back(3947.8727087996162);

  parameter_mix[BASE_G].push_back(19146.612417237808);
  parameter_mix[BASE_G].push_back(-102.37046638004914);
  parameter_mix[BASE_G].push_back(-38718.96478190546);
  parameter_mix[BASE_G].push_back(-13238.106081860074);
  parameter_mix[BASE_G].push_back(87309.07460288722);
  parameter_mix[BASE_G].push_back(-68364.82442984737);
  parameter_mix[BASE_G].push_back(16815.362401369);

  parameter_mix[BASE_T].push_back(17050.440260819163);
  parameter_mix[BASE_T].push_back(-76.33750600643376);
  parameter_mix[BASE_T].push_back(-31849.539096715005);
  parameter_mix[BASE_T].push_back(-9484.498992751434);
  parameter_mix[BASE_T].push_back(62881.895771680494);
  parameter_mix[BASE_T].push_back(-46531.948557759024);
  parameter_mix[BASE_T].push_back(10734.196329884822);

  parameter_mix[BASE_U].push_back(11904.095265219023);
  parameter_mix[BASE_U].push_back(-34.67511054915295);
  parameter_mix[BASE_U].push_back(-18842.275003104005);
  parameter_mix[BASE_U].push_back(-3993.1174764890684);
  parameter_mix[BASE_U].push_back(27663.625106762345);
  parameter_mix[BASE_U].push_back(-17577.387831701515);
  parameter_mix[BASE_U].push_back(3273.183903219142);

  parameter_vac[BB_PO3].push_back(1599.7962466063982);
  parameter_vac[BB_PO3].push_back(-0.2734304923675441);
  parameter_vac[BB_PO3].push_back(-1023.9448073303214);
  parameter_vac[BB_PO3].push_back(-28.78655166266909);
  parameter_vac[BB_PO3].push_back(426.4382937268249);
  parameter_vac[BB_PO3].push_back(-109.57771615730755);
  parameter_vac[BB_PO3].push_back(-10.244595559424265);

  parameter_vac[BB_PO2].push_back(960.8822037291127);
  parameter_vac[BB_PO2].push_back(-0.09312135742159174);
  parameter_vac[BB_PO2].push_back(-469.39643497461844);
  parameter_vac[BB_PO2].push_back(-9.779346709041985);
  parameter_vac[BB_PO2].push_back(162.1581550003227);
  parameter_vac[BB_PO2].push_back(-37.06686233305618);
  parameter_vac[BB_PO2].push_back(-4.695586672655664);

  parameter_vac[BB_DNA].push_back(3720.2522996838984);
  parameter_vac[BB_DNA].push_back(-5.4229642176938);
  parameter_vac[BB_DNA].push_back(-4800.897672711981);
  parameter_vac[BB_DNA].push_back(-597.2274673070993);
  parameter_vac[BB_DNA].push_back(4825.908840953665);
  parameter_vac[BB_DNA].push_back(-2451.397454446564);
  parameter_vac[BB_DNA].push_back(294.93071756645685);

  parameter_vac[BB_DNA_5].push_back(3843.234214262163);
  parameter_vac[BB_DNA_5].push_back(-6.423078416284452);
  parameter_vac[BB_DNA_5].push_back(-5112.1216386963115);
  parameter_vac[BB_DNA_5].push_back(-713.8373583426668);
  parameter_vac[BB_DNA_5].push_back(5547.545382516269);
  parameter_vac[BB_DNA_5].push_back(-2973.5659871174225);
  parameter_vac[BB_DNA_5].push_back(407.2789106630427);

  parameter_vac[BB_DNA_3].push_back(3843.234214262163);
  parameter_vac[BB_DNA_3].push_back(-6.268636561475645);
  parameter_vac[BB_DNA_3].push_back(-5103.192931218086);
  parameter_vac[BB_DNA_3].push_back(-693.8705734390547);
  parameter_vac[BB_DNA_3].push_back(5443.979645097035);
  parameter_vac[BB_DNA_3].push_back(-2871.4337477324893);
  parameter_vac[BB_DNA_3].push_back(377.3062915349831);

  parameter_vac[BB_RNA].push_back(4760.071443398374);
  parameter_vac[BB_RNA].push_back(-11.0990475402486);
  parameter_vac[BB_RNA].push_back(-6934.713566418421);
  parameter_vac[BB_RNA].push_back(-1256.5202524085096);
  parameter_vac[BB_RNA].push_back(9024.962587066922);
  parameter_vac[BB_RNA].push_back(-5386.842667932241);
  parameter_vac[BB_RNA].push_back(907.42947751372);

  parameter_vac[BB_RNA_5].push_back(4899.051406033406);
  parameter_vac[BB_RNA_5].push_back(-12.279240472628238);
  parameter_vac[BB_RNA_5].push_back(-7276.273570813667);
  parameter_vac[BB_RNA_5].push_back(-1400.9520839250868);
  parameter_vac[BB_RNA_5].push_back(9912.215823228895);
  parameter_vac[BB_RNA_5].push_back(-6079.2565270404075);
  parameter_vac[BB_RNA_5].push_back(1073.53428175472);

  parameter_vac[BB_RNA_3].push_back(4899.051406033406);
  parameter_vac[BB_RNA_3].push_back(-11.642804195148194);
  parameter_vac[BB_RNA_3].push_back(-7213.774619570996);
  parameter_vac[BB_RNA_3].push_back(-1317.4463949342964);
  parameter_vac[BB_RNA_3].push_back(9450.928929264686);
  parameter_vac[BB_RNA_3].push_back(-5643.856117200917);
  parameter_vac[BB_RNA_3].push_back(949.4698817407918);

  parameter_vac[BASE_A].push_back(4756.697028810353);
  parameter_vac[BASE_A].push_back(-12.158940746852812);
  parameter_vac[BASE_A].push_back(-7106.473423744205);
  parameter_vac[BASE_A].push_back(-1376.295184173137);
  parameter_vac[BASE_A].push_back(9747.132255557788);
  parameter_vac[BASE_A].push_back(-5900.026637038756);
  parameter_vac[BASE_A].push_back(1004.6226388342955);

  parameter_vac[BASE_C].push_back(3246.698975674651);
  parameter_vac[BASE_C].push_back(-6.125036521218687);
  parameter_vac[BASE_C].push_back(-4280.666521437201);
  parameter_vac[BASE_C].push_back(-684.0183580843932);
  parameter_vac[BASE_C].push_back(5077.062889522692);
  parameter_vac[BASE_C].push_back(-2870.3239317750963);
  parameter_vac[BASE_C].push_back(434.51551177863547);

  parameter_vac[BASE_G].push_back(5924.105658596052);
  parameter_vac[BASE_G].push_back(-23.097956587232552);
  parameter_vac[BASE_G].push_back(-10149.526301285418);
  parameter_vac[BASE_G].push_back(-2752.9166169522528);
  parameter_vac[BASE_G].push_back(18239.32985385683);
  parameter_vac[BASE_G].push_back(-12749.277858800957);
  parameter_vac[BASE_G].push_back(2715.354663787367);

  parameter_vac[BASE_T].push_back(4222.889713694404);
  parameter_vac[BASE_T].push_back(-12.15861456306705);
  parameter_vac[BASE_T].push_back(-6395.50289789404);
  parameter_vac[BASE_T].push_back(-1421.3942549301012);
  parameter_vac[BASE_T].push_back(9757.061008720135);
  parameter_vac[BASE_T].push_back(-6399.630933839126);
  parameter_vac[BASE_T].push_back(1258.9874225605438);

  parameter_vac[BASE_U].push_back(3247.251361465539);
  parameter_vac[BASE_U].push_back(-5.211020853261115);
  parameter_vac[BASE_U].push_back(-4125.165310360279);
  parameter_vac[BASE_U].push_back(-575.1860235473902);
  parameter_vac[BASE_U].push_back(4457.6562621371495);
  parameter_vac[BASE_U].push_back(-2368.7250146912766);
  parameter_vac[BASE_U].push_back(313.23997718445014);
}

// Populate one-bead SAXS fitting coefficients for the hydrogen-stripped model ("sansH").
//
// This routine initializes three parameter tables:
//   - parameter_vac_H : coefficients in vacuum
//   - parameter_mix_H : coefficients in mixed representation
//   - parameter_solv_H: coefficients in solvent
//
// For each residue/base index (e.g., TRP, TYR, ...), values are appended in a fixed order.
// Downstream SAXS calculations assume both the number of coefficients and their ordering are
// unchanged. Therefore, edits must preserve ordering and table completeness across all entries.
//
// Maintenance note:
//   Coefficients are pre-fitted constants. If refitting is required, regenerate the full set
//   from the fitting pipeline and update all related tables consistently rather than editing
//   isolated values by hand.
void SAXS::getOnebeadparam_sansH(std::vector<std::vector<long double> > &parameter_vac_H, std::vector<std::vector<long double> > &parameter_mix_H, std::vector<std::vector<long double> > &parameter_solv_H) {
  parameter_solv_H[TRP].push_back(6.07376024999738947e+04L);
  parameter_solv_H[TRP].push_back(-7.77599360617694657e+01L);
  parameter_solv_H[TRP].push_back(-2.05962953299963818e+05L);
  parameter_solv_H[TRP].push_back(-6.20136013711954147e+04L);
  parameter_solv_H[TRP].push_back(6.80711002352635609e+05L);
  parameter_solv_H[TRP].push_back(-6.81337086441135500e+05L);
  parameter_solv_H[TRP].push_back(2.11473722920544504e+05L);

  parameter_solv_H[TYR].push_back(4.62508035999735584e+04L);
  parameter_solv_H[TYR].push_back(-4.58353366434916296e+01L);
  parameter_solv_H[TYR].push_back(-1.43872863317981828e+05L);
  parameter_solv_H[TYR].push_back(-3.90498340250271067e+04L);
  parameter_solv_H[TYR].push_back(4.41321876485429530e+05L);
  parameter_solv_H[TYR].push_back(-4.34478151387209247e+05L);
  parameter_solv_H[TYR].push_back(1.33179364759548975e+05L);

  parameter_solv_H[PHE].push_back(4.24071648999867830e+04L);
  parameter_solv_H[PHE].push_back(-1.59196348460172430e+02L);
  parameter_solv_H[PHE].push_back(-1.23847883024292649e+05L);
  parameter_solv_H[PHE].push_back(-4.17976018394318598e+04L);
  parameter_solv_H[PHE].push_back(3.80283536369064241e+05L);
  parameter_solv_H[PHE].push_back(-3.61432526786692964e+05L);
  parameter_solv_H[PHE].push_back(1.07750602030156369e+05L);

  parameter_solv_H[HIP].push_back(2.44734736001193378e+04L);
  parameter_solv_H[HIP].push_back(-1.11640787018062653e+02L);
  parameter_solv_H[HIP].push_back(-6.58261782507644530e+04L);
  parameter_solv_H[HIP].push_back(-2.33058815179175072e+04L);
  parameter_solv_H[HIP].push_back(1.94795063134698838e+05L);
  parameter_solv_H[HIP].push_back(-1.80454448302855046e+05L);
  parameter_solv_H[HIP].push_back(5.26993596517721453e+04L);

  parameter_solv_H[ARG].push_back(3.41067023999135345e+04L);
  parameter_solv_H[ARG].push_back(1.52745795021972782e+02L);
  parameter_solv_H[ARG].push_back(-1.17086472804047342e+05L);
  parameter_solv_H[ARG].push_back(-1.96643261250617034e+04L);
  parameter_solv_H[ARG].push_back(3.64454283582379227e+05L);
  parameter_solv_H[ARG].push_back(-3.82075976259126619e+05L);
  parameter_solv_H[ARG].push_back(1.22775809159616372e+05L);

  parameter_solv_H[LYS].push_back(3.22920900000330985e+04L);
  parameter_solv_H[LYS].push_back(-1.11976774000269856e+02L);
  parameter_solv_H[LYS].push_back(-9.19530747795225179e+04L);
  parameter_solv_H[LYS].push_back(-3.06909490529477553e+04L);
  parameter_solv_H[LYS].push_back(2.82092668164802017e+05L);
  parameter_solv_H[LYS].push_back(-2.69503481643225939e+05L);
  parameter_solv_H[LYS].push_back(8.07778872514725226e+04L);

  parameter_solv_H[CYS].push_back(1.13529025001190948e+04L);
  parameter_solv_H[CYS].push_back(-4.55226439980395199e+01L);
  parameter_solv_H[CYS].push_back(-2.09250855021387833e+04L);
  parameter_solv_H[CYS].push_back(-5.66268547041074544e+03L);
  parameter_solv_H[CYS].push_back(3.85591036290059783e+04L);
  parameter_solv_H[CYS].push_back(-2.78852339750619249e+04L);
  parameter_solv_H[CYS].push_back(6.28015044679509992e+03L);

  parameter_solv_H[CYX].push_back(1.02819600001193485e+04L);
  parameter_solv_H[CYX].push_back(-4.23159996778259639e+01L);
  parameter_solv_H[CYX].push_back(-1.93281744765777657e+04L);
  parameter_solv_H[CYX].push_back(-5.52319181967327677e+03L);
  parameter_solv_H[CYX].push_back(3.81854632547297806e+04L);
  parameter_solv_H[CYX].push_back(-2.89401747640667199e+04L);
  parameter_solv_H[CYX].push_back(6.92539003738385873e+03L);

  parameter_solv_H[ASP].push_back(1.35117376001193425e+04L);
  parameter_solv_H[ASP].push_back(-5.99293013724464174e+01L);
  parameter_solv_H[ASP].push_back(-2.58498675305850556e+04L);
  parameter_solv_H[ASP].push_back(-7.54167774033731985e+03L);
  parameter_solv_H[ASP].push_back(5.07609353704067253e+04L);
  parameter_solv_H[ASP].push_back(-3.76778883724988045e+04L);
  parameter_solv_H[ASP].push_back(8.74570961625610289e+03L);

  parameter_solv_H[GLU].push_back(2.04432804001194345e+04L);
  parameter_solv_H[GLU].push_back(-1.13775448355097978e+02L);
  parameter_solv_H[GLU].push_back(-4.55877949978824690e+04L);
  parameter_solv_H[GLU].push_back(-1.61875496338258254e+04L);
  parameter_solv_H[GLU].push_back(1.12609645436921768e+05L);
  parameter_solv_H[GLU].push_back(-9.33620424701736338e+04L);
  parameter_solv_H[GLU].push_back(2.45195544510583422e+04L);

  parameter_solv_H[ILE].push_back(2.78589481001196036e+04L);
  parameter_solv_H[ILE].push_back(-1.59273462668063900e+02L);
  parameter_solv_H[ILE].push_back(-6.15714356825461509e+04L);
  parameter_solv_H[ILE].push_back(-2.13248751392094855e+04L);
  parameter_solv_H[ILE].push_back(1.44070749210142676e+05L);
  parameter_solv_H[ILE].push_back(-1.15021812611997375e+05L);
  parameter_solv_H[ILE].push_back(2.89390828365734124e+04L);

  parameter_solv_H[LEU].push_back(2.78589481001196036e+04L);
  parameter_solv_H[LEU].push_back(-1.65618775222666869e+02L);
  parameter_solv_H[LEU].push_back(-6.25645701516178233e+04L);
  parameter_solv_H[LEU].push_back(-2.24653272054276167e+04L);
  parameter_solv_H[LEU].push_back(1.51616786798515415e+05L);
  parameter_solv_H[LEU].push_back(-1.22905605671723708e+05L);
  parameter_solv_H[LEU].push_back(3.14366625204876764e+04L);

  parameter_solv_H[MET].push_back(2.56096009000943814e+04L);
  parameter_solv_H[MET].push_back(-1.35388455713706776e+02L);
  parameter_solv_H[MET].push_back(-6.77710123422466277e+04L);
  parameter_solv_H[MET].push_back(-2.52289296572319217e+04L);
  parameter_solv_H[MET].push_back(1.99649942253612797e+05L);
  parameter_solv_H[MET].push_back(-1.82251942421511281e+05L);
  parameter_solv_H[MET].push_back(5.25028824235835928e+04L);

  parameter_solv_H[ASN].push_back(1.43760100001190876e+04L);
  parameter_solv_H[ASN].push_back(-6.76558511384398145e+01L);
  parameter_solv_H[ASN].push_back(-2.83028773322993984e+04L);
  parameter_solv_H[ASN].push_back(-8.57744309747546140e+03L);
  parameter_solv_H[ASN].push_back(5.75328852857190286e+04L);
  parameter_solv_H[ASN].push_back(-4.32617982948607096e+04L);
  parameter_solv_H[ASN].push_back(1.01864504167333416e+04L);

  parameter_solv_H[PRO].push_back(1.68662169001194525e+04L);
  parameter_solv_H[PRO].push_back(-7.08432052428737791e+01L);
  parameter_solv_H[PRO].push_back(-3.14658414298132921e+04L);
  parameter_solv_H[PRO].push_back(-8.65336635014532476e+03L);
  parameter_solv_H[PRO].push_back(5.80322772548073845e+04L);
  parameter_solv_H[PRO].push_back(-4.15210071387310818e+04L);
  parameter_solv_H[PRO].push_back(9.18452924059097859e+03L);

  parameter_solv_H[GLN].push_back(2.15032896001190638e+04L);
  parameter_solv_H[GLN].push_back(-1.21301474468405019e+02L);
  parameter_solv_H[GLN].push_back(-5.04685828756877963e+04L);
  parameter_solv_H[GLN].push_back(-1.84624833667145140e+04L);
  parameter_solv_H[GLN].push_back(1.32718435100931587e+05L);
  parameter_solv_H[GLN].push_back(-1.13787214792110288e+05L);
  parameter_solv_H[GLN].push_back(3.09203447885239730e+04L);

  parameter_solv_H[SER].push_back(9.18147240011935719e+03L);
  parameter_solv_H[SER].push_back(-2.87752893702068278e+01L);
  parameter_solv_H[SER].push_back(-1.52055421439245456e+04L);
  parameter_solv_H[SER].push_back(-3.37778611916195769e+03L);
  parameter_solv_H[SER].push_back(2.33455628914246372e+04L);
  parameter_solv_H[SER].push_back(-1.53127003643428907e+04L);
  parameter_solv_H[SER].push_back(3.01384476781732837e+03L);

  parameter_solv_H[THR].push_back(1.50209536001194010e+04L);
  parameter_solv_H[THR].push_back(-6.19099741237232237e+01L);
  parameter_solv_H[THR].push_back(-2.78145386098351628e+04L);
  parameter_solv_H[THR].push_back(-7.53222476792706493e+03L);
  parameter_solv_H[THR].push_back(5.05863015725342993e+04L);
  parameter_solv_H[THR].push_back(-3.59438630044717138e+04L);
  parameter_solv_H[THR].push_back(7.88009264551507204e+03L);

  parameter_solv_H[VAL].push_back(1.96476289001193727e+04L);
  parameter_solv_H[VAL].push_back(-8.90499070956261676e+01L);
  parameter_solv_H[VAL].push_back(-3.80500988630666543e+04L);
  parameter_solv_H[VAL].push_back(-1.09214296563065782e+04L);
  parameter_solv_H[VAL].push_back(7.27743274155180698e+04L);
  parameter_solv_H[VAL].push_back(-5.26890634172057034e+04L);
  parameter_solv_H[VAL].push_back(1.18064934796496764e+04L);

  parameter_solv_H[ALA].push_back(7.51515610011926856e+03L);
  parameter_solv_H[ALA].push_back(-2.02263772406751627e+01L);
  parameter_solv_H[ALA].push_back(-1.17618410908722217e+04L);
  parameter_solv_H[ALA].push_back(-2.34149311839363418e+03L);
  parameter_solv_H[ALA].push_back(1.65453863120040114e+04L);
  parameter_solv_H[ALA].push_back(-1.03971758559279333e+04L);
  parameter_solv_H[ALA].push_back(1.92152669341961814e+03L);

  parameter_solv_H[GLY].push_back(3.59400250011916160e+03L);
  parameter_solv_H[GLY].push_back(-6.91084020860951487e+00L);
  parameter_solv_H[GLY].push_back(-4.93735419438865028e+03L);
  parameter_solv_H[GLY].push_back(-7.85454994266731092e+02L);
  parameter_solv_H[GLY].push_back(5.85285443530020711e+03L);
  parameter_solv_H[GLY].push_back(-3.39129266226131540e+03L);
  parameter_solv_H[GLY].push_back(5.52328027178662865e+02L);

  parameter_solv_H[HIS].push_back(2.28886641001190073e+04L);
  parameter_solv_H[HIS].push_back(-1.33862858935545887e+02L);
  parameter_solv_H[HIS].push_back(-5.75335136680658761e+04L);
  parameter_solv_H[HIS].push_back(-2.17673019143562960e+04L);
  parameter_solv_H[HIS].push_back(1.61255156725461624e+05L);
  parameter_solv_H[HIS].push_back(-1.42176653744384064e+05L);
  parameter_solv_H[HIS].push_back(3.96426159448890612e+04L);

  parameter_mix_H[TRP].push_back(2.97465150010309344e+03L);
  parameter_mix_H[TRP].push_back(-1.83619601054992678e+01L);
  parameter_mix_H[TRP].push_back(-7.28463719328460138e+03L);
  parameter_mix_H[TRP].push_back(-2.94579796794415461e+03L);
  parameter_mix_H[TRP].push_back(2.12350205808872743e+04L);
  parameter_mix_H[TRP].push_back(-1.89097421355227998e+04L);
  parameter_mix_H[TRP].push_back(5.32432469854441752e+03L);

  parameter_mix_H[TYR].push_back(2.02973627998598886e+03L);
  parameter_mix_H[TYR].push_back(-6.98315558098496947e+00L);
  parameter_mix_H[TYR].push_back(-5.04199640808187269e+03L);
  parameter_mix_H[TYR].push_back(-1.74452025234345729e+03L);
  parameter_mix_H[TYR].push_back(1.53294184614613332e+04L);
  parameter_mix_H[TYR].push_back(-1.46483211315403769e+04L);
  parameter_mix_H[TYR].push_back(4.40560823353002888e+03L);

  parameter_mix_H[PHE].push_back(1.70468854011921189e+03L);
  parameter_mix_H[PHE].push_back(-1.00772873861640075e+01L);
  parameter_mix_H[PHE].push_back(-3.76943994531966473e+03L);
  parameter_mix_H[PHE].push_back(-1.57462614547234352e+03L);
  parameter_mix_H[PHE].push_back(1.09963260318972534e+04L);
  parameter_mix_H[PHE].push_back(-9.84068370804369624e+03L);
  parameter_mix_H[PHE].push_back(2.79209889318311025e+03L);

  parameter_mix_H[HIP].push_back(1.37604624011924147e+03L);
  parameter_mix_H[HIP].push_back(-8.57632405494543626e+00L);
  parameter_mix_H[HIP].push_back(-2.79683273966338993e+03L);
  parameter_mix_H[HIP].push_back(-1.16504742443920782e+03L);
  parameter_mix_H[HIP].push_back(7.49506382761177701e+03L);
  parameter_mix_H[HIP].push_back(-6.33120435504398301e+03L);
  parameter_mix_H[HIP].push_back(1.69263740509516947e+03L);

  parameter_mix_H[ARG].push_back(1.28094048004597266e+03L);
  parameter_mix_H[ARG].push_back(-7.41162114933149496e+00L);
  parameter_mix_H[ARG].push_back(-3.74761552375883048e+03L);
  parameter_mix_H[ARG].push_back(-1.76654612817089878e+03L);
  parameter_mix_H[ARG].push_back(1.43078499966862491e+04L);
  parameter_mix_H[ARG].push_back(-1.42971314141111670e+04L);
  parameter_mix_H[ARG].push_back(4.45053496274228473e+03L);

  parameter_mix_H[LYS].push_back(5.70727200116556901e+02L);
  parameter_mix_H[LYS].push_back(-5.37174194471007116e+00L);
  parameter_mix_H[LYS].push_back(-1.25598683182877608e+03L);
  parameter_mix_H[LYS].push_back(-7.48307083496468408e+02L);
  parameter_mix_H[LYS].push_back(4.53482488325531358e+03L);
  parameter_mix_H[LYS].push_back(-4.12530782191355775e+03L);
  parameter_mix_H[LYS].push_back(1.17878147555331043e+03L);

  parameter_mix_H[CYS].push_back(4.10217500119218641e+02L);
  parameter_mix_H[CYS].push_back(-7.65563539559639072e-01L);
  parameter_mix_H[CYS].push_back(-5.23889723576778351e+02L);
  parameter_mix_H[CYS].push_back(-8.98846970701485759e+01L);
  parameter_mix_H[CYS].push_back(6.55331191184956424e+02L);
  parameter_mix_H[CYS].push_back(-4.07878834020369197e+02L);
  parameter_mix_H[CYS].push_back(7.65053678544135778e+01L);

  parameter_mix_H[CYX].push_back(4.66237200119199485e+02L);
  parameter_mix_H[CYX].push_back(-1.30208233354179237e+00L);
  parameter_mix_H[CYX].push_back(-6.67565739331062559e+02L);
  parameter_mix_H[CYX].push_back(-1.59506436531859521e+02L);
  parameter_mix_H[CYX].push_back(1.08564815671889937e+03L);
  parameter_mix_H[CYX].push_back(-7.67622940957745755e+02L);
  parameter_mix_H[CYX].push_back(1.70157273838922066e+02L);

  parameter_mix_H[ASP].push_back(8.93653120119215373e+02L);
  parameter_mix_H[ASP].push_back(-3.07561719498335284e+00L);
  parameter_mix_H[ASP].push_back(-1.45317613074897304e+03L);
  parameter_mix_H[ASP].push_back(-3.65042147745856425e+02L);
  parameter_mix_H[ASP].push_back(2.44357001599557270e+03L);
  parameter_mix_H[ASP].push_back(-1.67989915410692743e+03L);
  parameter_mix_H[ASP].push_back(3.52330394894777498e+02L);

  parameter_mix_H[GLU].push_back(1.07549556011918844e+03L);
  parameter_mix_H[GLU].push_back(-6.91742830059739777e+00L);
  parameter_mix_H[GLU].push_back(-2.26286189291196570e+03L);
  parameter_mix_H[GLU].push_back(-9.09807751021808372e+02L);
  parameter_mix_H[GLU].push_back(5.84192366001611572e+03L);
  parameter_mix_H[GLU].push_back(-4.78462079209373496e+03L);
  parameter_mix_H[GLU].push_back(1.23087307511966219e+03L);

  parameter_mix_H[ILE].push_back(4.66012720111716021e+02L);
  parameter_mix_H[ILE].push_back(-9.32347834395462871e-01L);
  parameter_mix_H[ILE].push_back(-5.76717759396741258e+02L);
  parameter_mix_H[ILE].push_back(-1.03030200847927944e+02L);
  parameter_mix_H[ILE].push_back(7.06427302541317772e+02L);
  parameter_mix_H[ILE].push_back(-4.20441548396292262e+02L);
  parameter_mix_H[ILE].push_back(7.15318418495747750e+01L);

  parameter_mix_H[LEU].push_back(4.66012720119203948e+02L);
  parameter_mix_H[LEU].push_back(-1.97936244396683447e+00L);
  parameter_mix_H[LEU].push_back(-7.18398825138108464e+02L);
  parameter_mix_H[LEU].push_back(-2.27364189045559442e+02L);
  parameter_mix_H[LEU].push_back(1.38920600680118014e+03L);
  parameter_mix_H[LEU].push_back(-9.90003470678530448e+02L);
  parameter_mix_H[LEU].push_back(2.13157420463068007e+02L);

  parameter_mix_H[MET].push_back(5.62985540119219650e+02L);
  parameter_mix_H[MET].push_back(-3.79941318671537065e+00L);
  parameter_mix_H[MET].push_back(-1.13963313940997659e+03L);
  parameter_mix_H[MET].push_back(-5.16631528165780651e+02L);
  parameter_mix_H[MET].push_back(3.26895763083569091e+03L);
  parameter_mix_H[MET].push_back(-2.80917920474384482e+03L);
  parameter_mix_H[MET].push_back(7.61483385589076079e+02L);

  parameter_mix_H[ASN].push_back(8.28748800119189127e+02L);
  parameter_mix_H[ASN].push_back(-2.12755270826513243e+00L);
  parameter_mix_H[ASN].push_back(-1.22224824308697112e+03L);
  parameter_mix_H[ASN].push_back(-2.38942325502422761e+02L);
  parameter_mix_H[ASN].push_back(1.66083267246010087e+03L);
  parameter_mix_H[ASN].push_back(-1.00879388757876131e+03L);
  parameter_mix_H[ASN].push_back(1.73608353638025875e+02L);

  parameter_mix_H[PRO].push_back(5.78440980119126493e+02L);
  parameter_mix_H[PRO].push_back(-5.37951048869437232e-01L);
  parameter_mix_H[PRO].push_back(-6.48146486199693527e+02L);
  parameter_mix_H[PRO].push_back(-5.66722765825218104e+01L);
  parameter_mix_H[PRO].push_back(5.09888684517899094e+02L);
  parameter_mix_H[PRO].push_back(-2.14578791549575243e+02L);
  parameter_mix_H[PRO].push_back(1.19966201480096100e+01L);

  parameter_mix_H[GLN].push_back(9.89233440119197212e+02L);
  parameter_mix_H[GLN].push_back(-6.30776210683363647e+00L);
  parameter_mix_H[GLN].push_back(-1.97170670592344004e+03L);
  parameter_mix_H[GLN].push_back(-7.91333104976201071e+02L);
  parameter_mix_H[GLN].push_back(4.90000977113779300e+03L);
  parameter_mix_H[GLN].push_back(-3.90977408152807038e+03L);
  parameter_mix_H[GLN].push_back(9.75495251367901687e+02L);

  parameter_mix_H[SER].push_back(4.26399000119202071e+02L);
  parameter_mix_H[SER].push_back(-4.23042966233813655e-01L);
  parameter_mix_H[SER].push_back(-4.84206627421787971e+02L);
  parameter_mix_H[SER].push_back(-4.53895877493007944e+01L);
  parameter_mix_H[SER].push_back(4.01341908319285892e+02L);
  parameter_mix_H[SER].push_back(-1.78085984127009880e+02L);
  parameter_mix_H[SER].push_back(1.35402970799163196e+01L);

  parameter_mix_H[THR].push_back(5.25047040119198982e+02L);
  parameter_mix_H[THR].push_back(-7.41908498402746752e-01L);
  parameter_mix_H[THR].push_back(-6.52713501040184724e+02L);
  parameter_mix_H[THR].push_back(-8.03947300994416878e+01L);
  parameter_mix_H[THR].push_back(6.41548637424257322e+02L);
  parameter_mix_H[THR].push_back(-3.20422634119056056e+02L);
  parameter_mix_H[THR].push_back(3.60355418493917909e+01L);

  parameter_mix_H[VAL].push_back(4.14622860113427748e+02L);
  parameter_mix_H[VAL].push_back(-3.58898384275138815e-01L);
  parameter_mix_H[VAL].push_back(-4.53116257948813256e+02L);
  parameter_mix_H[VAL].push_back(-3.64023352462129850e+01L);
  parameter_mix_H[VAL].push_back(3.36240917705197660e+02L);
  parameter_mix_H[VAL].push_back(-1.27422708476781793e+02L);
  parameter_mix_H[VAL].push_back(8.01440605850193610e-01L);

  parameter_mix_H[ALA].push_back(2.85210100119208676e+02L);
  parameter_mix_H[ALA].push_back(-1.57299865297365393e-01L);
  parameter_mix_H[ALA].push_back(-2.82894603352082072e+02L);
  parameter_mix_H[ALA].push_back(-1.63202103629230528e+01L);
  parameter_mix_H[ALA].push_back(1.78065712134149095e+02L);
  parameter_mix_H[ALA].push_back(-6.02740638416296619e+01L);
  parameter_mix_H[ALA].push_back(-1.46957960794796993e+00L);

  parameter_mix_H[GLY].push_back(2.07187200119204249e+02L);
  parameter_mix_H[GLY].push_back(-1.03661535918914832e-01L);
  parameter_mix_H[GLY].push_back(-1.85707913603430995e+02L);
  parameter_mix_H[GLY].push_back(-1.10082560831182406e+01L);
  parameter_mix_H[GLY].push_back(1.15306303201781546e+02L);
  parameter_mix_H[GLY].push_back(-4.24665625493112984e+01L);
  parameter_mix_H[GLY].push_back(9.23981142249483911e-01L);

  parameter_mix_H[HIS].push_back(1.44391176011923562e+03L);
  parameter_mix_H[HIS].push_back(-7.47862798501631243e+00L);
  parameter_mix_H[HIS].push_back(-2.71508342373913274e+03L);
  parameter_mix_H[HIS].push_back(-9.18524632679504748e+02L);
  parameter_mix_H[HIS].push_back(5.82162639831957586e+03L);
  parameter_mix_H[HIS].push_back(-4.41532766200971673e+03L);
  parameter_mix_H[HIS].push_back(1.04470453620092508e+03L);

  parameter_vac_H[TRP].push_back(3.64212251192083301e+01L);
  parameter_vac_H[TRP].push_back(-3.69254646898532324e-01L);
  parameter_vac_H[TRP].push_back(-5.13422922278009253e+01L);
  parameter_vac_H[TRP].push_back(-3.41001927536064784e+01L);
  parameter_vac_H[TRP].push_back(1.32647000789729390e+02L);
  parameter_vac_H[TRP].push_back(-8.28914933266255218e+01L);
  parameter_vac_H[TRP].push_back(1.30299842165873550e+01L);

  parameter_vac_H[TYR].push_back(2.22689611192095995e+01L);
  parameter_vac_H[TYR].push_back(-1.31160462058277583e-01L);
  parameter_vac_H[TYR].push_back(-3.65420205764543340e+01L);
  parameter_vac_H[TYR].push_back(-2.38208062439777493e+01L);
  parameter_vac_H[TYR].push_back(1.27468006853519881e+02L);
  parameter_vac_H[TYR].push_back(-1.07637841084682066e+02L);
  parameter_vac_H[TYR].push_back(2.81808617929008527e+01L);

  parameter_vac_H[PHE].push_back(1.71313211189635020e+01L);
  parameter_vac_H[PHE].push_back(-1.38233112130759644e-01L);
  parameter_vac_H[PHE].push_back(-1.91996453723622125e+01L);
  parameter_vac_H[PHE].push_back(-1.23432642024389541e+01L);
  parameter_vac_H[PHE].push_back(3.81721573694881329e+01L);
  parameter_vac_H[PHE].push_back(-1.12452806611918774e+01L);
  parameter_vac_H[PHE].push_back(-3.81147589522455021e+00L);

  parameter_vac_H[HIP].push_back(1.93424041192095260e+01L);
  parameter_vac_H[HIP].push_back(-1.35334111959564352e-01L);
  parameter_vac_H[HIP].push_back(-2.59241208197985138e+01L);
  parameter_vac_H[HIP].push_back(-1.23658704111428932e+01L);
  parameter_vac_H[HIP].push_back(5.67526895199249850e+01L);
  parameter_vac_H[HIP].push_back(-3.11262427040939862e+01L);
  parameter_vac_H[HIP].push_back(2.74981242904682954e+00L);

  parameter_vac_H[ARG].push_back(1.20270241167418472e+01L);
  parameter_vac_H[ARG].push_back(-1.93041240057841179e-01L);
  parameter_vac_H[ARG].push_back(-2.21375697357542194e+01L);
  parameter_vac_H[ARG].push_back(-4.32261393059864361e+01L);
  parameter_vac_H[ARG].push_back(1.65774647336601703e+02L);
  parameter_vac_H[ARG].push_back(-1.40686632655096304e+02L);
  parameter_vac_H[ARG].push_back(3.66740068582034553e+01L);

  parameter_vac_H[LYS].push_back(2.52174402313719348e+00L);
  parameter_vac_H[LYS].push_back(-3.28000735819566468e-03L);
  parameter_vac_H[LYS].push_back(1.40190514741352033e+01L);
  parameter_vac_H[LYS].push_back(7.86347734433604817e+00L);
  parameter_vac_H[LYS].push_back(-8.24465149329481903e+01L);
  parameter_vac_H[LYS].push_back(9.43294737988675962e+01L);
  parameter_vac_H[LYS].push_back(-3.23245034457724358e+01L);

  parameter_vac_H[CYS].push_back(3.70562500211600643e+00L);
  parameter_vac_H[CYS].push_back(5.21475900107273935e-03L);
  parameter_vac_H[CYS].push_back(1.25680920106503868e+00L);
  parameter_vac_H[CYS].push_back(5.77920333845213685e-01L);
  parameter_vac_H[CYS].push_back(-3.71640703390774885e+00L);
  parameter_vac_H[CYS].push_back(2.39475104617496815e+00L);
  parameter_vac_H[CYS].push_back(-4.02049231085026659e-01L);

  parameter_vac_H[CYX].push_back(5.28540111920936084e+00L);
  parameter_vac_H[CYX].push_back(-6.11953719614553512e-03L);
  parameter_vac_H[CYX].push_back(-3.09121219315343154e+00L);
  parameter_vac_H[CYX].push_back(-6.79948993566312443e-01L);
  parameter_vac_H[CYX].push_back(4.49583766247967809e+00L);
  parameter_vac_H[CYX].push_back(-2.82713372195912394e+00L);
  parameter_vac_H[CYX].push_back(4.94583395721304053e-01L);

  parameter_vac_H[ASP].push_back(1.47763361192096028e+01L);
  parameter_vac_H[ASP].push_back(-3.61709175226792440e-02L);
  parameter_vac_H[ASP].push_back(-1.85563591976379172e+01L);
  parameter_vac_H[ASP].push_back(-4.17373198626610531e+00L);
  parameter_vac_H[ASP].push_back(2.84247144890214578e+01L);
  parameter_vac_H[ASP].push_back(-1.75138930024162995e+01L);
  parameter_vac_H[ASP].push_back(2.97290919800750109e+00L);

  parameter_vac_H[GLU].push_back(1.41451211189331705e+01L);
  parameter_vac_H[GLU].push_back(-1.03235105467570573e-01L);
  parameter_vac_H[GLU].push_back(-2.62726355892083809e+01L);
  parameter_vac_H[GLU].push_back(-1.37697675248229494e+01L);
  parameter_vac_H[GLU].push_back(8.04575848061216163e+01L);
  parameter_vac_H[GLU].push_back(-6.41934778235088004e+01L);
  parameter_vac_H[GLU].push_back(1.55454448256896711e+01L);

  parameter_vac_H[ILE].push_back(1.94881600092700258e+00L);
  parameter_vac_H[ILE].push_back(5.87312664469222603e-02L);
  parameter_vac_H[ILE].push_back(1.20327795218918716e+01L);
  parameter_vac_H[ILE].push_back(7.14841414681074294e+00L);
  parameter_vac_H[ILE].push_back(-4.18737731076357917e+01L);
  parameter_vac_H[ILE].push_back(3.39612028656295308e+01L);
  parameter_vac_H[ILE].push_back(-8.36253433994020767e+00L);

  parameter_vac_H[LEU].push_back(1.94881600098963004e+00L);
  parameter_vac_H[LEU].push_back(7.78305501346738399e-02L);
  parameter_vac_H[LEU].push_back(1.23333706200684503e+01L);
  parameter_vac_H[LEU].push_back(9.44942795045016837e+00L);
  parameter_vac_H[LEU].push_back(-5.26545767966334921e+01L);
  parameter_vac_H[LEU].push_back(4.46818773026999168e+01L);
  parameter_vac_H[LEU].push_back(-1.14604983497774189e+01L);

  parameter_vac_H[MET].push_back(3.09408100130002195e+00L);
  parameter_vac_H[MET].push_back(4.90368858863579546e-02L);
  parameter_vac_H[MET].push_back(8.98193193138941304e+00L);
  parameter_vac_H[MET].push_back(8.65484677992240492e+00L);
  parameter_vac_H[MET].push_back(-5.70988682789715014e+01L);
  parameter_vac_H[MET].push_back(5.88770275426152594e+01L);
  parameter_vac_H[MET].push_back(-1.86043137797270397e+01L);

  parameter_vac_H[ASN].push_back(1.19439360033375692e+01L);
  parameter_vac_H[ASN].push_back(-4.96953120830678319e-04L);
  parameter_vac_H[ASN].push_back(-9.58125966388508132e+00L);
  parameter_vac_H[ASN].push_back(1.62516515853725396e-01L);
  parameter_vac_H[ASN].push_back(2.92753421023403693e+00L);
  parameter_vac_H[ASN].push_back(2.13363311457101545e+00L);
  parameter_vac_H[ASN].push_back(-1.57102646444024252e+00L);

  parameter_vac_H[PRO].push_back(4.95952900200864555e+00L);
  parameter_vac_H[PRO].push_back(1.78539247468152418e-02L);
  parameter_vac_H[PRO].push_back(4.54215601202842389e+00L);
  parameter_vac_H[PRO].push_back(2.00845531382114029e+00L);
  parameter_vac_H[PRO].push_back(-1.24441173492778354e+01L);
  parameter_vac_H[PRO].push_back(8.51172331091591694e+00L);
  parameter_vac_H[PRO].push_back(-1.63375428029910408e+00L);

  parameter_vac_H[GLN].push_back(1.13771291024327645e+01L);
  parameter_vac_H[GLN].push_back(-6.74801327197046413e-02L);
  parameter_vac_H[GLN].push_back(-1.65669301180474662e+01L);
  parameter_vac_H[GLN].push_back(-6.47769798902445970e+00L);
  parameter_vac_H[GLN].push_back(3.47823074221715487e+01L);
  parameter_vac_H[GLN].push_back(-1.94508750919504010e+01L);
  parameter_vac_H[GLN].push_back(1.94428336130111479e+00L);

  parameter_vac_H[SER].push_back(4.95062500270458905e+00L);
  parameter_vac_H[SER].push_back(5.69223746413888114e-03L);
  parameter_vac_H[SER].push_back(-1.89663874202322197e-01L);
  parameter_vac_H[SER].push_back(5.14223879693321506e-01L);
  parameter_vac_H[SER].push_back(-2.89460137557999397e+00L);
  parameter_vac_H[SER].push_back(2.10311825719272250e+00L);
  parameter_vac_H[SER].push_back(-3.82262733059351434e-01L);

  parameter_vac_H[THR].push_back(4.58816400204778763e+00L);
  parameter_vac_H[THR].push_back(1.85879382070883344e-02L);
  parameter_vac_H[THR].push_back(3.52898572825473122e+00L);
  parameter_vac_H[THR].push_back(2.07806008166436884e+00L);
  parameter_vac_H[THR].push_back(-1.23802040015313768e+01L);
  parameter_vac_H[THR].push_back(8.72098957845172862e+00L);
  parameter_vac_H[THR].push_back(-1.68325743592739663e+00L);

  parameter_vac_H[VAL].push_back(2.18744100118453977e+00L);
  parameter_vac_H[VAL].push_back(2.83514978043612441e-02L);
  parameter_vac_H[VAL].push_back(8.36584546191658696e+00L);
  parameter_vac_H[VAL].push_back(3.16861924291944108e+00L);
  parameter_vac_H[VAL].push_back(-1.98195965051407441e+01L);
  parameter_vac_H[VAL].push_back(1.32930007163034496e+01L);
  parameter_vac_H[VAL].push_back(-2.45952501408833202e+00L);

  parameter_vac_H[ALA].push_back(2.70602500222011777e+00L);
  parameter_vac_H[ALA].push_back(4.61889720917371335e-03L);
  parameter_vac_H[ALA].push_back(2.49902614814720847e+00L);
  parameter_vac_H[ALA].push_back(4.95793338816287787e-01L);
  parameter_vac_H[ALA].push_back(-3.85040011127966952e+00L);
  parameter_vac_H[ALA].push_back(1.95011620316824152e+00L);
  parameter_vac_H[ALA].push_back(-1.83325846033809636e-01L);

  parameter_vac_H[GLY].push_back(2.98598400333794345e+00L);
  parameter_vac_H[GLY].push_back(2.75375095500273543e-03L);
  parameter_vac_H[GLY].push_back(-4.22493249505581925e-01L);
  parameter_vac_H[GLY].push_back(5.61775949206742634e-02L);
  parameter_vac_H[GLY].push_back(-1.67975084981948020e-01L);
  parameter_vac_H[GLY].push_back(2.36319714795159314e-01L);
  parameter_vac_H[GLY].push_back(-6.58418783057898721e-02L);

  parameter_vac_H[HIS].push_back(2.27719841130103688e+01L);
  parameter_vac_H[HIS].push_back(-6.60745506789656850e-02L);
  parameter_vac_H[HIS].push_back(-2.72777140439502475e+01L);
  parameter_vac_H[HIS].push_back(-5.67442923642018648e+00L);
  parameter_vac_H[HIS].push_back(3.34059286289418722e+01L);
  parameter_vac_H[HIS].push_back(-1.16082377674531347e+01L);
  parameter_vac_H[HIS].push_back(-1.73596871486022741e+00L);

  // NUCLEIC ACIDS

  // BB_PO2-BB_PO3 H and D parameters are identical as there is no H or D in the bead.
  parameter_solv_H[BB_PO3].push_back(1.46459289999999987e+03L);
  parameter_solv_H[BB_PO3].push_back(-2.31607105141767855e+00L);
  parameter_solv_H[BB_PO3].push_back(-1.88229050859428048e+03L);
  parameter_solv_H[BB_PO3].push_back(-2.58768601100463570e+02L);
  parameter_solv_H[BB_PO3].push_back(2.00693245231637229e+03L);
  parameter_solv_H[BB_PO3].push_back(-1.08720624989575936e+03L);
  parameter_solv_H[BB_PO3].push_back(1.54797641234169930e+02L);

  parameter_solv_H[BB_PO2].push_back(5.75520100000000184e+02L);
  parameter_solv_H[BB_PO2].push_back(-6.11323191521591425e-01L);
  parameter_solv_H[BB_PO2].push_back(-6.22847800430566053e+02L);
  parameter_solv_H[BB_PO2].push_back(-6.79048468718008991e+01L);
  parameter_solv_H[BB_PO2].push_back(5.60792031787870428e+02L);
  parameter_solv_H[BB_PO2].push_back(-2.82725543267419539e+02L);
  parameter_solv_H[BB_PO2].push_back(3.54227915124460964e+01L);

  parameter_solv_H[BB_DNA].push_back(2.12110096000000049e+04L);
  parameter_solv_H[BB_DNA].push_back(-9.23550877735121958e+01L);
  parameter_solv_H[BB_DNA].push_back(-4.01414624251808200e+04L);
  parameter_solv_H[BB_DNA].push_back(-1.12206342742563447e+04L);
  parameter_solv_H[BB_DNA].push_back(7.47362849014926032e+04L);
  parameter_solv_H[BB_DNA].push_back(-5.34191796497737960e+04L);
  parameter_solv_H[BB_DNA].push_back(1.17735701806887137e+04L);

  parameter_solv_H[BB_DNA_5].push_back(2.27376241000000045e+04L);
  parameter_solv_H[BB_DNA_5].push_back(-1.02812172089552561e+02L);
  parameter_solv_H[BB_DNA_5].push_back(-4.36989486986477277e+04L);
  parameter_solv_H[BB_DNA_5].push_back(-1.25774597114947792e+04L);
  parameter_solv_H[BB_DNA_5].push_back(8.35384387044176547e+04L);
  parameter_solv_H[BB_DNA_5].push_back(-6.04490251729513329e+04L);
  parameter_solv_H[BB_DNA_5].push_back(1.35318624834084058e+04L);

  parameter_solv_H[BB_DNA_3].push_back(2.27376241000000009e+04L);
  parameter_solv_H[BB_DNA_3].push_back(-1.03011760098906763e+02L);
  parameter_solv_H[BB_DNA_3].push_back(-4.37978879912391276e+04L);
  parameter_solv_H[BB_DNA_3].push_back(-1.25439395071573035e+04L);
  parameter_solv_H[BB_DNA_3].push_back(8.32188680875740392e+04L);
  parameter_solv_H[BB_DNA_3].push_back(-5.99017630430614954e+04L);
  parameter_solv_H[BB_DNA_3].push_back(1.33073080363739555e+04L);

  parameter_solv_H[BB_RNA].push_back(2.39537529000000031e+04L);
  parameter_solv_H[BB_RNA].push_back(-1.19659309957788636e+02L);
  parameter_solv_H[BB_RNA].push_back(-4.80784641949553479e+04L);
  parameter_solv_H[BB_RNA].push_back(-1.49755029605752061e+04L);
  parameter_solv_H[BB_RNA].push_back(9.89928815424253116e+04L);
  parameter_solv_H[BB_RNA].push_back(-7.41980160814172268e+04L);
  parameter_solv_H[BB_RNA].push_back(1.73499108132942965e+04L);

  parameter_solv_H[BB_RNA_5].push_back(2.55744064000000035e+04L);
  parameter_solv_H[BB_RNA_5].push_back(-1.31994524550350633e+02L);
  parameter_solv_H[BB_RNA_5].push_back(-5.21353753483173787e+04L);
  parameter_solv_H[BB_RNA_5].push_back(-1.66817089998249139e+04L);
  parameter_solv_H[BB_RNA_5].push_back(1.10274174921375714e+05L);
  parameter_solv_H[BB_RNA_5].push_back(-8.37124101958525425e+04L);
  parameter_solv_H[BB_RNA_5].push_back(1.98748872073040220e+04L);

  parameter_solv_H[BB_RNA_3].push_back(2.55744063999999962e+04L);
  parameter_solv_H[BB_RNA_3].push_back(-1.30048746363559729e+02L);
  parameter_solv_H[BB_RNA_3].push_back(-5.18592833277271784e+04L);
  parameter_solv_H[BB_RNA_3].push_back(-1.62652309054671387e+04L);
  parameter_solv_H[BB_RNA_3].push_back(1.07378377954778989e+05L);
  parameter_solv_H[BB_RNA_3].push_back(-8.05204719974302279e+04L);
  parameter_solv_H[BB_RNA_3].push_back(1.88248644350453687e+04L);

  parameter_solv_H[BASE_A].push_back(1.32825625000000036e+04L);
  parameter_solv_H[BASE_A].push_back(-7.78600425781821457e+01L);
  parameter_solv_H[BASE_A].push_back(-2.87507790262736344e+04L);
  parameter_solv_H[BASE_A].push_back(-1.02675608063041309e+04L);
  parameter_solv_H[BASE_A].push_back(6.80548156234851776e+04L);
  parameter_solv_H[BASE_A].push_back(-5.43100014712902921e+04L);
  parameter_solv_H[BASE_A].push_back(1.36380305024175177e+04L);

  parameter_solv_H[BASE_C].push_back(1.06007616000000035e+04L);
  parameter_solv_H[BASE_C].push_back(-5.06493275969564536e+01L);
  parameter_solv_H[BASE_C].push_back(-2.05087989525226585e+04L);
  parameter_solv_H[BASE_C].push_back(-6.23400596791848784e+03L);
  parameter_solv_H[BASE_C].push_back(4.09649936867487850e+04L);
  parameter_solv_H[BASE_C].push_back(-3.01937950433920923e+04L);
  parameter_solv_H[BASE_C].push_back(6.90635086678497373e+03L);

  parameter_solv_H[BASE_G].push_back(1.54703844000000026e+04L);
  parameter_solv_H[BASE_G].push_back(-9.33799997589568846e+01L);
  parameter_solv_H[BASE_G].push_back(-3.66277996003918961e+04L);
  parameter_solv_H[BASE_G].push_back(-1.39121211001479460e+04L);
  parameter_solv_H[BASE_G].push_back(9.80416927997562307e+04L);
  parameter_solv_H[BASE_G].push_back(-8.39384934426756081e+04L);
  parameter_solv_H[BASE_G].push_back(2.27412431608861443e+04L);

  parameter_solv_H[BASE_T].push_back(1.72108161000000073e+04L);
  parameter_solv_H[BASE_T].push_back(-9.50916111863149354e+01L);
  parameter_solv_H[BASE_T].push_back(-3.69289338270935841e+04L);
  parameter_solv_H[BASE_T].push_back(-1.27640674607183664e+04L);
  parameter_solv_H[BASE_T].push_back(8.61867270146338269e+04L);
  parameter_solv_H[BASE_T].push_back(-6.90067382522889820e+04L);
  parameter_solv_H[BASE_T].push_back(1.74362778390850181e+04L);

  parameter_solv_H[BASE_U].push_back(1.09098024999999980e+04L);
  parameter_solv_H[BASE_U].push_back(-4.75540471810676593e+01L);
  parameter_solv_H[BASE_U].push_back(-2.03999523888820477e+04L);
  parameter_solv_H[BASE_U].push_back(-5.77491735300828077e+03L);
  parameter_solv_H[BASE_U].push_back(3.82875393955102627e+04L);
  parameter_solv_H[BASE_U].push_back(-2.74673241262660304e+04L);
  parameter_solv_H[BASE_U].push_back(6.07864835411403146e+03L);

  parameter_mix_H[BB_PO3].push_back(1.43589039999999926e+02L);
  parameter_mix_H[BB_PO3].push_back(-6.79515443771516459e-02L);
  parameter_mix_H[BB_PO3].push_back(-1.31787989266425541e+02L);
  parameter_mix_H[BB_PO3].push_back(-7.22451784347684622e+00L);
  parameter_mix_H[BB_PO3].push_back(7.96815626113162097e+01L);
  parameter_mix_H[BB_PO3].push_back(-2.79571365208319591e+01L);
  parameter_mix_H[BB_PO3].push_back(1.29594663046836450e-01L);

  parameter_mix_H[BB_PO2].push_back(8.01266000000000105e+01L);
  parameter_mix_H[BB_PO2].push_back(-2.78056536575962306e-02L);
  parameter_mix_H[BB_PO2].push_back(-6.04694896898233551e+01L);
  parameter_mix_H[BB_PO2].push_back(-2.96812771835596223e+00L);
  parameter_mix_H[BB_PO2].push_back(3.32338327175227874e+01L);
  parameter_mix_H[BB_PO2].push_back(-1.15667208257204113e+01L);
  parameter_mix_H[BB_PO2].push_back(1.22235709248429719e-01L);

  parameter_mix_H[BB_DNA].push_back(7.12762160000000222e+02L);
  parameter_mix_H[BB_DNA].push_back(-2.40736431523926708e-01L);
  parameter_mix_H[BB_DNA].push_back(-7.71231647802477823e+02L);
  parameter_mix_H[BB_DNA].push_back(-1.63010531446282307e+01L);
  parameter_mix_H[BB_DNA].push_back(3.46449808046446833e+02L);
  parameter_mix_H[BB_DNA].push_back(3.09942473952156927e+00L);
  parameter_mix_H[BB_DNA].push_back(-6.09115231410215898e+01L);

  parameter_mix_H[BB_DNA_5].push_back(6.25175340000000119e+02L);
  parameter_mix_H[BB_DNA_5].push_back(2.70683137997227319e-01L);
  parameter_mix_H[BB_DNA_5].push_back(-5.82778198568270113e+02L);
  parameter_mix_H[BB_DNA_5].push_back(4.67768806988414951e+01L);
  parameter_mix_H[BB_DNA_5].push_back(-6.05199056160158975e+01L);
  parameter_mix_H[BB_DNA_5].push_back(3.09075705166994737e+02L);
  parameter_mix_H[BB_DNA_5].push_back(-1.32313703883444731e+02L);

  parameter_mix_H[BB_DNA_3].push_back(6.25175339999999551e+02L);
  parameter_mix_H[BB_DNA_3].push_back(1.37870521129500739e-01L);
  parameter_mix_H[BB_DNA_3].push_back(-5.96098925013194730e+02L);
  parameter_mix_H[BB_DNA_3].push_back(2.75303899644961589e+01L);
  parameter_mix_H[BB_DNA_3].push_back(5.17265744078486946e+01L);
  parameter_mix_H[BB_DNA_3].push_back(1.97536739045362367e+02L);
  parameter_mix_H[BB_DNA_3].push_back(-9.87574298370463453e+01L);

  parameter_mix_H[BB_RNA].push_back(9.36977580000000444e+02L);
  parameter_mix_H[BB_RNA].push_back(-1.23817984017636995e+00L);
  parameter_mix_H[BB_RNA].push_back(-1.19752337479639186e+03L);
  parameter_mix_H[BB_RNA].push_back(-1.30104080111641395e+02L);
  parameter_mix_H[BB_RNA].push_back(1.08949719134442239e+03L);
  parameter_mix_H[BB_RNA].push_back(-4.89806162385788525e+02L);
  parameter_mix_H[BB_RNA].push_back(3.45456013730346285e+01L);

  parameter_mix_H[BB_RNA_5].push_back(8.48535520000000588e+02L);
  parameter_mix_H[BB_RNA_5].push_back(-4.96421236407834088e-01L);
  parameter_mix_H[BB_RNA_5].push_back(-9.76209944912842957e+02L);
  parameter_mix_H[BB_RNA_5].push_back(-3.30683738678860522e+01L);
  parameter_mix_H[BB_RNA_5].push_back(4.76480025856256191e+02L);
  parameter_mix_H[BB_RNA_5].push_back(1.66764229559802111e+01L);
  parameter_mix_H[BB_RNA_5].push_back(-9.64813513315008890e+01L);

  parameter_mix_H[BB_RNA_3].push_back(8.48535519999999678e+02L);
  parameter_mix_H[BB_RNA_3].push_back(-7.69843907054644339e-01L);
  parameter_mix_H[BB_RNA_3].push_back(-1.00865880321236568e+03L);
  parameter_mix_H[BB_RNA_3].push_back(-7.46718716989788902e+01L);
  parameter_mix_H[BB_RNA_3].push_back(7.27117691812177668e+02L);
  parameter_mix_H[BB_RNA_3].push_back(-2.35704297760317701e+02L);
  parameter_mix_H[BB_RNA_3].push_back(-1.92872009776653286e+01L);

  parameter_mix_H[BASE_A].push_back(1.50493450000000030e+03L);
  parameter_mix_H[BASE_A].push_back(-3.59304260224740579e+00L);
  parameter_mix_H[BASE_A].push_back(-2.24110435324072432e+03L);
  parameter_mix_H[BASE_A].push_back(-3.81992541057643052e+02L);
  parameter_mix_H[BASE_A].push_back(2.71787076761944763e+03L);
  parameter_mix_H[BASE_A].push_back(-1.46242048099877161e+03L);
  parameter_mix_H[BASE_A].push_back(1.85498461545399522e+02L);

  parameter_mix_H[BASE_C].push_back(9.39818880000000149e+02L);
  parameter_mix_H[BASE_C].push_back(-1.48454852306471596e+00L);
  parameter_mix_H[BASE_C].push_back(-1.24715018499884377e+03L);
  parameter_mix_H[BASE_C].push_back(-1.59762487210952315e+02L);
  parameter_mix_H[BASE_C].push_back(1.26707326858662827e+03L);
  parameter_mix_H[BASE_C].push_back(-6.28977472863510911e+02L);
  parameter_mix_H[BASE_C].push_back(6.71315076995357032e+01L);

  parameter_mix_H[BASE_G].push_back(1.76843483999999989e+03L);
  parameter_mix_H[BASE_G].push_back(-6.71086613263281873e+00L);
  parameter_mix_H[BASE_G].push_back(-2.92282918918075484e+03L);
  parameter_mix_H[BASE_G].push_back(-7.14313688880229279e+02L);
  parameter_mix_H[BASE_G].push_back(4.47163240910235436e+03L);
  parameter_mix_H[BASE_G].push_back(-2.71021441148665599e+03L);
  parameter_mix_H[BASE_G].push_back(4.42778770254260792e+02L);

  parameter_mix_H[BASE_T].push_back(1.17939810000000034e+03L);
  parameter_mix_H[BASE_T].push_back(-3.20978934974484797e+00L);
  parameter_mix_H[BASE_T].push_back(-1.82621231169260500e+03L);
  parameter_mix_H[BASE_T].push_back(-3.70220630847026257e+02L);
  parameter_mix_H[BASE_T].push_back(2.59845149296899672e+03L);
  parameter_mix_H[BASE_T].push_back(-1.63434464204944061e+03L);
  parameter_mix_H[BASE_T].push_back(3.00999719174673089e+02L);

  parameter_mix_H[BASE_U].push_back(9.56344199999999887e+02L);
  parameter_mix_H[BASE_U].push_back(-1.72243134721485136e+00L);
  parameter_mix_H[BASE_U].push_back(-1.29337867050786758e+03L);
  parameter_mix_H[BASE_U].push_back(-1.92034791681115252e+02L);
  parameter_mix_H[BASE_U].push_back(1.45788772009022773e+03L);
  parameter_mix_H[BASE_U].push_back(-8.03760080424640023e+02L);
  parameter_mix_H[BASE_U].push_back(1.16787192203717765e+02L);

  parameter_vac_H[BB_PO3].push_back(3.51937599999999851e+00L);
  parameter_vac_H[BB_PO3].push_back(2.23446144366794275e-03L);
  parameter_vac_H[BB_PO3].push_back(-1.38657532196605593e+00L);
  parameter_vac_H[BB_PO3].push_back(8.04830527117035566e-03L);
  parameter_vac_H[BB_PO3].push_back(2.13341773411756502e-01L);
  parameter_vac_H[BB_PO3].push_back(3.21066608095723280e-02L);
  parameter_vac_H[BB_PO3].push_back(-2.23534813114389733e-02L);

  parameter_vac_H[BB_PO2].push_back(2.78890000000000038e+00L);
  parameter_vac_H[BB_PO2].push_back(1.02678083106496482e-03L);
  parameter_vac_H[BB_PO2].push_back(-1.16804418285602707e+00L);
  parameter_vac_H[BB_PO2].push_back(-1.11541387512006356e-02L);
  parameter_vac_H[BB_PO2].push_back(3.20225973542117737e-01L);
  parameter_vac_H[BB_PO2].push_back(-4.06664656796114077e-02L);
  parameter_vac_H[BB_PO2].push_back(-1.75024052003709546e-02L);

  parameter_vac_H[BB_DNA].push_back(5.98780900000001193e+00L);
  parameter_vac_H[BB_DNA].push_back(2.20268023628110397e-02L);
  parameter_vac_H[BB_DNA].push_back(-8.09804316682998571e-01L);
  parameter_vac_H[BB_DNA].push_back(3.06034646942111473e-02L);
  parameter_vac_H[BB_DNA].push_back(-2.98012057256452856e-01L);
  parameter_vac_H[BB_DNA].push_back(-5.81267436430711187e-02L);
  parameter_vac_H[BB_DNA].push_back(1.46505092473742327e-01L);

  parameter_vac_H[BB_DNA_5].push_back(4.29732900000000484e+00L);
  parameter_vac_H[BB_DNA_5].push_back(2.31523723784341669e-02L);
  parameter_vac_H[BB_DNA_5].push_back(1.40184164887294149e+00L);
  parameter_vac_H[BB_DNA_5].push_back(9.06057929654586758e-02L);
  parameter_vac_H[BB_DNA_5].push_back(-1.52656961633504173e+00L);
  parameter_vac_H[BB_DNA_5].push_back(-1.22447396113076687e-01L);
  parameter_vac_H[BB_DNA_5].push_back(4.15979900132356251e-01L);

  parameter_vac_H[BB_DNA_3].push_back(4.29732900000000395e+00L);
  parameter_vac_H[BB_DNA_3].push_back(2.13642395931518576e-02L);
  parameter_vac_H[BB_DNA_3].push_back(1.68807718010931307e+00L);
  parameter_vac_H[BB_DNA_3].push_back(3.39960996763512879e-01L);
  parameter_vac_H[BB_DNA_3].push_back(-2.86952151516350495e+00L);
  parameter_vac_H[BB_DNA_3].push_back(1.20131989547046780e+00L);
  parameter_vac_H[BB_DNA_3].push_back(1.49593337836464689e-02L);

  parameter_vac_H[BB_RNA].push_back(9.16272900000001833e+00L);
  parameter_vac_H[BB_RNA].push_back(2.15553886933285248e-02L);
  parameter_vac_H[BB_RNA].push_back(-4.26594900569389424e+00L);
  parameter_vac_H[BB_RNA].push_back(1.40827764332409705e-01L);
  parameter_vac_H[BB_RNA].push_back(4.51805147954188135e-01L);
  parameter_vac_H[BB_RNA].push_back(5.41421621066301761e-01L);
  parameter_vac_H[BB_RNA].push_back(-2.12065072556498868e-01L);

  parameter_vac_H[BB_RNA_5].push_back(7.03840900000002190e+00L);
  parameter_vac_H[BB_RNA_5].push_back(2.80912062007420589e-02L);
  parameter_vac_H[BB_RNA_5].push_back(-8.99874172646583759e-01L);
  parameter_vac_H[BB_RNA_5].push_back(4.93953138955700977e-01L);
  parameter_vac_H[BB_RNA_5].push_back(-2.67625976533122856e+00L);
  parameter_vac_H[BB_RNA_5].push_back(1.54583762784940459e+00L);
  parameter_vac_H[BB_RNA_5].push_back(-7.64672593558215624e-02L);

  parameter_vac_H[BB_RNA_3].push_back(7.03840900000000502e+00L);
  parameter_vac_H[BB_RNA_3].push_back(2.30197451203998510e-02L);
  parameter_vac_H[BB_RNA_3].push_back(-1.06921315545176610e+00L);
  parameter_vac_H[BB_RNA_3].push_back(3.57818803863869606e-01L);
  parameter_vac_H[BB_RNA_3].push_back(-1.99525208295843615e+00L);
  parameter_vac_H[BB_RNA_3].push_back(1.32154307619018652e+00L);
  parameter_vac_H[BB_RNA_3].push_back(-1.44747485601720682e-01L);

  parameter_vac_H[BASE_A].push_back(4.26278410000000179e+01L);
  parameter_vac_H[BASE_A].push_back(4.63283067009325408e-02L);
  parameter_vac_H[BASE_A].push_back(-3.24106153443828973e+01L);
  parameter_vac_H[BASE_A].push_back(3.52736686528586851e+00L);
  parameter_vac_H[BASE_A].push_back(-5.87846219793114511e+00L);
  parameter_vac_H[BASE_A].push_back(1.52967286981672395e+01L);
  parameter_vac_H[BASE_A].push_back(-5.32608915310121489e+00L);

  parameter_vac_H[BASE_C].push_back(2.08300959999999975e+01L);
  parameter_vac_H[BASE_C].push_back(3.37171049190673269e-02L);
  parameter_vac_H[BASE_C].push_back(-7.63806872771881995e+00L);
  parameter_vac_H[BASE_C].push_back(2.32996353412698287e+00L);
  parameter_vac_H[BASE_C].push_back(-1.07391213781657431e+01L);
  parameter_vac_H[BASE_C].push_back(9.97559381521334210e+00L);
  parameter_vac_H[BASE_C].push_back(-2.34578749226923877e+00L);

  parameter_vac_H[BASE_G].push_back(5.05378809999999987e+01L);
  parameter_vac_H[BASE_G].push_back(3.61404729684416184e-02L);
  parameter_vac_H[BASE_G].push_back(-4.70205399419806511e+01L);
  parameter_vac_H[BASE_G].push_back(4.50531485707525370e+00L);
  parameter_vac_H[BASE_G].push_back(-2.06692455006562614e+00L);
  parameter_vac_H[BASE_G].push_back(2.14924451392683160e+01L);
  parameter_vac_H[BASE_G].push_back(-9.32714226734352181e+00L);

  parameter_vac_H[BASE_T].push_back(2.02050250000000133e+01L);
  parameter_vac_H[BASE_T].push_back(3.74857061405119776e-02L);
  parameter_vac_H[BASE_T].push_back(-5.37883112633448857e+00L);
  parameter_vac_H[BASE_T].push_back(4.62502136043503143e+00L);
  parameter_vac_H[BASE_T].push_back(-2.34879736932835925e+01L);
  parameter_vac_H[BASE_T].push_back(2.23336613043889507e+01L);
  parameter_vac_H[BASE_T].push_back(-6.03247910945215171e+00L);

  parameter_vac_H[BASE_U].push_back(2.09580840000000066e+01L);
  parameter_vac_H[BASE_U].push_back(1.58594164278951129e-02L);
  parameter_vac_H[BASE_U].push_back(-1.41439715870627243e+01L);
  parameter_vac_H[BASE_U].push_back(-4.05537536399691256e-01L);
  parameter_vac_H[BASE_U].push_back(6.22661774495106535e+00L);
  parameter_vac_H[BASE_U].push_back(-1.39122625536472522e+00L);
  parameter_vac_H[BASE_U].push_back(-2.92098907530973562e-01L);
}

void SAXS::getOnebeadparam_sansD(std::vector<std::vector<long double> > &parameter_vac_D, std::vector<std::vector<long double> > &parameter_mix_D) {
  // parameter_solv is identical in SAXS/SANS_H/SANS_D since it depends exclusively on param_v. For that reason we kept param_solv only in SAXS and SANS_H.
  parameter_mix_D[TRP].push_back(4.00086930010077049e+03L);
  parameter_mix_D[TRP].push_back(-2.26590751707488458e+01L);
  parameter_mix_D[TRP].push_back(-1.13609920342499099e+04L);
  parameter_mix_D[TRP].push_back(-4.56345941612995557e+03L);
  parameter_mix_D[TRP].push_back(3.65791939047852065e+04L);
  parameter_mix_D[TRP].push_back(-3.44040986708939381e+04L);
  parameter_mix_D[TRP].push_back(1.01656734985103139e+04L);

  parameter_mix_D[TYR].push_back(2.92524611995235546e+03L);
  parameter_mix_D[TYR].push_back(-1.20845405676365525e+00L);
  parameter_mix_D[TYR].push_back(-8.85669310290823705e+03L);
  parameter_mix_D[TYR].push_back(-2.53268626115813549e+03L);
  parameter_mix_D[TYR].push_back(2.89822711234147573e+04L);
  parameter_mix_D[TYR].push_back(-2.94086504280553017e+04L);
  parameter_mix_D[TYR].push_back(9.25322629714691902e+03L);

  parameter_mix_D[PHE].push_back(2.13343480011918291e+03L);
  parameter_mix_D[PHE].push_back(-1.41763391365010971e+01L);
  parameter_mix_D[PHE].push_back(-5.15698256759389915e+03L);
  parameter_mix_D[PHE].push_back(-2.24858786448682986e+03L);
  parameter_mix_D[PHE].push_back(1.57753333025150005e+04L);
  parameter_mix_D[PHE].push_back(-1.42486463547682270e+04L);
  parameter_mix_D[PHE].push_back(4.06760510541860867e+03L);

  parameter_mix_D[HIP].push_back(2.35317048011922998e+03L);
  parameter_mix_D[HIP].push_back(-1.57744961759869007e+01L);
  parameter_mix_D[HIP].push_back(-5.63052822382807881e+03L);
  parameter_mix_D[HIP].push_back(-2.37981305510413449e+03L);
  parameter_mix_D[HIP].push_back(1.64304194761378858e+04L);
  parameter_mix_D[HIP].push_back(-1.44658454294052663e+04L);
  parameter_mix_D[HIP].push_back(4.02428391413209738e+03L);

  parameter_mix_D[ARG].push_back(3.58796303992808407e+03L);
  parameter_mix_D[ARG].push_back(1.71728244102677650e+01L);
  parameter_mix_D[ARG].push_back(-1.40605754605778493e+04L);
  parameter_mix_D[ARG].push_back(-3.29976971230448135e+03L);
  parameter_mix_D[ARG].push_back(5.11567024655483474e+04L);
  parameter_mix_D[ARG].push_back(-5.51768181470725613e+04L);
  parameter_mix_D[ARG].push_back(1.81143238811766314e+04L);

  parameter_mix_D[LYS].push_back(2.06726880002153075e+03L);
  parameter_mix_D[LYS].push_back(-9.88656903883463478e+00L);
  parameter_mix_D[LYS].push_back(-6.97279321162150700e+03L);
  parameter_mix_D[LYS].push_back(-2.98172325027292663e+03L);
  parameter_mix_D[LYS].push_back(2.65259484159912099e+04L);
  parameter_mix_D[LYS].push_back(-2.67345807162848214e+04L);
  parameter_mix_D[LYS].push_back(8.35111676740870644e+03L);

  parameter_mix_D[CYS].push_back(8.53891700119218399e+02L);
  parameter_mix_D[CYS].push_back(-2.37754443709143271e+00L);
  parameter_mix_D[CYS].push_back(-1.32992766631301902e+03L);
  parameter_mix_D[CYS].push_back(-2.77710367625577589e+02L);
  parameter_mix_D[CYS].push_back(1.94044050825346653e+03L);
  parameter_mix_D[CYS].push_back(-1.24957738391994531e+03L);
  parameter_mix_D[CYS].push_back(2.40379675588005910e+02L);

  parameter_mix_D[CYX].push_back(6.77352000119206764e+02L);
  parameter_mix_D[CYX].push_back(-1.98425054522954780e+00L);
  parameter_mix_D[CYX].push_back(-1.04499521310281534e+03L);
  parameter_mix_D[CYX].push_back(-2.37741287475823526e+02L);
  parameter_mix_D[CYX].push_back(1.63653641024274179e+03L);
  parameter_mix_D[CYX].push_back(-1.11001608520489731e+03L);
  parameter_mix_D[CYX].push_back(2.31471064091822285e+02L);

  parameter_mix_D[ASP].push_back(1.13566480011922135e+03L);
  parameter_mix_D[ASP].push_back(-4.08607095908284723e+00L);
  parameter_mix_D[ASP].push_back(-1.92746667177219410e+03L);
  parameter_mix_D[ASP].push_back(-4.81910148556765648e+02L);
  parameter_mix_D[ASP].push_back(3.23225143487205378e+03L);
  parameter_mix_D[ASP].push_back(-2.19758557104414695e+03L);
  parameter_mix_D[ASP].push_back(4.52390781818292396e+02L);

  parameter_mix_D[GLU].push_back(1.37317992011922797e+03L);
  parameter_mix_D[GLU].push_back(-8.87158035431623837e+00L);
  parameter_mix_D[GLU].push_back(-2.95280340601401622e+03L);
  parameter_mix_D[GLU].push_back(-1.15386976812574540e+03L);
  parameter_mix_D[GLU].push_back(7.41528066308139751e+03L);
  parameter_mix_D[GLU].push_back(-5.98893715797966433e+03L);
  parameter_mix_D[GLU].push_back(1.51746293643033664e+03L);

  parameter_mix_D[ILE].push_back(8.13519340119208323e+02L);
  parameter_mix_D[ILE].push_back(-3.21839570831917010e+00L);
  parameter_mix_D[ILE].push_back(-1.39766010105287069e+03L);
  parameter_mix_D[ILE].push_back(-3.73556710961748649e+02L);
  parameter_mix_D[ILE].push_back(2.43210507218069006e+03L);
  parameter_mix_D[ILE].push_back(-1.65912633023303306e+03L);
  parameter_mix_D[ILE].push_back(3.40159634878118482e+02L);

  parameter_mix_D[LEU].push_back(8.13519340119208323e+02L);
  parameter_mix_D[LEU].push_back(-4.84059115246060045e+00L);
  parameter_mix_D[LEU].push_back(-1.60902629254785552e+03L);
  parameter_mix_D[LEU].push_back(-5.79045724793126055e+02L);
  parameter_mix_D[LEU].push_back(3.58851174590364462e+03L);
  parameter_mix_D[LEU].push_back(-2.68694670774825818e+03L);
  parameter_mix_D[LEU].push_back(6.16883334352165889e+02L);

  parameter_mix_D[MET].push_back(8.96168000119189855e+02L);
  parameter_mix_D[MET].push_back(-6.63126157895806934e+00L);
  parameter_mix_D[MET].push_back(-2.09193169312175360e+03L);
  parameter_mix_D[MET].push_back(-9.47936616691186373e+02L);
  parameter_mix_D[MET].push_back(6.23952880300937159e+03L);
  parameter_mix_D[MET].push_back(-5.45286327218835413e+03L);
  parameter_mix_D[MET].push_back(1.50270534978551018e+03L);

  parameter_mix_D[ASN].push_back(1.57764420011919378e+03L);
  parameter_mix_D[ASN].push_back(-7.12322724508026006e+00L);
  parameter_mix_D[ASN].push_back(-2.94713241127010406e+03L);
  parameter_mix_D[ASN].push_back(-8.64070935066673087e+02L);
  parameter_mix_D[ASN].push_back(5.67479252599365645e+03L);
  parameter_mix_D[ASN].push_back(-4.10125282626393982e+03L);
  parameter_mix_D[ASN].push_back(9.14089744055095480e+02L);

  parameter_mix_D[PRO].push_back(5.78440980119126493e+02L);
  parameter_mix_D[PRO].push_back(-5.37951048869437232e-01L);
  parameter_mix_D[PRO].push_back(-6.48146486199693527e+02L);
  parameter_mix_D[PRO].push_back(-5.66722765825218104e+01L);
  parameter_mix_D[PRO].push_back(5.09888684517899094e+02L);
  parameter_mix_D[PRO].push_back(-2.14578791549575243e+02L);
  parameter_mix_D[PRO].push_back(1.19966201480096100e+01L);

  parameter_mix_D[GLN].push_back(1.90514688011916860e+03L);
  parameter_mix_D[GLN].push_back(-1.45656882189435031e+01L);
  parameter_mix_D[GLN].push_back(-4.71199038840097728e+03L);
  parameter_mix_D[GLN].push_back(-2.09502056230982498e+03L);
  parameter_mix_D[GLN].push_back(1.39829076104505275e+04L);
  parameter_mix_D[GLN].push_back(-1.21590939695883935e+04L);
  parameter_mix_D[GLN].push_back(3.32897208083549549e+03L);

  parameter_mix_D[SER].push_back(8.25393480119206856e+02L);
  parameter_mix_D[SER].push_back(-1.72475226356268019e+00L);
  parameter_mix_D[SER].push_back(-1.18202012648005802e+03L);
  parameter_mix_D[SER].push_back(-1.94070281537465547e+02L);
  parameter_mix_D[SER].push_back(1.43611613790023898e+03L);
  parameter_mix_D[SER].push_back(-8.24394903904989519e+02L);
  parameter_mix_D[SER].push_back(1.29563281699995770e+02L);

  parameter_mix_D[THR].push_back(1.03538688011921431e+03L);
  parameter_mix_D[THR].push_back(-2.63146158001500696e+00L);
  parameter_mix_D[THR].push_back(-1.60589637492537213e+03L);
  parameter_mix_D[THR].push_back(-2.96730302901415484e+02L);
  parameter_mix_D[THR].push_back(2.12738083919858855e+03L);
  parameter_mix_D[THR].push_back(-1.26416995849533623e+03L);
  parameter_mix_D[THR].push_back(2.09231837143265494e+02L);

  parameter_mix_D[VAL].push_back(7.06456800119217860e+02L);
  parameter_mix_D[VAL].push_back(-1.62094895182003240e+00L);
  parameter_mix_D[VAL].push_back(-1.04460484865380181e+03L);
  parameter_mix_D[VAL].push_back(-1.80804850941100483e+02L);
  parameter_mix_D[VAL].push_back(1.31192459853539640e+03L);
  parameter_mix_D[VAL].push_back(-7.56582596425914630e+02L);
  parameter_mix_D[VAL].push_back(1.18129443002070232e+02L);

  parameter_mix_D[ALA].push_back(4.65698680119197888e+02L);
  parameter_mix_D[ALA].push_back(-6.00285042876536945e-01L);
  parameter_mix_D[ALA].push_back(-5.77768191558977946e+02L);
  parameter_mix_D[ALA].push_back(-6.58409048303909543e+01L);
  parameter_mix_D[ALA].push_back(5.45769436068381538e+02L);
  parameter_mix_D[ALA].push_back(-2.68440187543010381e+02L);
  parameter_mix_D[ALA].push_back(2.98934299835190416e+01L);

  parameter_mix_D[GLY].push_back(3.32003100119204760e+02L);
  parameter_mix_D[GLY].push_back(-4.12234824521777510e-01L);
  parameter_mix_D[GLY].push_back(-3.82027496111229368e+02L);
  parameter_mix_D[GLY].push_back(-4.56668808364935117e+01L);
  parameter_mix_D[GLY].push_back(3.67948931962399058e+02L);
  parameter_mix_D[GLY].push_back(-1.89234015693727514e+02L);
  parameter_mix_D[GLY].push_back(2.42138154436914483e+01L);

  parameter_mix_D[HIS].push_back(2.07388332011922830e+03L);
  parameter_mix_D[HIS].push_back(-1.32664300772985531e+01L);
  parameter_mix_D[HIS].push_back(-4.67142740894578310e+03L);
  parameter_mix_D[HIS].push_back(-1.87677392940076379e+03L);
  parameter_mix_D[HIS].push_back(1.26155536822290269e+04L);
  parameter_mix_D[HIS].push_back(-1.07136864525587880e+04L);
  parameter_mix_D[HIS].push_back(2.87593016402371086e+03L);

  parameter_vac_D[TRP].push_back(6.58856891192102978e+01L);
  parameter_vac_D[TRP].push_back(-6.61941375050790870e-01L);
  parameter_vac_D[TRP].push_back(-1.34118055051273899e+02L);
  parameter_vac_D[TRP].push_back(-9.60649197439270068e+01L);
  parameter_vac_D[TRP].push_back(4.59649987903676731e+02L);
  parameter_vac_D[TRP].push_back(-3.67199390998731360e+02L);
  parameter_vac_D[TRP].push_back(9.01012516727133743e+01L);

  parameter_vac_D[TYR].push_back(4.62536009985207457e+01L);
  parameter_vac_D[TYR].push_back(7.62228091997502362e-03L);
  parameter_vac_D[TYR].push_back(-1.30895274663957082e+02L);
  parameter_vac_D[TYR].push_back(-4.55047655245451352e+01L);
  parameter_vac_D[TYR].push_back(5.04789318828571879e+02L);
  parameter_vac_D[TYR].push_back(-5.35010272233838919e+02L);
  parameter_vac_D[TYR].push_back(1.74100586832403110e+02L);

  parameter_vac_D[PHE].push_back(2.68324001191396206e+01L);
  parameter_vac_D[PHE].push_back(-2.04722945884269064e-01L);
  parameter_vac_D[PHE].push_back(-3.45434442712820555e+01L);
  parameter_vac_D[PHE].push_back(-1.53250818311298289e+01L);
  parameter_vac_D[PHE].push_back(4.95655221624154549e+01L);
  parameter_vac_D[PHE].push_back(-7.07773047508638253e+00L);
  parameter_vac_D[PHE].push_back(-8.91840076512258406e+00L);

  parameter_vac_D[HIP].push_back(5.65654411192085362e+01L);
  parameter_vac_D[HIP].push_back(-4.35740378506910830e-01L);
  parameter_vac_D[HIP].push_back(-1.14402428803538811e+02L);
  parameter_vac_D[HIP].push_back(-5.46101629093972036e+01L);
  parameter_vac_D[HIP].push_back(3.30297170581884927e+02L);
  parameter_vac_D[HIP].push_back(-2.69823301147450252e+02L);
  parameter_vac_D[HIP].push_back(6.82353847722848741e+01L);

  parameter_vac_D[ARG].push_back(9.43617959964575022e+01L);
  parameter_vac_D[ARG].push_back(4.80678604092728778e-01L);
  parameter_vac_D[ARG].push_back(-3.35130203422671627e+02L);
  parameter_vac_D[ARG].push_back(-1.33304220308425130e+02L);
  parameter_vac_D[ARG].push_back(1.52257538505176672e+03L);
  parameter_vac_D[ARG].push_back(-1.68719968058601808e+03L);
  parameter_vac_D[ARG].push_back(5.66209562590812084e+02L);

  parameter_vac_D[LYS].push_back(3.30855040504545741e+01L);
  parameter_vac_D[LYS].push_back(-2.01730201919645774e-01L);
  parameter_vac_D[LYS].push_back(-1.16628493652101028e+02L);
  parameter_vac_D[LYS].push_back(-8.88246559160579352e+01L);
  parameter_vac_D[LYS].push_back(6.64574595454089263e+02L);
  parameter_vac_D[LYS].push_back(-7.04979697237629239e+02L);
  parameter_vac_D[LYS].push_back(2.28444650052592749e+02L);

  parameter_vac_D[CYS].push_back(1.60560490593184717e+01L);
  parameter_vac_D[CYS].push_back(-1.99304173847468721e-02L);
  parameter_vac_D[CYS].push_back(-1.50350478798230771e+01L);
  parameter_vac_D[CYS].push_back(-2.20394275767365455e+00L);
  parameter_vac_D[CYS].push_back(1.63669053044415769e+01L);
  parameter_vac_D[CYS].push_back(-9.09549779733426789e+00L);
  parameter_vac_D[CYS].push_back(1.34509541960172729e+00L);

  parameter_vac_D[CYX].push_back(1.11556001192093355e+01L);
  parameter_vac_D[CYX].push_back(-6.59751224972470515e-03L);
  parameter_vac_D[CYX].push_back(-7.07703592728911879e+00L);
  parameter_vac_D[CYX].push_back(-7.29549188383918579e-01L);
  parameter_vac_D[CYX].push_back(5.79118745959115877e+00L);
  parameter_vac_D[CYX].push_back(-3.01138372099051654e+00L);
  parameter_vac_D[CYX].push_back(4.25140440895419469e-01L);

  parameter_vac_D[ASP].push_back(2.38632251192093143e+01L);
  parameter_vac_D[ASP].push_back(-5.92980255418750005e-02L);
  parameter_vac_D[ASP].push_back(-3.21625424190000260e+01L);
  parameter_vac_D[ASP].push_back(-6.58381326150128743e+00L);
  parameter_vac_D[ASP].push_back(4.60042756124940837e+01L);
  parameter_vac_D[ASP].push_back(-2.73490253657920022e+01L);
  parameter_vac_D[ASP].push_back(4.35464136888407616e+00L);

  parameter_vac_D[GLU].push_back(2.30592041189288608e+01L);
  parameter_vac_D[GLU].push_back(-1.69618898685071268e-01L);
  parameter_vac_D[GLU].push_back(-4.35136683870500320e+01L);
  parameter_vac_D[GLU].push_back(-2.02254378668622472e+01L);
  parameter_vac_D[GLU].push_back(1.20016434869911393e+02L);
  parameter_vac_D[GLU].push_back(-9.33982901456000292e+01L);
  parameter_vac_D[GLU].push_back(2.20487300698525317e+01L);

  parameter_vac_D[ILE].push_back(5.93896900171602660e+00L);
  parameter_vac_D[ILE].push_back(9.29925934271614574e-02L);
  parameter_vac_D[ILE].push_back(1.54104262409236519e+01L);
  parameter_vac_D[ILE].push_back(1.10742836030594951e+01L);
  parameter_vac_D[ILE].push_back(-6.34825953135327694e+01L);
  parameter_vac_D[ILE].push_back(5.10612199369133535e+01L);
  parameter_vac_D[ILE].push_back(-1.22233658325171479e+01L);

  parameter_vac_D[LEU].push_back(5.93896900171602660e+00L);
  parameter_vac_D[LEU].push_back(1.18842641678056110e-01L);
  parameter_vac_D[LEU].push_back(1.51292126890908225e+01L);
  parameter_vac_D[LEU].push_back(1.44127901656145863e+01L);
  parameter_vac_D[LEU].push_back(-7.90769729482692583e+01L);
  parameter_vac_D[LEU].push_back(6.80351557136293366e+01L);
  parameter_vac_D[LEU].push_back(-1.75735019177074001e+01L);

  parameter_vac_D[MET].push_back(7.84000000205753889e+00L);
  parameter_vac_D[MET].push_back(6.97042068575339929e-02L);
  parameter_vac_D[MET].push_back(8.83799065814027074e+00L);
  parameter_vac_D[MET].push_back(1.26169350603289825e+01L);
  parameter_vac_D[MET].push_back(-8.22472406731563552e+01L);
  parameter_vac_D[MET].push_back(8.72085177971653280e+01L);
  parameter_vac_D[MET].push_back(-2.80103353116222351e+01L);

  parameter_vac_D[ASN].push_back(4.32832411192088813e+01L);
  parameter_vac_D[ASN].push_back(-1.69934766972139523e-01L);
  parameter_vac_D[ASN].push_back(-6.92664505099429277e+01L);
  parameter_vac_D[ASN].push_back(-1.94208946344593407e+01L);
  parameter_vac_D[ASN].push_back(1.25806195990103490e+02L);
  parameter_vac_D[ASN].push_back(-8.43824389253600771e+01L);
  parameter_vac_D[ASN].push_back(1.64893251292027259e+01L);

  parameter_vac_D[PRO].push_back(4.95952900200864555e+00L);
  parameter_vac_D[PRO].push_back(1.78539247468152418e-02L);
  parameter_vac_D[PRO].push_back(4.54215601202842389e+00L);
  parameter_vac_D[PRO].push_back(2.00845531382114029e+00L);
  parameter_vac_D[PRO].push_back(-1.24441173492778354e+01L);
  parameter_vac_D[PRO].push_back(8.51172331091591694e+00L);
  parameter_vac_D[PRO].push_back(-1.63375428029910408e+00L);

  parameter_vac_D[GLN].push_back(4.21980161191685283e+01L);
  parameter_vac_D[GLN].push_back(-4.07203098424599341e-01L);
  parameter_vac_D[GLN].push_back(-1.01026872093103080e+02L);
  parameter_vac_D[GLN].push_back(-6.23999012786653893e+01L);
  parameter_vac_D[GLN].push_back(3.69844565214634031e+02L);
  parameter_vac_D[GLN].push_back(-3.22212278044798609e+02L);
  parameter_vac_D[GLN].push_back(8.68763056785148109e+01L);

  parameter_vac_D[SER].push_back(1.85502491055515719e+01L);
  parameter_vac_D[SER].push_back(-1.93880501800853013e-02L);
  parameter_vac_D[SER].push_back(-1.86929856600772020e+01L);
  parameter_vac_D[SER].push_back(-2.12714616341823648e+00L);
  parameter_vac_D[SER].push_back(1.78426564515023394e+01L);
  parameter_vac_D[SER].push_back(-8.46877101692220613e+00L);
  parameter_vac_D[SER].push_back(7.92578703930907014e-01L);

  parameter_vac_D[THR].push_back(1.78421760039678645e+01L);
  parameter_vac_D[THR].push_back(6.58933576408135199e-03L);
  parameter_vac_D[THR].push_back(-1.05817311592795704e+01L);
  parameter_vac_D[THR].push_back(7.74453239166200125e-01L);
  parameter_vac_D[THR].push_back(-7.78574333340937508e-01L);
  parameter_vac_D[THR].push_back(3.48903143018998474e+00L);
  parameter_vac_D[THR].push_back(-1.22708433093609837e+00L);

  parameter_vac_D[VAL].push_back(6.35040000210573563e+00L);
  parameter_vac_D[VAL].push_back(4.39878323693265252e-02L);
  parameter_vac_D[VAL].push_back(9.56761086509332870e+00L);
  parameter_vac_D[VAL].push_back(4.90385124584910148e+00L);
  parameter_vac_D[VAL].push_back(-2.97498539058858356e+01L);
  parameter_vac_D[VAL].push_back(2.04883784044105077e+01L);
  parameter_vac_D[VAL].push_back(-3.84051710717639283e+00L);

  parameter_vac_D[ALA].push_back(7.21459600357972430e+00L);
  parameter_vac_D[ALA].push_back(9.91642865165678943e-04L);
  parameter_vac_D[ALA].push_back(-9.05865580986553343e-01L);
  parameter_vac_D[ALA].push_back(1.02745419094811441e-01L);
  parameter_vac_D[ALA].push_back(-7.45474376455140364e-01L);
  parameter_vac_D[ALA].push_back(3.79637291079420347e-01L);
  parameter_vac_D[ALA].push_back(-2.39243808293788766e-03L);

  parameter_vac_D[GLY].push_back(7.66736110728672671e+00L);
  parameter_vac_D[GLY].push_back(-4.29707859871674650e-03L);
  parameter_vac_D[GLY].push_back(-4.99864581572098832e+00L);
  parameter_vac_D[GLY].push_back(-4.68620504093343937e-01L);
  parameter_vac_D[GLY].push_back(4.25967377753862486e+00L);
  parameter_vac_D[GLY].push_back(-1.82359530477887977e+00L);
  parameter_vac_D[GLY].push_back(9.79543815936569917e-02L);

  parameter_vac_D[HIS].push_back(4.69773161192085738e+01L);
  parameter_vac_D[HIS].push_back(-3.26274882023988855e-01L);
  parameter_vac_D[HIS].push_back(-9.05347056016564125e+01L);
  parameter_vac_D[HIS].push_back(-4.12246573901086890e+01L);
  parameter_vac_D[HIS].push_back(2.50008183711382088e+02L);
  parameter_vac_D[HIS].push_back(-2.00870823332114327e+02L);
  parameter_vac_D[HIS].push_back(4.98682450843059542e+01L);

  // NUCLEIC ACIDS
  parameter_mix_D[BB_PO3].push_back(2.23267179999999996e+02L);
  parameter_mix_D[BB_PO3].push_back(-1.44413084539252390e-01L);
  parameter_mix_D[BB_PO3].push_back(-2.19603027474999948e+02L);
  parameter_mix_D[BB_PO3].push_back(-1.55158640969804082e+01L);
  parameter_mix_D[BB_PO3].push_back(1.53190653232760951e+02L);
  parameter_mix_D[BB_PO3].push_back(-6.11282011686243436e+01L);
  parameter_mix_D[BB_PO3].push_back(2.91832737379518914e+00L);

  parameter_mix_D[BB_PO2].push_back(8.01266000000000105e+01L);
  parameter_mix_D[BB_PO2].push_back(-2.78056536575962306e-02L);
  parameter_mix_D[BB_PO2].push_back(-6.04694896898233551e+01L);
  parameter_mix_D[BB_PO2].push_back(-2.96812771835596223e+00L);
  parameter_mix_D[BB_PO2].push_back(3.32338327175227874e+01L);
  parameter_mix_D[BB_PO2].push_back(-1.15667208257204113e+01L);
  parameter_mix_D[BB_PO2].push_back(1.22235709248429719e-01L);

  parameter_mix_D[BB_DNA].push_back(7.12762160000000222e+02L);
  parameter_mix_D[BB_DNA].push_back(-2.40736431523926708e-01L);
  parameter_mix_D[BB_DNA].push_back(-7.71231647802477823e+02L);
  parameter_mix_D[BB_DNA].push_back(-1.63010531446282307e+01L);
  parameter_mix_D[BB_DNA].push_back(3.46449808046446833e+02L);
  parameter_mix_D[BB_DNA].push_back(3.09942473952156927e+00L);
  parameter_mix_D[BB_DNA].push_back(-6.09115231410215898e+01L);

  parameter_mix_D[BB_DNA_5].push_back(9.39120120000000156e+02L);
  parameter_mix_D[BB_DNA_5].push_back(-1.97461432425072592e+00L);
  parameter_mix_D[BB_DNA_5].push_back(-1.31939278831398269e+03L);
  parameter_mix_D[BB_DNA_5].push_back(-2.27055009916459937e+02L);
  parameter_mix_D[BB_DNA_5].push_back(1.66217319251737604e+03L);
  parameter_mix_D[BB_DNA_5].push_back(-9.98464344092916690e+02L);
  parameter_mix_D[BB_DNA_5].push_back(1.73181780977809183e+02L);

  parameter_mix_D[BB_DNA_3].push_back(9.39120119999999815e+02L);
  parameter_mix_D[BB_DNA_3].push_back(-1.37605349800915766e+00L);
  parameter_mix_D[BB_DNA_3].push_back(-1.24169826778648462e+03L);
  parameter_mix_D[BB_DNA_3].push_back(-1.47819819165685658e+02L);
  parameter_mix_D[BB_DNA_3].push_back(1.20885958974975938e+03L);
  parameter_mix_D[BB_DNA_3].push_back(-5.80628109529052722e+02L);
  parameter_mix_D[BB_DNA_3].push_back(5.58362948169311863e+01L);

  parameter_mix_D[BB_RNA].push_back(1.25920872000000054e+03L);
  parameter_mix_D[BB_RNA].push_back(-3.30705606701487032e+00L);
  parameter_mix_D[BB_RNA].push_back(-1.91040397803989117e+03L);
  parameter_mix_D[BB_RNA].push_back(-3.85235357993026128e+02L);
  parameter_mix_D[BB_RNA].push_back(2.71120613553708063e+03L);
  parameter_mix_D[BB_RNA].push_back(-1.72655168695886323e+03L);
  parameter_mix_D[BB_RNA].push_back(3.27018535560258215e+02L);

  parameter_mix_D[BB_RNA_5].push_back(1.51444240000000082e+03L);
  parameter_mix_D[BB_RNA_5].push_back(-5.53225035459550796e+00L);
  parameter_mix_D[BB_RNA_5].push_back(-2.56121943949846536e+03L);
  parameter_mix_D[BB_RNA_5].push_back(-6.69998190087877447e+02L);
  parameter_mix_D[BB_RNA_5].push_back(4.49231675473130508e+03L);
  parameter_mix_D[BB_RNA_5].push_back(-3.17356836476973331e+03L);
  parameter_mix_D[BB_RNA_5].push_back(6.93370608925509941e+02L);

  parameter_mix_D[BB_RNA_3].push_back(1.51444239999999945e+03L);
  parameter_mix_D[BB_RNA_3].push_back(-4.46916102612413457e+00L);
  parameter_mix_D[BB_RNA_3].push_back(-2.42706879262629491e+03L);
  parameter_mix_D[BB_RNA_3].push_back(-5.21538977861267995e+02L);
  parameter_mix_D[BB_RNA_3].push_back(3.62400847815749239e+03L);
  parameter_mix_D[BB_RNA_3].push_back(-2.34353647612003715e+03L);
  parameter_mix_D[BB_RNA_3].push_back(4.51456068177099155e+02L);

  parameter_mix_D[BASE_A].push_back(1.98483550000000037e+03L);
  parameter_mix_D[BASE_A].push_back(-7.69858614362453419e+00L);
  parameter_mix_D[BASE_A].push_back(-3.46835897623553046e+03L);
  parameter_mix_D[BASE_A].push_back(-8.89415100124447804e+02L);
  parameter_mix_D[BASE_A].push_back(5.87500619178388843e+03L);
  parameter_mix_D[BASE_A].push_back(-3.92915673508631653e+03L);
  parameter_mix_D[BASE_A].push_back(7.79825597316502467e+02L);

  parameter_mix_D[BASE_C].push_back(1.36854432000000020e+03L);
  parameter_mix_D[BASE_C].push_back(-4.47875176383031626e+00L);
  parameter_mix_D[BASE_C].push_back(-2.23580209503514789e+03L);
  parameter_mix_D[BASE_C].push_back(-5.18704994882584970e+02L);
  parameter_mix_D[BASE_C].push_back(3.51733797139283433e+03L);
  parameter_mix_D[BASE_C].push_back(-2.30230016159442584e+03L);
  parameter_mix_D[BASE_C].push_back(4.46594872441014559e+02L);

  parameter_mix_D[BASE_G].push_back(2.54531232000000000e+03L);
  parameter_mix_D[BASE_G].push_back(-1.41541155962229759e+01L);
  parameter_mix_D[BASE_G].push_back(-5.21865644030416115e+03L);
  parameter_mix_D[BASE_G].push_back(-1.85556649230068365e+03L);
  parameter_mix_D[BASE_G].push_back(1.22281070401238139e+04L);
  parameter_mix_D[BASE_G].push_back(-9.73871352425253644e+03L);
  parameter_mix_D[BASE_G].push_back(2.44116018391528223e+03L);

  parameter_mix_D[BASE_T].push_back(1.45253568000000041e+03L);
  parameter_mix_D[BASE_T].push_back(-4.90672424925773587e+00L);
  parameter_mix_D[BASE_T].push_back(-2.42455980673046452e+03L);
  parameter_mix_D[BASE_T].push_back(-5.71729594102985857e+02L);
  parameter_mix_D[BASE_T].push_back(3.87288234605890966e+03L);
  parameter_mix_D[BASE_T].push_back(-2.56121538383954430e+03L);
  parameter_mix_D[BASE_T].push_back(5.05752390234802419e+02L);

  parameter_mix_D[BASE_U].push_back(1.17380909999999994e+03L);
  parameter_mix_D[BASE_U].push_back(-2.41445963063337077e+00L);
  parameter_mix_D[BASE_U].push_back(-1.66922798655817451e+03L);
  parameter_mix_D[BASE_U].push_back(-2.70437027784946054e+02L);
  parameter_mix_D[BASE_U].push_back(2.00471432736220231e+03L);
  parameter_mix_D[BASE_U].push_back(-1.14019341668874904e+03L);
  parameter_mix_D[BASE_U].push_back(1.75377035132329127e+02L);

  parameter_vac_D[BB_PO3].push_back(8.50888900000001236e+00L);
  parameter_vac_D[BB_PO3].push_back(2.44835300472785603e-03L);
  parameter_vac_D[BB_PO3].push_back(-5.65446961505860379e+00L);
  parameter_vac_D[BB_PO3].push_back(-1.07217632189018322e-01L);
  parameter_vac_D[BB_PO3].push_back(2.14202752786473249e+00L);
  parameter_vac_D[BB_PO3].push_back(-3.95886556857511507e-01L);
  parameter_vac_D[BB_PO3].push_back(-1.01103743842300572e-01L);

  parameter_vac_D[BB_PO2].push_back(2.78890000000000038e+00L);
  parameter_vac_D[BB_PO2].push_back(1.02678083106496482e-03L);
  parameter_vac_D[BB_PO2].push_back(-1.16804418285602707e+00L);
  parameter_vac_D[BB_PO2].push_back(-1.11541387512006356e-02L);
  parameter_vac_D[BB_PO2].push_back(3.20225973542117737e-01L);
  parameter_vac_D[BB_PO2].push_back(-4.06664656796114077e-02L);
  parameter_vac_D[BB_PO2].push_back(-1.75024052003709546e-02L);

  parameter_vac_D[BB_DNA].push_back(5.98780900000001193e+00L);
  parameter_vac_D[BB_DNA].push_back(2.20268023628110397e-02L);
  parameter_vac_D[BB_DNA].push_back(-8.09804316682998571e-01L);
  parameter_vac_D[BB_DNA].push_back(3.06034646942111473e-02L);
  parameter_vac_D[BB_DNA].push_back(-2.98012057256452856e-01L);
  parameter_vac_D[BB_DNA].push_back(-5.81267436430711187e-02L);
  parameter_vac_D[BB_DNA].push_back(1.46505092473742327e-01L);

  parameter_vac_D[BB_DNA_5].push_back(9.69699600000000217e+00L);
  parameter_vac_D[BB_DNA_5].push_back(3.06844728809923303e-03L);
  parameter_vac_D[BB_DNA_5].push_back(-6.35219244284120688e+00L);
  parameter_vac_D[BB_DNA_5].push_back(-1.56881257404500263e-01L);
  parameter_vac_D[BB_DNA_5].push_back(3.16384618874164847e+00L);
  parameter_vac_D[BB_DNA_5].push_back(1.30595667919389175e-01L);
  parameter_vac_D[BB_DNA_5].push_back(-6.67724163891789124e-01L);

  parameter_vac_D[BB_DNA_3].push_back(9.69699600000000572e+00L);
  parameter_vac_D[BB_DNA_3].push_back(1.55145876749480313e-02L);
  parameter_vac_D[BB_DNA_3].push_back(-5.57036019187169273e+00L);
  parameter_vac_D[BB_DNA_3].push_back(-4.33731828759800875e-01L);
  parameter_vac_D[BB_DNA_3].push_back(4.10775306553679265e+00L);
  parameter_vac_D[BB_DNA_3].push_back(-1.78182047129969989e+00L);
  parameter_vac_D[BB_DNA_3].push_back(1.47220269409681387e-01L);

  parameter_vac_D[BB_RNA].push_back(1.65486240000000180e+01L);
  parameter_vac_D[BB_RNA].push_back(-4.25570015320094527e-03L);
  parameter_vac_D[BB_RNA].push_back(-1.46119745810259474e+01L);
  parameter_vac_D[BB_RNA].push_back(-2.05066425697708743e+00L);
  parameter_vac_D[BB_RNA].push_back(1.54056277981109080e+01L);
  parameter_vac_D[BB_RNA].push_back(-8.90856038118559646e+00L);
  parameter_vac_D[BB_RNA].push_back(1.52685784436005623e+00L);

  parameter_vac_D[BB_RNA_5].push_back(2.24202250000000234e+01L);
  parameter_vac_D[BB_RNA_5].push_back(-4.80867588361739082e-02L);
  parameter_vac_D[BB_RNA_5].push_back(-2.87946447525131255e+01L);
  parameter_vac_D[BB_RNA_5].push_back(-8.02130292838312897e+00L);
  parameter_vac_D[BB_RNA_5].push_back(5.17282415916909741e+01L);
  parameter_vac_D[BB_RNA_5].push_back(-3.65422623919463661e+01L);
  parameter_vac_D[BB_RNA_5].push_back(7.91169007924006706e+00L);

  parameter_vac_D[BB_RNA_3].push_back(2.24202249999999950e+01L);
  parameter_vac_D[BB_RNA_3].push_back(-1.83160192789756648e-02L);
  parameter_vac_D[BB_RNA_3].push_back(-2.25933132604585794e+01L);
  parameter_vac_D[BB_RNA_3].push_back(-2.69265392146421867e+00L);
  parameter_vac_D[BB_RNA_3].push_back(2.19478055639960452e+01L);
  parameter_vac_D[BB_RNA_3].push_back(-1.13538144475120113e+01L);
  parameter_vac_D[BB_RNA_3].push_back(1.52157469089977515e+00L);

  parameter_vac_D[BASE_A].push_back(7.41493210000000147e+01L);
  parameter_vac_D[BASE_A].push_back(-9.26948884013536339e-02L);
  parameter_vac_D[BASE_A].push_back(-9.36582152522437354e+01L);
  parameter_vac_D[BASE_A].push_back(-9.86808000883561753e+00L);
  parameter_vac_D[BASE_A].push_back(8.68519271309908589e+01L);
  parameter_vac_D[BASE_A].push_back(-3.82487316567089835e+01L);
  parameter_vac_D[BASE_A].push_back(2.31426955127266654e+00L);

  parameter_vac_D[BASE_C].push_back(4.41693160000000091e+01L);
  parameter_vac_D[BASE_C].push_back(-5.96872315289382616e-02L);
  parameter_vac_D[BASE_C].push_back(-4.86903752489021215e+01L);
  parameter_vac_D[BASE_C].push_back(-6.51206545053571251e+00L);
  parameter_vac_D[BASE_C].push_back(5.09246950443542943e+01L);
  parameter_vac_D[BASE_C].push_back(-2.63020819550806380e+01L);
  parameter_vac_D[BASE_C].push_back(3.16068650785270355e+00L);

  parameter_vac_D[BASE_G].push_back(1.04693824000000006e+02L);
  parameter_vac_D[BASE_G].push_back(-3.60538233469545388e-01L);
  parameter_vac_D[BASE_G].push_back(-1.64950004819452090e+02L);
  parameter_vac_D[BASE_G].push_back(-3.81563702842411843e+01L);
  parameter_vac_D[BASE_G].push_back(2.46403278923737673e+02L);
  parameter_vac_D[BASE_G].push_back(-1.44469133565394344e+02L);
  parameter_vac_D[BASE_G].push_back(2.14573056023658530e+01L);

  parameter_vac_D[BASE_T].push_back(3.06472960000000043e+01L);
  parameter_vac_D[BASE_T].push_back(6.14216634102178471e-02L);
  parameter_vac_D[BASE_T].push_back(-1.15401904767535228e+01L);
  parameter_vac_D[BASE_T].push_back(7.40073671956418710e+00L);
  parameter_vac_D[BASE_T].push_back(-3.56285246109115974e+01L);
  parameter_vac_D[BASE_T].push_back(3.46219762481083961e+01L);
  parameter_vac_D[BASE_T].push_back(-9.29327584339893598e+00L);

  parameter_vac_D[BASE_U].push_back(3.15731609999999989e+01L);
  parameter_vac_D[BASE_U].push_back(7.73380131086397714e-03L);
  parameter_vac_D[BASE_U].push_back(-2.25874342890252962e+01L);
  parameter_vac_D[BASE_U].push_back(1.89460142185670727e-01L);
  parameter_vac_D[BASE_U].push_back(5.72526299665562455e+00L);
  parameter_vac_D[BASE_U].push_back(1.18955748283582885e+00L);
  parameter_vac_D[BASE_U].push_back(-1.17367914167791132e+00L);
}

// Fill, for every ION_* bead type, the SAXS vac/solv/mix terms across q, and the q=0 Iq0 values
// for the corresponding beads. For a one-atom bead vac=(f^a)^2, solv=(f^s)^2, mix=2 f^a f^s, so
// the existing runtime combination sqrt(|vac + rho^2 solv - rho mix|) reproduces |f^a - rho f^s|
// exactly, keeping rho a live SOLVDENS knob. q_list is in A^-1. This runs before the A^-1 ->
// nm^-1 conversion in the constructor.
void SAXS::getOnebeadIonparam_saxs(std::vector<std::vector<long double> > &FF_tmp_vac, std::vector<std::vector<long double> > &FF_tmp_mix, std::vector<std::vector<long double> > &FF_tmp_solv, std::vector<double> &iq0_vac, std::vector<double> &iq0_mix, std::vector<double> &iq0_solv) const {
  const unsigned numq = q_list.size();
  for(unsigned t=0; t<NIONS; ++t) {
    std::vector<double> a, b;
    double c, v, bN, m;
    getIonData(t, a, b, c, v, bN, m);
    const unsigned slot = obSlot(t);
    const double volr = std::pow(v, 2.0/3.0)/(4.*pi);
    for(unsigned k=0; k<numq; ++k) {
      const double q = q_list[k];
      const double s = q/(4.*pi);
      double fa = c;
      for(unsigned j=0; j<4; ++j) {
        fa += a[j]*std::exp(-b[j]*s*s);
      }
      const double fs = v*std::exp(-volr*q*q);
      FF_tmp_vac[k][slot]  = static_cast<long double>(fa*fa);
      FF_tmp_solv[k][slot] = static_cast<long double>(fs*fs);
      FF_tmp_mix[k][slot]  = static_cast<long double>(2.*fa*fs);
    }
    // q=0 forward values (exp(0)=1): f^a(0) = sum(a)+c, f^s(0) = v
    double fa0 = c;
    for(unsigned j=0; j<4; ++j) {
      fa0 += a[j];
    }
    const double fs0 = v;
    for(unsigned i=0; i<nres; ++i) {
      if(atoi[i]==slot) {
        iq0_vac[i]  = fa0*fa0;
        iq0_solv[i] = fs0*fs0;
        iq0_mix[i]  = 2.*fa0*fs0;
      }
    }
  }
}

// SANS analogue. The neutron amplitude b is real and q-independent, so vac = b^2 (constant)
// and mix = 2 b f^s; the solvent term f^s depends only on the volume and is shared with SAXS.
// Ions have no exchangeable hydrogens, so the deuterated terms equal the hydrogenated ones
// (vac_D = vac_H, mix_D = mix_H).
void SAXS::getOnebeadIonparam_sans(std::vector<std::vector<long double> > &FF_tmp_vac_H, std::vector<std::vector<long double> > &FF_tmp_mix_H, std::vector<std::vector<long double> > &FF_tmp_solv_H, std::vector<std::vector<long double> > &FF_tmp_vac_D, std::vector<std::vector<long double> > &FF_tmp_mix_D, std::vector<double> &iq0_vac_H, std::vector<double> &iq0_mix_H, std::vector<double> &iq0_solv_H, std::vector<double> &iq0_vac_D, std::vector<double> &iq0_mix_D) const {
  const unsigned numq = q_list.size();
  for(unsigned t=0; t<NIONS; ++t) {
    std::vector<double> a, b;
    double c, v, bN, m;
    getIonData(t, a, b, c, v, bN, m);
    const unsigned slot = obSlot(t);
    const double volr = std::pow(v, 2.0/3.0)/(4.*pi);
    for(unsigned k=0; k<numq; ++k) {
      const double q = q_list[k];
      const double fs = v*std::exp(-volr*q*q);
      FF_tmp_vac_H[k][slot] = static_cast<long double>(bN*bN);
      FF_tmp_vac_D[k][slot] = static_cast<long double>(bN*bN);
      FF_tmp_solv_H[k][slot] = static_cast<long double>(fs*fs);
      FF_tmp_mix_H[k][slot] = static_cast<long double>(2.*bN*fs);
      FF_tmp_mix_D[k][slot] = static_cast<long double>(2.*bN*fs);
    }
    const double fs0 = v;
    for(unsigned i=0; i<nres; ++i) {
      if(atoi[i]==slot) {
        iq0_vac_H[i] = bN*bN;
        iq0_vac_D[i] = bN*bN;
        iq0_solv_H[i] = fs0*fs0;
        iq0_mix_H[i] = 2.*bN*fs0;
        iq0_mix_D[i] = 2.*bN*fs0;
      }
    }
  }
}

}//namespace isdb
}//namespace PLMD
