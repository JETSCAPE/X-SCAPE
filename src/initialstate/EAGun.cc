/*******************************************************************************
 * Copyright (c) The JETSCAPE Collaboration, 2018
 *
 * Modular, task-based framework for simulating all aspects of heavy-ion collisions
 *
 * For the list of contributors see AUTHORS.
 *
 * Report issues at https://github.com/JETSCAPE/JETSCAPE/issues
 *
 * or via email to bugs.jetscape@gmail.com
 *
 * Distributed under the GNU General Public License 3.0 (GPLv3 or later).
 * See COPYING for details.
 ******************************************************************************/

// Create a pythia collision at a specified point and return the two inital hard partons

#include "EAGun.h"
#include "Matter.h"
#include <sstream>
#include <iostream>
#include <fstream>
#define MAGENTA "\033[35m"

using namespace std;

// Register the module with the base class
RegisterJetScapeModule<EAGun> EAGun::reg("EAGun");

EAGun::~EAGun() { VERBOSE(8); }

void mySettingsParm(Pythia8::Pythia& py, std::string s, double val) {
    stringstream pys(stringstream::app | stringstream::in | stringstream::out);
    pys << s << " = " << val;
    cout << "+" << pys.str() << "+" << endl;
    py.readString(pys.str());
}
void mySettingsParm(Pythia8::Pythia& py, std::string s, int val) {
    stringstream pys(stringstream::app | stringstream::in | stringstream::out);
    pys << s << " = " << val;
    py.readString(pys.str());
    cout << "-" << pys.str() << "-" << endl;
}

double EAGun::SigmaBin(int i) {
    if (nTried[i] == 0) { return 0.; }
    return pythia_vec[i]->info.sigmaGen() * double(nAcc[i])/double(nTried[i]);
}

double EAGun::SigmaBinErr(int i) {
    if (nAcc[i] == 0) { return 0.; }
    double eff = double(nAcc[i])/double(nTried[i]); // prob of acceptance
    double rel2 = (1.-eff) / (eff*nTried[i]); // binomial error
    double sg = pythia_vec[i]->info.sigmaGen();
    if (sg>0.) rel2 += pow(pythia_vec[i]->info.sigmaErr()/sg, 2); // pythias error
    return SigmaBin(i)*sqrt(rel2);
}

void EAGun::ConfigurePythia(Pythia8::Pythia& py, int idA, unsigned int seed) {
    // Show initialization at INFO level
    py.readString("Init:showProcesses = off");
    py.readString("Init:showChangedSettings = off");
    py.readString("Init:showMultipartonInteractions = off");
    py.readString("Init:showChangedParticleData = off");

    if (JetScapeLogger::Instance()->GetInfo()) {
        py.readString("Init:showProcesses = on");
        py.readString("Init:showChangedSettings = on");
        py.readString("Init:showMultipartonInteractions = on");
        py.readString("Init:showChangedParticleData = on");
    }

    // No event record printout.
    py.readString("Print:quiet = on");
    py.readString("Next:numberShowInfo = 0");
    py.readString("Next:numberShowProcess = 0");
    py.readString("Next:numberShowEvent = 0");
    
    // other Pythia settings
    py.readString("HadronLevel:Decay = off");
    py.readString("HadronLevel:all = off");
    if (FSR_on) py.readString("PartonLevel:FSR = on");
    else py.readString("PartonLevel:FSR = off");
    py.readString("PartonLevel:ISR = off");

    //rng
    py.readString("Random:setSeed = on");
    stringstream numbi(stringstream::app | stringstream::in | stringstream::out);
    numbi << "Random:seed = " << seed;
    py.readString(numbi.str());

    //intrinsic kt
    double ktsigma = 0.865;
    py.readString("BeamRemnants:primordialKT = on");
    // py.settings.parm("BeamRemnants:primordialKTsoft", ktsigma);
    // py.settings.parm("BeamRemnants:primordialKThard", ktsigma);
    // py.settings.parm("BeamRemnants:halfMassForKT", 0);
    // py.settings.parm("BeamRemnants:reducedKTatHighY", 0);
    // py.settings.parm("BeamRemnants:primordialKTremnant", ktsigma);
    mySettingsParm(py,"BeamRemnants:primordialKTsoft", ktsigma);
    mySettingsParm(py,"BeamRemnants:primordialKThard", ktsigma);
    mySettingsParm(py,"BeamRemnants:halfMassForKT", 0);
    mySettingsParm(py,"BeamRemnants:reducedKTatHighY", 0);
    mySettingsParm(py,"BeamRemnants:primordialKTremnant", ktsigma);

    // beam setup
    // readString("Beams:frameType = 2");
    // settings.parm("Beams:eA", 0.);
    // settings.parm("Beams:eB", eElectron);

    //find the boost to use
    double targetMass;
    if (idA==0) { targetMass=0.938; }
    else { targetMass=0.940; }

    Pythia8::Vec4 eIn = Pythia8::Vec4(0., 0., eElectron, eElectron);
    Pythia8::Vec4 PIn = Pythia8::Vec4(0., 0., 0., targetMass);
    Pythia8::RotBstMatrix cmBoost = Pythia8::toCMframe(eIn, PIn);
    // cmboost_vec.push_back(cmBoost);

    //now get the pmus
    eIn.rotbst(cmBoost);
    PIn.rotbst(cmBoost);

    //we can use frameType=1 probably but this is more robust

    py.readString("Beams:frameType = 3");
    cout << "SETTING TARGET PID " << idA << endl;
    mySettingsParm(py,"Beams:idA", idA);

    mySettingsParm(py,"Beams:eA", PIn.e());
    mySettingsParm(py,"Beams:pxA", PIn.px());
    mySettingsParm(py,"Beams:pyA", PIn.py());
    mySettingsParm(py,"Beams:pzA", PIn.pz());

    mySettingsParm(py,"Beams:eB", eIn.e());
    mySettingsParm(py,"Beams:pxB", eIn.px());
    mySettingsParm(py,"Beams:pyB", eIn.py());
    mySettingsParm(py,"Beams:pzB", eIn.pz());


    // py.readString("Beams:frameType = 3");
    // cout << "SETTING TARGET PID " << idA << endl;
    // mySettingsParm(py,"Beams:idA", idA);
    // mySettingsParm(py,"Beams:pzA", 0.);
    // mySettingsParm(py,"Beams:pzB", eElectron);


    // readString("Beams:allowMomentumSpread = off");
    // settings.parm("Beams:sigmaPxA", 0.);
    // settings.parm("Beams:sigmaPyA", 0.);
    // settings.parm("Beams:sigmaPzA", 0.);
    // settings.parm("Beams:maxDevA", 0.);

    // BeamB = electron
    if (use_positron) {
        py.readString("Beams:idB = -11");
        JSINFO << "Running with positron beam.";
    }
    else { py.readString("Beams:idB = 11"); }

    if (photoproduction) {
        py.readString("PDF:lepton2gamma = on");
        py.readString("PhotonParton:all = on");
        py.readString("Photon:Q2max = 1.0");
        py.readString("Photon:ProcessType = 0");
        py.readString("SoftQCD:nonDiffractive = on");
    }
    else {
        // Set up DIS process within some phase space.
        // Neutral current (with gamma/Z interference).
        py.readString("WeakBosonExchange:ff2ff(t:gmZ) = on");
        // Uncomment to allow charged current.
        // readString("WeakBosonExchange:ff2ff(t:W) = on");

        // Phase-space cut: minimal Q2 of process.
        mySettingsParm(py,"PhaseSpace:Q2Min", Q2min);
        // mySettingsParm(py,"PhaseSpace:Q2Max", Q2max); //this setting does not exist

        // Set dipole recoil on. Necessary for DIS + shower.
        py.readString("SpaceShower:dipoleRecoil = on");

        // Allow emissions up to the kinematical limit,
        // since rate known to match well to matrix elements everywhere.
        py.readString("SpaceShower:pTmaxMatch = 2");

        // QED radiation off lepton not handled yet by the new procedure.
        py.readString("TimeShower:QEDshowerByL = off");
        //readString("PartonShowers:model = 1");
        //readString("TimeShower:pTmaxMatch = 1");

        //special PDF
        py.readString("PDF:lepton = off");
        py.readString("PDF:useHard = on");
        //readString("PDF:pHardSet = LHAPDF6:PDF4LHC21_40"); //for special PDF setting
    }

    stringstream lines;
    std::string s;
    lines << GetXMLElementText({"Hard", "EAGun", "LinesToRead"}, false);
    int i = 0;
    while (std::getline(lines, s, '\n')) {
        if (s.find_first_not_of(" \t\v\f\r") == s.npos) continue; // skip empty lines
        VERBOSE(7) << "Also reading in: " << s;
        py.readString(s);
    }
}

void EAGun::InitTask() {
    JSDEBUG << "Initialize EAGun";
    VERBOSE(8);

    crossSection = 0.;

    // For parsing text
    stringstream numbf(stringstream::app | stringstream::in | stringstream::out);
    numbf.setf(ios::fixed, ios::floatfield);
    numbf.setf(ios::showpoint);
    numbf.precision(1);

    std::string s = GetXMLElementText({"Hard", "EAGun", "name"});
    SetId(s);

    // Initialize random number distribution
    ZeroOneDistribution = uniform_real_distribution<double>{0.0, 1.0};

    //for p/n sampling
    targZ = GetXMLElementDouble({"Hard", "EAGun", "targetZ"});
    targA = GetXMLElementDouble({"Hard", "EAGun", "targetA"});

    // initial kinematics
    eElectron = GetXMLElementDouble({"Hard", "EAGun", "electron_energy"});
    eProton = GetXMLElementDouble({"Hard", "EAGun", "proton_energy"});
    use_positron = GetXMLElementInt({"Hard", "EAGun", "use_positron"});
    photoproduction = GetXMLElementInt({"Hard", "EAGun", "photoproduction"});
    // breitVir = GetXMLElementInt({"Hard", "EAGun", "breit_vir"});
    // Q2pow = GetXMLElementDouble({"Hard", "EAGun", "Q2_pow"});
    // Q2factor = GetXMLElementDouble({"Hard", "EAGun", "Q2_factor"});
    initial_virtuality_pT = GetXMLElementInt({"Eloss", "eMatter", "initial_virtuality_pT"});

    // DIS parameters
    // kinematic cuts
    usesetQ2 = GetXMLElementInt({"Hard", "EAGun", "usesetQ2"});
    if (usesetQ2) {
        Q2 = GetXMLElementDouble({"Hard", "EAGun", "Q2"});
        Q2min = Q2-0.01;
        Q2max = Q2+0.01;
    }
    else {
        Q2min = GetXMLElementDouble({"Hard", "EAGun", "Q2min"});
        Q2max = GetXMLElementDouble({"Hard", "EAGun", "Q2max"});
    }

    usesetnu = GetXMLElementInt({"Hard", "EAGun", "usesetnu"});
    if (usesetnu) {
        nu = GetXMLElementDouble({"Hard", "EAGun", "nu"});
        numin = nu-0.1;
        numax = nu+0.1;
    }
    else {
        numin = GetXMLElementDouble({"Hard", "EAGun", "numin"});
        numax = GetXMLElementDouble({"Hard", "EAGun", "numax"});
    }

    W2min = GetXMLElementDouble({"Hard", "EAGun", "W2min"});
    W2max = GetXMLElementDouble({"Hard", "EAGun", "W2max"});
    xmin = GetXMLElementDouble({"Hard", "EAGun", "xmin"});
    xmax = GetXMLElementDouble({"Hard", "EAGun", "xmax"});
    ymin = GetXMLElementDouble({"Hard", "EAGun", "ymin"});
    ymax = GetXMLElementDouble({"Hard", "EAGun", "ymax"});

    // SC: read flag for FSR
    FSR_on = GetXMLElementInt({"Hard", "EAGun", "FSR_on"});

    JSINFO << MAGENTA << "EA Gun with FSR_on: " << FSR_on;

    // readString("Random:setSeed = on");
    // readString("Random:seed = 0");
    
    // random seed
    // xml limits us to unsigned int :-/ -- but so does 32 bits Mersenne Twist
    tinyxml2::XMLElement *RandomXmlDescription = GetXMLElement({"Random"});
    unsigned int seed = 0;
    if (RandomXmlDescription) {
        tinyxml2::XMLElement *xmle = RandomXmlDescription->FirstChildElement("seed");
        if (!xmle) throw runtime_error("Cannot parse xml");
        xmle->QueryUnsignedText(&seed);
    } 
    else { JSWARN << "No <Random> element found in xml, seeding to 0"; }
    JSINFO << BOLDYELLOW << "Seeding pythia to " << seed;

    //Reading vir_factor from xml for MATTER
    vir_factor = GetXMLElementDouble({"Eloss", "eMatter", "vir_factor"});
    softMomentumCutoff = GetXMLElementDouble({"Hard", "EAGun", "softMomentumCutoff"});
    if(vir_factor < rounding_error) {
        JSWARN << "vir_factor should not be zero or negative";
        exit(1);
    }

    for (int ipy=0; ipy<2; ipy++) { //proton then neutron
        auto py = std::make_unique<Pythia8::Pythia>("", false);
        switch (ipy) {
            case 0:
                ConfigurePythia(*py, 2212, seed); break;
            case 1:
                ConfigurePythia(*py, 2112, seed+1); break;
            default:
                JSWARN << "unknown pythia idA";
                exit(1);
                break;
        }

        if (!py->init()) {
            throw std::runtime_error("Pythia init() failed.");
        }
        pythia_vec.push_back(std::move(py));
    }


    // And initialize
    // if (!init()) { // Pythia>8.1
    //     throw runtime_error("Pythia init() failed.");
    // }
    // isFirstEvent = true;

    std::ofstream sigma_printer;
    sigma_printer.open(printer, std::ios::trunc);
}

void EAGun::ExecuteTask() {
    VERBOSE(1) << "Run Hard Process : " << GetId() << " ...";
    VERBOSE(8) << "Current Event #" << GetCurrentEvent();

    ini->ResetNucTracking();

    int pythiaindex;
    int nucleonIdx = (int)( targA * ZeroOneDistribution(*GetMt19937Generator()) );
    // if (ZeroOneDistribution(*GetMt19937Generator()) < ((double) targZ)/((double) targA)) { //hit proton
    //     cout << "PROTON!!!!" << endl;
    //     // readString("Beams:idA = 2212");
    //     pythiaindex = 0;
    // }
    // else {
    //     cout << "NEUTRON!!!!" << endl;
    //     // readString("Beams:idA = 2112");
    //     pythiaindex = 1;
    // }
    int nucleonPid = ini->GetNucleonPid(nucleonIdx);
    cout << "EAGUN PICKING NUCLEON " << nucleonIdx << " PID IS " << nucleonPid << endl;
    if (nucleonPid == 2212) { //hit proton
        cout << "PROTON!!!!" << endl;
        pythiaindex = 0;
    }
    else {
        cout << "NEUTRON!!!!" << endl;
        pythiaindex = 1;
    }

    // cout << pythiaindex << endl;
    Pythia8::Pythia& py = *pythia_vec[pythiaindex];
    // Pythia8::RotBstMatrix cmBoost = cmboost_vec[pythiaindex];

    // py.settings.listAll();

    // settings.listChanged();
    // if (!init()) { // Pythia>8.1
    //     throw runtime_error("Pythia init() failed.");
    // }

    // if (!isFirstEvent) { //load rng state
    //     rndm.setState(randState); 
    // }

    bool flag62 = false;
    vector<Pythia8::Particle> p62;
    vector<Pythia8::Particle> p63;

    // sort by pt
    struct greater_than_pt {
        inline bool operator()(const Pythia8::Particle &p1,
                               const Pythia8::Particle &p2) {
            return (p1.pT() > p2.pT());
        }
    };

    Pythia8::Vec4 pProton, peIn, peOut, pPhoton, pProtonNoz, pStruck;
    Pythia8::RotBstMatrix fixedtargBoost, polarRot;
    // Pythia8::Vec4 tmp1,tmp2,tmp3,tmp4;
    double tmpnu, W2, x, y;

    do {
        //go cm frame
        // cout<<"ALLPART"<<endl;
        // for (int ii=0; ii<py.event.size(); ii++) {
        //     cout << py.event[ii].e() << endl;
        // }
        // cout<<"DONE"<<endl;

        bool check = py.next();
        if (check==false) continue;
        nTried[pythiaindex]++;

        // getting scattered electron index
        int elecID = 6;
        if (photoproduction) {
            for (int iElec=0; iElec<py.event.size(); iElec++) {
                if (abs(py.event[iElec].id()) == 11 and py.event[iElec].status() == 23) { elecID = iElec; }
            }
        }

        pProton = py.event[1].p();
        peIn    = py.event[2].p();
        // cout << "PROTON " << pProton.e() << " " << pProton.px() << " " << pProton.py() << " " << pProton.pz() << endl;
        // cout << "ELECTRON " << peIn.e() << " " << peIn.px() << " " << peIn.py() << " " << peIn.pz() << endl;
        peOut   = py.event[6].p();
        pPhoton = peIn - peOut;
        pStruck = py.event[3].p();

        // nu, Q2, W2, Bjorken x, y
        tmpnu = pPhoton.eInFrame(pProton);
        tmpQ2 = - pPhoton.m2Calc();
        W2 = (pProton + pPhoton).m2Calc();
        x  = tmpQ2 / (2. * pProton * pPhoton);
        y  = (pProton * pPhoton) / (pProton * peIn);

        // kinematic cuts
        if(x < xmin or x > xmax) continue;
        if(y < ymin or y > ymax) continue;
        if(tmpQ2 < Q2min or tmpQ2 > Q2max) continue;
        if(W2 < W2min or W2 > W2max) continue;
        if(tmpnu < numin or tmpnu > numax) continue;
        nKin[pythiaindex]++;

        // cout << endl;
        // cout << "BEFORE ROTATION" << endl;
        // cout << "incoming p: " << pProton[0] << " " << pProton[1] << " " << pProton[2] << " " << pProton[3] << " MAG " << pow( pow(pProton[1],2.) + pow(pProton[2],2.) + pow(pProton[3],2.), 0.5) << endl;
        // cout << "incoming e: " << peIn[0] << " " << peIn[1] << " " << peIn[2] << " " << peIn[3] << " tan " << sqrt(pow(peIn[1],2.)+pow(peIn[2],2.))/peIn[3] << " MAG " << pow( pow(peIn[1],2.) + pow(peIn[2],2.) + pow(peIn[3],2.), 0.5) << endl;
        // cout << "outgoing e: " << peOut[0] << " " << peOut[1] << " " << peOut[2] << " " << peOut[3] << " tan " << sqrt(pow(peIn[1],2.)+pow(peIn[2],2.))/peOut[3] << " MAG " << pow( pow(peOut[1],2.) + pow(peOut[2],2.) + pow(peOut[3],2.), 0.5) << endl;
        // cout << "photon    : " << pPhoton[0] << " " << pPhoton[1] << " " << pPhoton[2] << " " << pPhoton[3] << " MAG " << pow( pow(pPhoton[1],2.) + pow(pPhoton[2],2.) + pow(pPhoton[3],2.), 0.5) << endl;
        // cout << "incoming q: " << pStruck[0] << " " << pStruck[1] << " " << pStruck[2] << " " << pStruck[3] << " MAG " << pow( pow(pStruck[1],2.) + pow(pStruck[2],2.) + pow(pStruck[3],2.), 0.5) << endl;

        // tmp1 = pStruck;

        //boost to proton rest frame
        //...except pythia gives it small nonzero pz that we should keep
        pProtonNoz = py.event[1].p();
        pProtonNoz.pz(0.);

        // fixedtargBoost = Pythia8::toCMframe(pProtonNoz, pPhoton, peIn);
        fixedtargBoost = Pythia8::toCMframe(pProton, pPhoton, peIn);
        pProton.rotbst(fixedtargBoost);
        peIn.rotbst(fixedtargBoost);
        peOut.rotbst(fixedtargBoost);
        pPhoton.rotbst(fixedtargBoost);
        pStruck.rotbst(fixedtargBoost);

        // cout << "AFTER ROTATING" << endl;
        // cout << "incoming p: " << pProton[0] << " " << pProton[1] << " " << pProton[2] << " " << pProton[3] << " MAG " << pow( pow(pProton[1],2.) + pow(pProton[2],2.) + pow(pProton[3],2.), 0.5) << endl;
        // cout << "incoming e: " << peIn[0] << " " << peIn[1] << " " << peIn[2] << " " << peIn[3] << " tan " << sqrt(pow(peIn[1],2.)+pow(peIn[2],2.))/peIn[3] << " MAG " << pow( pow(peIn[1],2.) + pow(peIn[2],2.) + pow(peIn[3],2.), 0.5) << endl;
        // cout << "outgoing e: " << peOut[0] << " " << peOut[1] << " " << peOut[2] << " " << peOut[3] << " tan " << sqrt(pow(peIn[1],2.)+pow(peIn[2],2.))/peOut[3] << " MAG " << pow( pow(peOut[1],2.) + pow(peOut[2],2.) + pow(peOut[3],2.), 0.5) << endl;
        // cout << "photon    : " << pPhoton[0] << " " << pPhoton[1] << " " << pPhoton[2] << " " << pPhoton[3] << " MAG " << pow( pow(pPhoton[1],2.) + pow(pPhoton[2],2.) + pow(pPhoton[3],2.), 0.5) << endl;
        // cout << "incoming q: " << pStruck[0] << " " << pStruck[1] << " " << pStruck[2] << " " << pStruck[3] << " MAG " << pow( pow(pStruck[1],2.) + pow(pStruck[2],2.) + pow(pStruck[3],2.), 0.5) << endl;
        // cout << endl;
        
        // ofstream fout_incomingparton;
        // fout_incomingparton.open("fout_incomingparton.txt", std::ios_base::app);
        // fout_incomingparton << pStruck[0] << " " << pStruck[1] << " " << pStruck[2] << " " << pStruck[3] << endl;

        // tmp2 = pStruck;

        // polarRot.reset();
        polarRot.rot(0., 2.*M_PI*ZeroOneDistribution(*GetMt19937Generator()));
        pProton.rotbst(polarRot);
        peIn.rotbst(polarRot);
        peOut.rotbst(polarRot);
        pPhoton.rotbst(polarRot);
        pStruck.rotbst(polarRot);

        // cout << "AFTER ROTATING" << endl;
        // cout << "incoming p: " << pProton[0] << " " << pProton[1] << " " << pProton[2] << " " << pProton[3] << " MAG " << pow( pow(pProton[1],2.) + pow(pProton[2],2.) + pow(pProton[3],2.), 0.5) << endl;
        // cout << "incoming e: " << peIn[0] << " " << peIn[1] << " " << peIn[2] << " " << peIn[3] << " tan " << sqrt(pow(peIn[1],2.)+pow(peIn[2],2.))/peIn[3] << " MAG " << pow( pow(peIn[1],2.) + pow(peIn[2],2.) + pow(peIn[3],2.), 0.5) << endl;
        // cout << "outgoing e: " << peOut[0] << " " << peOut[1] << " " << peOut[2] << " " << peOut[3] << " tan " << sqrt(pow(peIn[1],2.)+pow(peIn[2],2.))/peOut[3] << " MAG " << pow( pow(peOut[1],2.) + pow(peOut[2],2.) + pow(peOut[3],2.), 0.5) << endl;
        // cout << "photon    : " << pPhoton[0] << " " << pPhoton[1] << " " << pPhoton[2] << " " << pPhoton[3] << " MAG " << pow( pow(pPhoton[1],2.) + pow(pPhoton[2],2.) + pow(pPhoton[3],2.), 0.5) << endl;
        // cout << "incoming q: " << pStruck[0] << " " << pStruck[1] << " " << pStruck[2] << " " << pStruck[3] << " MAG " << pow( pow(pStruck[1],2.) + pow(pStruck[2],2.) + pow(pStruck[3],2.), 0.5) << endl;
        // cout << endl;

        // tmp3 = pStruck;

        p62.clear();
        p63.clear();

        if (!printer.empty()) {
            ofstream sigma_printer;
            sigma_printer.open(printer, std::ios::out | std::ios::app);

            sigma_printer << "sigma = " << py.info.sigmaGen() << " Err =  " << py.info.sigmaErr() << endl ;
            //sigma_printer.close();

            // JSINFO << BOLDYELLOW << " sigma = " << GetSigmaGen() << " sigma err = " << GetSigmaErr() << " printer = " << printer << " is " << sigma_printer.is_open() ;
        }
        // pTarr[0]=0.0; pTarr[1]=0.0;
        // pindexarr[0]=0; pindexarr[1]=0;

        //get the struck parton
        for (int parid = 0; parid < py.event.size(); parid++) {
            if (parid < 3) continue; // 0, 1, 2: total event and beams
            Pythia8::Particle &particle = py.event[parid];

            // if (particle.status() == 62) { cout << "62 is " << particle.id() << endl; }

            //skipping everything decayed
            if (!particle.isFinal()) continue;

            //catching scattered electron and beam remnants
            // note: NOT ADDED YET! we add after event is accepted and we move to target rest frame
            if (particle.isHadron() or particle.isLepton()) continue;

            if (!FSR_on) {
                // only accept gluons and quarks
                // Also accept Gammas to put into the hadron's list
                if (fabs(particle.id()) > 5 && (particle.id() != 21 && particle.id() != 22)) continue;

                // reject rare cases of very soft particles that don't have enough e to get reasonable virtuality
                if (initial_virtuality_pT && (particle.pT() < softMomentumCutoff)) {
                    // this cutoff was 1.0/sqrt(vir_factor) in versions < 3.6
                    continue;
                } 
                else if (!initial_virtuality_pT && (particle.pAbs() < softMomentumCutoff)) continue;
            }
            else { // FSR_on true: use Pythia vacuum shower instead of MATTER
                // only accept gluons and quarks
                // Also accept Gammas to put into the hadron's list
                if (fabs(particle.id()) > 5 && (particle.id() != 21 && particle.id() != 22)) continue;
            }

            p62.push_back(particle);
        }

        // if you want at least 2
        // if (p62.size() < 2) continue;
        if (p62.size() < 1) continue;
        nAcc[pythiaindex]++;

        //now that we have a good struck parton
        //take all of the associated remnants
        for (int parid = 0; parid < py.event.size(); parid++) {
            if (parid < 3) continue; // 0, 1, 2: total event and beams
            Pythia8::Particle &particle = py.event[parid];

            if (particle.status() != 63) continue;

            p63.push_back(particle);
        }


        // Now have all candidates, sort them by pt
        // sort(p62.begin(), p62.end(), greater_than_pt());
        // check...
        // for (auto& p : p62 ) cout << p.pT() << endl;

        // event.list();
        // for (auto& p : p62 ) cout << "62 " << p.pz() << endl;
        // for (auto& p : p63 ) cout << "63 " << p.pz() << endl;

        flag62 = true;
        cout << "DIS Q2;NU " << tmpQ2 << " " << tmpnu << endl;

        // int found61already = 0;
        // int numremn = 0;
        // int remni = 0;

        // for (int parid = 0; parid < event.size(); parid++) {
        //     Pythia8::Particle &particle = event[parid];
        //     if (particle.status() == -61) {
        //         if (found61already == 1) { cout << "ALREADY DID A -61 HERE" << endl; exit(-2); }
        //         Pythia8::Vec4 pmed = particle.p();

        //         ofstream foutx1;
        //         foutx1.open("fullrot-qmed1-v4-19.txt", std::ios_base::app);
        //         foutx1 << pmed[1] << " " << pmed[2] << " " << pmed[3] << endl;

        //         pmed.rotbst(fixedtargBoost);

        //         ofstream foutx2;
        //         foutx2.open("fullrot-qmed2-v4-19.txt", std::ios_base::app);
        //         foutx2 << pmed[1] << " " << pmed[2] << " " << pmed[3] << endl;

        //         pmed.rotbst(polarRot);

        //         ofstream foutx3;
        //         foutx3.open("fullrot-qmed3-v4-19.txt", std::ios_base::app);
        //         foutx3 << pmed[1] << " " << pmed[2] << " " << pmed[3] << endl;

        //         found61already = 1;
        //     }
        //     if (particle.status() == 63) { numremn++; remni=parid; }
        // }
        // if (numremn==1) {
        //     Pythia8::Particle &particle = event[remni];
        //     Pythia8::Vec4 pmed = particle.p();

        //     ofstream foutx1;
        //     foutx1.open("fullrot-remn1-v4-19.txt", std::ios_base::app);
        //     foutx1 << pmed[1] << " " << pmed[2] << " " << pmed[3] << endl;

        //     pmed.rotbst(fixedtargBoost);

        //     ofstream foutx2;
        //     foutx2.open("fullrot-remn2-v4-19.txt", std::ios_base::app);
        //     foutx2 << pmed[1] << " " << pmed[2] << " " << pmed[3] << endl;

        //     pmed.rotbst(polarRot);

        //     ofstream foutx3;
        //     foutx3.open("fullrot-remn3-v4-19.txt", std::ios_base::app);
        //     foutx3 << pmed[1] << " " << pmed[2] << " " << pmed[3] << endl;
        // }
    } while (!flag62);

    // weighted p/n cross sections
    crossSection = (targZ * SigmaBin(0) + (targA - targZ) * SigmaBin(1)) / targA;
    // p/n errors add in quadrature
    crossSectionErr = sqrt(pow(targZ*SigmaBinErr(0), 2.) + pow((targA-targZ)*SigmaBinErr(1), 2.)) / targA;
    weight = 1.;

    // ofstream fout1;
    // fout1.open("fullrot-qin1-v4-19.txt", std::ios_base::app);
    // fout1 << tmp1[1] << " " << tmp1[2] << " " << tmp1[3] << endl;

    // ofstream fout2;
    // fout2.open("fullrot-qin2-v4-19.txt", std::ios_base::app);
    // fout2 << tmp2[1] << " " << tmp2[2] << " " << tmp2[3] << endl;

    // ofstream fout3;
    // fout3.open("fullrot-qin3-v4-19.txt", std::ios_base::app);
    // fout3 << tmp3[1] << " " << tmp3[2] << " " << tmp3[3] << endl;

    // event passing kinematical cuts has been generated
    // identify where it occurred
    double xLoc[4];
    if (!ini) {
        VERBOSE(1) << "No initial state module, setting the starting location to "
                      "0. Make sure to add e.g. 3DGlauber before EAGun.";
        for (int i=0; i<4; i++) { xLoc[i] = 0.; }
    } 
    else {
        // nucleonPositions = ini->GetTargetNucleonPositions();
        // int randInd = (int)( ZeroOneDistribution(*GetMt19937Generator()) * nucleonPositions.size() );
        // for (int i=0; i<4; i++) { xLoc[i] = nucleonPositions[randInd][i]; }
        xLoc[0] = 0.;
        std::vector<std::array<double, 4>> nucPos = ini->GetTargetNucleonPositions();
        for (int i=1; i<4; i++) { xLoc[i] = nucPos[nucleonIdx][i]; }
        ini->SetNucleonUsed(nucleonIdx, 1);
        cout << "EAGUN: USING NUCLEON " << nucleonIdx << " AT T=" << xLoc[0] << " POS " << xLoc[1] << " " << xLoc[2] << " " << xLoc[3] << endl;
    }

    // boosted+rotated outgoing electron kept out of the hadron list
    eOutRest = peOut;

    // other final-state hadrons of the accepted event in the target rest frame
    for (int i=3; i<py.event.size(); i++) {
        Pythia8::Particle &fp = py.event[i];
        if (!fp.isFinal() || !fp.isHadron()) continue; // exclude leptons
        if (fp.status() == 63) continue;               // remnants added in p63 loop
        Pythia8::Vec4 ph = fp.p();
        ph.rotbst(fixedtargBoost);
        ph.rotbst(polarRot);
        AddHadron(make_shared<Hadron>(0, fp.id(), 801,
                  FourVector(ph.px(), ph.py(), ph.pz(), ph.e()), xLoc));
    }

    // cout << "INITIAL COLLISION IS AT: " << xLoc[0] << " " << xLoc[1] << " " << xLoc[2] << " " << xLoc[3] << endl;

    // std::ofstream fdensity;
    // fdensity.open("nucdens_Xe.csv", std::ofstream::out | std::ios::trunc);
    // double NUCMINX = -5.0;
    // double NUCMAXX = 5.0;
    // double nucdx = 0.1;
    
    // double nucx = NUCMINX;
    // double nucy, nucz;
    // while (nucx<NUCMAXX) {
    //     nucy = NUCMINX;
    //     while (nucy<NUCMAXX) {
    //         nucz = NUCMINX;
    //         while (nucz<NUCMAXX) {
    //             fdensity << nucx << "," << nucy << "," << nucz << "," << ini->Get_target_nucleon_density_lab(0,nucx,nucy,nucz) << endl;
    //             nucz += nucdx;
    //         }
    //         nucy += nucdx;
    //     }
    //     nucx += nucdx;
    // }

    //debug: should only get one parton out
    if (p62.size()>1) { 
        cout << "SIZE IS " << p62.size() << endl;
        for (int np=0; np<p62.size(); np++) {
            Pythia8::Particle &particle = p62.at(np);
            cout << np << " Particle " << particle.id() << " E " << particle.e() << " MOM " << particle.px() << " " << particle.py() << " " << particle.pz() << endl;
        }
        // exit(-2);
    }

    Pythia8::Particle particle, remnant;
    Pythia8::Vec4 pPtn, pRmn;
    FourVector pParton, pRemnant;

    for (int np=0; np<p62.size(); np++) {
        particle = p62.at(np);

        pPtn = particle.p();
        pPtn.rotbst(fixedtargBoost);

        // ofstream fout4;
        // fout4.open("fullrot-qout1-v4-19.txt", std::ios_base::app);
        // fout4 << pPtn.px() << " " << pPtn.py() << " " << pPtn.pz() << endl;

        pPtn.rotbst(polarRot);
        pParton = FourVector(pPtn.px(), pPtn.py(), pPtn.pz(), pPtn.e());

        auto ptn = make_shared<Parton>(0, particle.id(), 0, pParton, xLoc);
        ptn->set_color(particle.col());
        ptn->set_anti_color(particle.acol());
        ptn->set_max_color(1000 * (np + 1));

        AddParton(ptn);

        double ppt = ptn->e()*ptn->e() - ptn->px()*ptn->px() - ptn->py()*ptn->py() - ptn->pz()*ptn->pz();
        cout << "Struck " << particle.id() << " " << particle.status() << " E " << ptn->e() << " MOM " << ptn->px() << " " << ptn->py() << " " << ptn->pz() << " virt " << ppt << " " << ptn->t() << endl;

        //log the momentum
        // ofstream ptout;
        // ptout.open("fullrot-qout2-v4-19.txt", std::ios_base::app);
        // ptout << pPtn.px() << " " << pPtn.py() << " " << pPtn.pz() << endl;
    }

    for (int np=0; np<p63.size(); np++) {
        remnant = p63.at(np);

        pRmn = remnant.p();
        // cout << "PREBOOSTREMN E " << pRmn.e() << " MOM " << pRmn.px() << " " << pRmn.py() << " " << pRmn.pz() << endl;
        
        pRmn.rotbst(fixedtargBoost);

        // cout << "POSTBOOSTREMN E " << pRmn.e() << " MOM " << pRmn.px() << " " << pRmn.py() << " " << pRmn.pz() << endl;

        // ofstream fout4;
        // fout4.open("fullrot-remnout1-v4-19.txt", std::ios_base::app);
        // fout4 << pRmn.px() << " " << pRmn.py() << " " << pRmn.pz() << endl;

        pRmn.rotbst(polarRot);
        pRemnant = FourVector(pRmn.px(), pRmn.py(), pRmn.pz(), pRmn.e());

        if (remnant.isHadron()) {
            auto rmn = make_shared<Hadron>(0, remnant.id(), 801, pRemnant, xLoc);

            AddHadron(rmn);
            cout << "Remnant Hadron " << remnant.id() << " " << remnant.status() << " E " << rmn->e() << " MOM " << rmn->px() << " " << rmn->py() << " " << rmn->pz() << endl;
        }
        else {
            auto rmn = make_shared<Parton>(0, remnant.id(), 1, pRemnant, xLoc);
            rmn->set_color(remnant.col());
            rmn->set_anti_color(remnant.acol());
            rmn->set_max_color(1000 * (np + 1));

            AddParton(rmn);
            cout << "Remnant Parton " << remnant.id() << " " << remnant.status() << " E " << rmn->e() << " MOM " << rmn->px() << " " << rmn->py() << " " << rmn->pz() << endl;
        }



        //log the momentum
        // ofstream ptout;
        // ptout.open("fullrot-remnout2-v4-19.txt", std::ios_base::app);
        // ptout << pRmn.px() << " " << pRmn.py() << " " << pRmn.pz() << endl;
    }

    // randState = rndm.getState();
    // isFirstEvent = false;

    // std::ofstream foutstream;
    // foutstream.open("pIntimestream.txt", std::ios_base::app);
    // foutstream << "--" << endl;
    
    VERBOSE(8) << GetNHardPartons();
}

void EAGun::FinishTask() {
    for (int i=0; i<2; i++) {
        cout << "EAGUN SIGMA " << (i==0 ? "p" : "n")
             << " sigmaGen " << pythia_vec[i]->info.sigmaGen()
             << " sigmaGenErr " << pythia_vec[i]->info.sigmaErr()
             << " nTried " << nTried[i] << " nKin " << nKin[i] << " nAcc " << nAcc[i]
             << " sigmaBin " << SigmaBin(i) << " +- " << SigmaBinErr(i) << " mb" << endl;
    }
    cout << "EAGUN SIGMA A Z " << targZ << " A " << targA
         << " sigmaBinPerNucleon " << crossSection << " +- " << crossSectionErr << " mb" << endl;
}