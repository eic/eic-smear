/**
   \file
   Defines the main TreeToHepMC function.

   \author    Kolja Kauder
   \date      2021-07-07
   \copyright 2021 Brookhaven National Lab
*/

#include <string>
#include <iostream>

#include <TString.h>
#include <TSystem.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TDatabasePDG.h>

#include "eicsmear/erhic/Forester.h"
#include "eicsmear/erhic/File.h"

#include "HepMC3/GenEvent.h"
#include "HepMC3/GenVertex.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenCrossSection.h"
#include "HepMC3/Attribute.h"
#include "HepMC3/Version.h"
#include "HepMC3/WriterAscii.h"
#include "HepMC3/WriterAsciiHepMC2.h"
#include "HepMC3/WriterRoot.h"
#include "HepMC3/WriterRootTree.h"

#include <map>
#include <vector>
#include <algorithm>
#include <limits>

using std::cout;
using std::cerr;
using std::endl;

using HepMC3::FourVector;
using HepMC3::GenRunInfo;
using HepMC3::GenEvent;
using HepMC3::GenParticle;
using HepMC3::GenParticlePtr;
using HepMC3::GenVertex;
using HepMC3::GenVertexPtr;
using HepMC3::GenCrossSection;
using HepMC3::GenCrossSectionPtr;

namespace {
  /**
     Rate-limits repeated warnings. Each kind of warning (identified by its key)
     is printed in full the first maxprint times, then suppressed.
     summary() reports how often each kind occurred.
     Usage: if ( warn("some problem") ) cerr << "details" << endl;
  */
  struct WarnCounter {
    std::map<std::string, Long64_t> counts;
    Long64_t maxprint = 3;
    bool operator()( const std::string& key ){
      auto n = ++counts[key];
      if ( n == maxprint + 1 ) cerr << "[" << key << "] further occurrences suppressed" << endl;
      return n <= maxprint;
    }
    void summary() const {
      if ( counts.empty() ) return;
      cerr << "Warning summary:" << endl;
      for ( const auto& kv : counts ) cerr << "  " << kv.first << ": " << kv.second << " times" << endl;
    }
  };
}

// see include/eicsmear/functions.h for declaration and default values

/**
   This function converts our tree format to HepMC3
   It would be better to skip the ROOT step, but that
   would require a lot of duplication and/or refactorization
*/
Long64_t TreeToHepMC(const std::string& inputFileName,
                     const std::string& outputDirName,
                     Long64_t maxEvent,
                     const erhic::HepMC_outtype outtype) {
  
  // Make sure this is a root file, 
  if ( !TString(inputFileName).EndsWith(".root", TString::kIgnoreCase) ){
    cerr << "Warning: " << inputFileName << " does not end with .root" << endl;
  }
  
  // Open the input file and get the Monte Carlo tree from it.
  // Complain and quit if we don't find the file or the tree.
  TFile inFile(inputFileName.c_str(), "READ");
  if (!inFile.IsOpen()) {
    std::cerr << "Unable to open " << inputFileName << std::endl;
  }  // if
  TTree* mcTree(NULL);
  // TODO: Extend to smeared trees
  inFile.GetObject("EICTree", mcTree);
  if (!mcTree) {
    std::cerr << "Unable to find EICTree in " << inputFileName << std::endl;
    return 1;
  }
  erhic::EventMC* inEvent(NULL);
  mcTree->SetBranchAddress("event",&inEvent);

  // Get generator name
  TClass* branchClass = TClass::GetClass(mcTree->GetBranch("event")->GetClassName());
  TString generatorname = branchClass->GetName();
  if (branchClass->InheritsFrom("erhic::EventDis")) {
    generatorname.ReplaceAll("erhic::Event","");
  } else {
    cerr << branchClass->GetName() << " is not supported." << endl;
    return -1;
  }  // if

  // BeAGLE is currently unfixable; using a kludge to salvage what we can
  bool beaglemode=false;
  if (branchClass->InheritsFrom("erhic::EventBeagle")) {
    cerr << "Warning: BeAGLE support is rudimentary. Can't fix mother-daughter structure." << endl;
    cerr << "         The intranuclear cascade is flattened, only displaced decays are kept." << endl;
    cerr << endl;
    beaglemode=true;
  }

  // Older Milou files need special treatment
  bool legacymilou=false;
  bool milouwarn=false; // Need to enter event loop to determine, but warn only once
  if (branchClass->InheritsFrom("erhic::EventMilou")) {
    legacymilou=true;
  }

  // Run info
  std::shared_ptr<GenRunInfo> run = std::make_shared<GenRunInfo>();
  struct GenRunInfo::ToolInfo generator={
    std::string(generatorname),
    std::string("unknown version"),
    std::string("Used generator")
  };
  run->tools().push_back(generator);
  // Can be used to save the name of the control card if known (not usually the case)
  // struct HepMC3::GenRunInfo::ToolInfo config={cardname,"1.0",std::string("Control cards")};

  // can be used for customized weight names
  // currently only DEMP uses weights, named "weight"
  // We'll need to catch that later but for here just use the default
  std::vector<std::string> wnames;
  if (!wnames.size()) wnames.push_back("default");
  run->set_weight_names(wnames);
  
  // cross-section et al are stored as special strings
  // We don't have incremental information, so attach the full info to the header.
  // Need to also use HepMC3::GenCrossSection for rivet
  // Christian Bierlich recommends just using the same for each event

  double crossSection = 1.0;
  double crossSectionError = 0.0;
  
  // The super set, not all generators supply all of these
  // could also record  accepted_events and attempted_events
  std::vector <string> RunAttributes = {"crossSection", "crossSectionError", "nEvents", "nTrials" };
  for ( auto att : RunAttributes ){
    TObjString* ObjString(nullptr);
    inFile.GetObject(att.c_str(), ObjString);
    if (ObjString) {
      double value = std::atof(ObjString->String());
      if ( att == "crossSection" ) {
        // crossSection is in microbarn! Converting to HepMC's pb standard
        value *=1e6;
        crossSection = value;
      }
      if ( att == "crossSectionError" ){
        // crossSection is in microbarn! Converting to HepMC's pb standard
        value *=1e6;
        crossSectionError = value;
      }
      cout << " Adding to the header: " << att << "  " << value << endl;
      run->add_attribute( att, std::make_shared<HepMC3::DoubleAttribute>( value )) ;
    }
  }

  // Construct the output from the input file name,
  // stripping any leading directory path via
  // use of the BaseName() method from TSystem.
  TString outName = gSystem->BaseName(inputFileName.c_str());
  // Replace the extension
  outName.Replace(outName.Last('.'), outName.Length(), "");
  outName.Append(".hepmc");

  TString outDir(outputDirName);
  if (!outDir.EndsWith("/")) outDir.Append('/');
  outName.Prepend(outDir);

  // Could also use a std::map<HepMC_outtype,std::shared_ptr<HepMC3::Writer> or somesuch
  // Open the output file.
  std::shared_ptr<HepMC3::Writer> file;
  switch ( outtype ) {
  case erhic::HepMC_outtype::HepMC2 :
    file = std::make_shared<HepMC3::WriterAsciiHepMC2>(outName.Data(),run);
    break;
  case erhic::HepMC_outtype::HepMC3 :
    file = std::make_shared<HepMC3::WriterAscii>(outName.Data(),run);
    break;
  case erhic::HepMC_outtype::RootTree :
    // a tree of (serialized, rootified) GenEvents
    outName.Append(".root");
    file = std::make_shared<HepMC3::WriterRootTree>(outName.Data(),run);
    // file = std::make_shared<HepMC3::WriterRootTree>(outName.Data(),"tree","event",run);
    break;
  case erhic::HepMC_outtype::Root :
    // a flat collection of N (serialized, rootified) GenEvents
    outName.Append(".root");
    file = std::make_shared<HepMC3::WriterRoot>(outName.Data(),run);
    break;
  default :
    cerr << "Unknown HepMC_outtype" << endl;
    return -1;
    break; // Unneeded, except sometimes cint gets confused
  }
  
  // Event Loop
  if (mcTree->GetEntries() < maxEvent || maxEvent < 1) {
    maxEvent = mcTree->GetEntries();
  } 
  std::cout <<
    "/-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-/"
            << std::endl;
  std::cout <<
    "/  Commencing conversion of " << maxEvent << " events."
                                   << std::endl;
  std::cout <<
    "/-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-/"
            << std::endl;

  WarnCounter warn;
  for (Long64_t i(0); i < maxEvent; i++) {
    if (i % 10000 == 0 && i != 0) {
      std::cout << "Processing event " << i << std::endl;
    } 
    mcTree->GetEntry(i);
    
    // Construct new empty HepMC3 event and fill it.
    // Using GeV and mm (!) as that's what afterburner for beam effects expect
    // It has been confirmed that BeAGLE uses MM
    // Need to check for other models as well
    GenEvent hepmc3evt( HepMC3::Units::GEV, HepMC3::Units::MM );
    hepmc3evt.set_event_number(i);
    hepmc3evt.weights().clear();
    hepmc3evt.weights().push_back(1.0);

    // attach cross section in pb
    GenCrossSectionPtr xsec = std::make_shared<GenCrossSection>();
    xsec->set_cross_section( crossSection, crossSectionError);
    hepmc3evt.set_cross_section(xsec);

    // Go through event-wise variables
    // Leaves -> particles but also generator-specific variables
    auto leaves = mcTree->GetListOfLeaves();
    for ( int l = 0 ; l < leaves->GetEntries(); ++l ){
      TLeaf* leaf = (TLeaf*) leaves->At(l);
      TString lname = leaf->GetName();
      TString ltype = leaf->GetTypeName();
      if ( lname.BeginsWith("particles") ) continue;
      // cout << lname << "  " << leaf->GetValue() << endl;

      // Catch weight
      if ( lname == "weight"){
        hepmc3evt.weights().clear();
        hepmc3evt.weights().push_back( leaf->GetValue() );
        continue;
      }
      // Store generator variables - upconvert types
      if ( ltype.Contains( "char", TString::kIgnoreCase) ) {
        // This can be a char type or a C string. I'm not aware
        // of either use case, so don't waste time to differentiate, just ignore
        // cerr << lname << " is char ignored" << endl;
        continue;
      }
      if ( ltype.Contains( "long", TString::kIgnoreCase) ) {
        hepmc3evt.add_attribute(lname.Data(),std::make_shared<HepMC3::LongAttribute>( leaf->GetValue() )) ;
        continue;
      }
      if ( ltype.Contains( "int", TString::kIgnoreCase) 
           || ltype.Contains( "short", TString::kIgnoreCase) ) {
        hepmc3evt.add_attribute(lname.Data(),std::make_shared<HepMC3::IntAttribute>( leaf->GetValue() )) ;
        // cerr << lname << " is int or short" << endl;
        continue;
      }
      if ( ltype.Contains( "float", TString::kIgnoreCase)
           || ltype.Contains( "double", TString::kIgnoreCase) ) {
        hepmc3evt.add_attribute(lname.Data(),std::make_shared<HepMC3::DoubleAttribute>( leaf->GetValue() )) ;
        // cerr << lname << " is float or double" << endl;
        continue;
      }
      // cerr << lname << " is " << ltype << "  - ignored" << endl;

      // ignore everything else, e.g. bool      
    } // leaf list

    // BeAGLE's mother-daughter information can't be fully trusted. The intranuclear cascade
    // is recorded with the same status codes as decays (status 2 hadrons with children,
    // sometimes with two parents or a parent range that can't be told apart).
    // We can't reconstruct the cascade, so we flatten it and only keep genuine decays:
    // - All intermediate particles get the exchange boson as their mother.
    //   When the graph gets created, they all feed into one dummy vertex.
    // - Final particles (status 1) come out of that dummy vertex,
    //   unless they are the product of a genuine decay.
    // - A status 2 hadron or lepton is a genuine decay if
    //   - it is a decay product of a genuine decay (we keep the whole chain), or
    //   - its decay vertex, i.e. the production vertex of all its children, is displaced
    //     by more than beagle_min_decay_length from its own production vertex.
    //     The cascade happens on the fm scale, the decays whose vertex matters don't.
    //     The roots of these chains come out of the dummy vertex.
    //   Strong decays (rho, K*, Delta, ...) generally fail this test and get flattened.
    //   That's harmless, their daughters are produced at the same point to within fm.
    // - Status 2 particles that are not genuine decays become intermediates with status 12.
    // Note: This relies on children having a higher index than their parents.
    // --> Incorrect vertex information for the cascade (but I don't see it correctly in the original anyway)

    // Use a special index to refer to the dummy vertex
    // Should be ushort_max, but keep it flexible
    auto beagle_final_index = std::numeric_limits< decltype(inEvent->GetTrack(0)->GetParentIndex())>::max();
    // 100 fm, well above nuclear radii but below any decay length that matters
    const double beagle_min_decay_length = 1e-10; // mm

    if ( beaglemode ){
      auto bosonindex=inEvent->ExchangeBoson()->GetIndex();
      // IMPORTANT! ScatteredLepton() will segfault after we change its lineage!
      // Last time we can use it.
      auto scatteredindex = inEvent->ScatteredLepton()->GetIndex();
      const unsigned int ntracks = inEvent->GetNTracks();

      // Index of the genuine decay a particle came from, 0 if none
      std::vector<UShort_t> decayparent( ntracks+1, 0 );

      // The child range can't be trusted either (it may be too wide).
      // Only count particles in it that name p as one of their parents.
      auto isownchild = [&]( const Particle* child, UShort_t pindex ){
        return child->GetParentIndex() == pindex || child->GetParentIndex1() == pindex;
      };

      // Do all (acknowledged) children come from a displaced vertex?
      auto isdisplaceddecay = [&]( const Particle* p ){
        const unsigned int c1 = p->GetChild1Index();
        const unsigned int cN = std::max( c1, (unsigned int) p->GetChildNIndex() );
        if ( c1 == 0 || cN > ntracks ) return false;
        unsigned int nchildren = 0;
        for ( auto c = c1; c <= cN; ++c ){
          const Particle* child = inEvent->GetTrack(c-1);
          if ( !isownchild( child, p->GetIndex() ) ) continue;
          ++nchildren;
          if ( (child->GetVertex() - p->GetVertex()).Mag() < beagle_min_decay_length ) return false;
        }
        return nchildren > 0;
      };

      for( unsigned int t=0; t<ntracks; ++t) {
        Particle* inParticle = inEvent->GetTrack(t);
        auto myindex = inParticle->GetIndex();

        // special cases first
        // beam
        if ( myindex==inEvent->BeamLepton()->GetIndex()
             || myindex==inEvent->BeamHadron()->GetIndex()
             ) continue;

        // Scattered lepton. It may well not be a direct descendant, but we'll stuff that
        // intermediate history in with the rest. But the beam needs a final lepton daughter
        if ( myindex==scatteredindex ){
          inParticle->SetParentIndex( inEvent->BeamLepton()->GetIndex() );
          inParticle->SetParentIndex1( 0 );
          inParticle->SetChild1Index( 0 );
          inParticle->SetChildNIndex( 0 );
          continue;
        }

        // boson
        if ( myindex==bosonindex ){
          inParticle->SetChild1Index( 5 );
          inParticle->SetChildNIndex( inEvent->GetNTracks() );
          continue;
        }

        const auto status = inParticle->GetStatus();
        bool isdecay = false;
        if ( status == 2 ){
          auto pdg = TDatabasePDG::Instance()->GetParticle( inParticle->Id() );
          // Note: ROOT's table is outdated and doesn't catch, e.g. Delta baryons. They get flattened.
          const bool ishadronorlepton = pdg && ( TString(pdg->ParticleClass()).Contains("Lepton")
                                                 || TString(pdg->ParticleClass()).Contains("Baryon")
                                                 || TString(pdg->ParticleClass()).Contains("Meson") );
          if ( ishadronorlepton && inParticle->GetChild1Index() == 0
               && warn("BeAGLE: status 2 hadron/lepton without children, flattened") ){
            cerr << "Event " << i << " -- Status 2 particle " << inParticle->Id() << " with index " << myindex
                 << " has no children. Treating it as an intermediate." << endl;
          }
          isdecay = ishadronorlepton && inParticle->GetChild1Index() != 0
            && ( decayparent.at(myindex) != 0 || isdisplaceddecay( inParticle ) );
          if ( !isdecay ) inParticle->SetStatus(12);
        }

        if ( isdecay || status == 1 ){
          // Attach to the decay we came from, or to the dummy vertex
          inParticle->SetParentIndex( decayparent.at(myindex) != 0 ? decayparent.at(myindex) : beagle_final_index );
          inParticle->SetParentIndex1( 0 );
          if ( isdecay ){
            // claim the children - only those that acknowledge us, and only once
            const unsigned int c1 = inParticle->GetChild1Index();
            const unsigned int cN = std::max( c1, (unsigned int) inParticle->GetChildNIndex() );
            for ( auto c = c1; c <= cN && c <= ntracks; ++c ) {
              if ( !isownchild( inEvent->GetTrack(c-1), myindex ) ) continue;
              if ( decayparent.at(c) != 0 ){
                if ( warn("BeAGLE: particle claimed by two decays, kept the first") ){
                  cerr << "Event " << i << " -- Particle with index " << c << " is claimed by decays "
                       << decayparent.at(c) << " and " << myindex << ". Keeping the first one." << endl;
                }
                continue;
              }
              decayparent.at(c) = myindex;
            }
          } else {
            inParticle->SetChild1Index( 0 );
            inParticle->SetChildNIndex( 0 );
          }
        } else {
          // everything else is an intermediate
          inParticle->SetParentIndex( bosonindex );
          inParticle->SetParentIndex1( 0 );

          inParticle->SetChild1Index( beagle_final_index ); // not needed but logically true
          inParticle->SetChildNIndex( 0 );
        }
      }
    } // if ( beaglemode )

    if ( legacymilou && inEvent->BeamLepton()->GetChild1Index()==0 ){
      if ( !milouwarn ){
        cerr << "Warning: Trying to repair legacy Milou's parentage issues." << endl;
        cerr << endl;
        milouwarn=true; 
      }

      // e
      inEvent->GetTrack(1-1)->SetChild1Index(3);
      inEvent->GetTrack(1-1)->SetChildNIndex(4);

      // p
      inEvent->GetTrack(2-1)->SetChild1Index(6);
      inEvent->GetTrack(2-1)->SetChildNIndex(0);

      // e'
      inEvent->GetTrack(3-1)->SetParentIndex(1);
      inEvent->GetTrack(3-1)->SetChild1Index(0);
      inEvent->GetTrack(3-1)->SetChildNIndex(0);

      // gamma*
      inEvent->GetTrack(4-1)->SetParentIndex(1);
      inEvent->GetTrack(4-1)->SetChild1Index(5);
      inEvent->GetTrack(4-1)->SetChildNIndex(0);
      
      // gamma
      inEvent->GetTrack(5-1)->SetParentIndex(4);
      inEvent->GetTrack(5-1)->SetChild1Index(0);
      inEvent->GetTrack(5-1)->SetChildNIndex(0);
      
      // p'
      inEvent->GetTrack(6-1)->SetParentIndex(2);
      inEvent->GetTrack(6-1)->SetChild1Index(0);
      inEvent->GetTrack(6-1)->SetChildNIndex(0);

      // ISR 
      if (inEvent->GetTrack(7-1) ){ 
        inEvent->GetTrack(7-1)->SetParentIndex(0);
        inEvent->GetTrack(7-1)->SetChild1Index(0);
        inEvent->GetTrack(7-1)->SetChildNIndex(0);
      }
    }
    
    // First, fix sloppily implemented mother-daughter relations
    // Not done for BeAGLE, because of the special vertex
    if ( !beaglemode ){
      for( unsigned int t=0; t<inEvent->GetNTracks(); ++t) {
        Particle* inParticle = inEvent->GetTrack(t);
        
        // In the JETSET record that DJANGOH writes, K(I,4) and K(I,5) of a parton
        // with status 3, 13 or 14 are colour-flow pointers, not daughters. Taken as
        // daughters they make a parton its own parent, or two partons each other's.
        // Daughters always come later in the record; an index at or before the particle
        // is an artifact (DJANGOH turns 0 into 1 when it inserts a radiated photon).
        if ( branchClass->InheritsFrom("erhic::EventDjangoh") ){
          const auto status = inParticle->GetStatus();
          const bool colourflow = ( status==3 || status==13 || status==14 );
          if ( colourflow || inParticle->GetChild1Index() <= inParticle->GetIndex() ) inParticle->SetChild1Index( 0 );
          if ( colourflow || inParticle->GetChildNIndex() <= inParticle->GetIndex() ) inParticle->SetChildNIndex( 0 );
        }

        // Do my children know me?
        auto myindex = inParticle->GetIndex();
        // std::cout << "Processing track " << t << " with index " << myindex << std::endl;
        auto c1 = inParticle->GetChild1Index();
        auto cN = inParticle->GetChildNIndex();
        if ( cN==0 ) cN =c1;
        if ( c1>cN ) std::swap(c1,cN);
        if ( c1>0 ) {
          
          //In a small number of Djangoh events, the particle list will be incomplete.
          //A particle will have a child which is not included in the particle list.
          bool djangohproblem = false;

          // Djangoh has two more known problems
          // I   K(I,1)  K(I,2)  K(I,3)  K(I,4)  K(I,5)
          // 6      13        1       0       6       0         // self-parentage
          // 8       1     2212       2       1       1         // child index is the beam electron
          if (    inParticle->GetChild1Index()==t+1
                || (inParticle->GetChild1Index()== 1 && inParticle->GetChildNIndex() == 1) ) {
              if ( warn("DJANGOH: self-parentage or beam as child, child indices set to 0") ){
                cerr << "Event " << i << " -- Known DJANGOH problem. Fixing the child indices to 0 for:" << endl;
                inParticle->Print();
              }
              inParticle->SetChild1Index( 0 );
              inParticle->SetChildNIndex( 0 );
              continue;
          }
          

      for ( UShort_t c = c1; c<=cN; ++c ){ // sigh. index starts at 1, tracks at 0;
            Particle* child = inEvent->GetTrack(c-1);
            if ( !child ) {
              if ( warn("Child index points beyond the particle list") ){
                cerr << "Event " << i << " -- Trying to access a non-existent child with index " << c << endl;
                if ( !branchClass->InheritsFrom("erhic::EventDjangoh") ){
                  cerr << "This is only known to happen in DJANGOH, please contact the eic-smear developers" << endl;
                }
              }
              djangohproblem = true;
              break;
            }
 
            // std::cout << "     Processing child with index " << child->GetIndex() << std::endl;
            auto p1 = child->GetParentIndex();
            auto pN = child->GetParentIndex1();
            if ( p1>pN ) std::swap(p1,pN);
            if ( p1==0 && pN==0 ){ // child erroneously believes to be motherless
              child->SetParentIndex( myindex );
            } else if ( p1==0 ) { // We are the only parent, is it correctly assigned?
              if ( pN != myindex ){
                // Nothing we can do, e.g. pythia allows multiple parenthood but lacks a way to describe that, see:
                // 12     12       2101        5       18       31
                // ...
                // 16     11          2       10       18       31
                // ...
                // 26      1       -211       12        0        0
                // 27      1        211       16        0        0
                // cerr << "My child thinks its mother is " << pN << ", but it should be " << myindex << endl;
                // return -1;
              }
            } else {
              // If multiple parents come from non-BeAGLE MC's revisit
              cerr << "Event " << i << " -- Found more than one parent in a non-BeAGLE file. Please contact the authors." << endl;
              return -1;
              // We have more than one parent, are they correct?
              // This would be the logic if p1 and pN _span_
              // if ( myindex < p1 || myindex > pN ){
              //   std::cout << "Processing event " << i << std::endl;
              //   std::cout << "Processing track " << t << " with index " << myindex << std::endl;
              //   std::cout << "     Processing child with index " << child->GetIndex() << std::endl;
              //   cerr << "My child thinks its mothers range between " << p1 << " and " << pN
              //           << ", but I am " << myindex << endl;
              //   // return -1;
              // }
              // Instead, it seems that BeAGLE (mostly?) assumes this to mean
              // exactly two parents, usually far apart in index
              // if ( myindex != p1 && myindex != pN ){
              //   // Problematic situation in BeAGLE:
              //   //  I       S        PID       P1       P2       D1       D2
              //   // ==========================================================
              //   //  17     18       2112        0        0      260      261
              //   // ...
              //   // 254     19        111       41      244      260      261
              //   // 255      2       2212       41      244      260      261
              //   // ...
              //   // 260     16       2112       17      254        0        0
              //   // 261     16       2212       17      254        0        0
              // }
            }
          }
          if(djangohproblem) continue;
        }
        // Do my parents acknowledge me?
        auto p1 = inParticle->GetParentIndex();
        auto pN = inParticle->GetParentIndex1();
        if ( p1>pN ) std::swap(p1,pN);
        if ( p1==0 ) p1 =pN;
        // Do all my parents acknowledge me?
        if (pN > 0){
          for ( unsigned int p = p1; p<=pN ; ++p ){
            Particle* parent = inEvent->GetTrack(p-1);
            auto pc1 = parent->GetChild1Index();
            auto pcN = parent->GetChildNIndex();
            if ( pc1>pcN ) std::swap(pc1,pcN);
            if ( pc1 > myindex ){
              // cout << "hello1" << endl;
              parent->SetChild1Index( myindex );
            }
            if ( pcN < myindex ){
              // cout << "hello2" << endl;
              parent->SetChildNIndex( myindex );
            }
          }
        }      
      }
    } // graph repair for !beaglemode
      
    // Perform consistency checks and collect particles
    std::vector<GenParticlePtr> hepevt_particles;
    hepevt_particles.reserve( inEvent->GetNTracks() );
    for( unsigned int t=0; t<inEvent->GetNTracks(); ++t) {
      Particle* inParticle = inEvent->GetTrack(t); // Can't be const because we may need to fix it
      // Particles with status 1 cannot have children
      const auto status = inParticle->GetStatus();

      // Not doing anything about it at this point,
      // except for radiating DJANGOH leptons, see below (so don't warn about those)
      if ( status==1 && inParticle->GetNChildren() != 0
           && !branchClass->InheritsFrom("erhic::EventDjangoh")
           && warn("Status 1 particle with children") ){
        cerr << "Event " << i << " -- Status 1 particle " << inParticle->Id()
             << " with index " << inParticle->GetIndex() << " has children" << endl;
      }
      
      // // All child-less particles should have a "safe" status (like 21), best would be 1
      // if (inParticle->GetNChildren() == 0 ){
      //        if ( status !=1 && status !=21 ){
      //          cerr << "Status is " << status << " but we have no children?" << endl;
      //          inParticle->Print();
      //        }
      // }

      // // Mother-less particles should be the beam only
      // Alas, that's not the case :-/
      // if ( t>1 && inParticle->GetParentIndex()==0 && inParticle->GetParentIndex1() ==0 ){
      //        cout << "Event: " << i << " -- We have no mother" << endl;
      //        inParticle->Print();
      // }

      FourVector pv = FourVector( inParticle->GetPx(), inParticle->GetPy(), inParticle->GetPz(),inParticle->GetE() );
      int statusHepMC = inParticle->GetStatus();
      // We should use only 1 (final), 2 (decayed hadron or lepton), 4 (beam), and >10, <=200 (anything else)
      // This may need to be decided on a generator-by-generator basis
      // We can assume final particles already have status 1, because that's
      // what EventMC::FinalState uses (and it's not overridden in existing classes)

      // Catch decayed leptons and hadrons
      // doesn't work for BeAGLE
      if ( ! beaglemode && t>3 ){     // Ignore the beam
        if (inParticle->GetNChildren() != 0 ){ // ignore final particles
          auto pdg = TDatabasePDG::Instance()->GetParticle( inParticle->Id() );
          if ( pdg ){ // ignore unknown particles (e.g. pomerons, ions)
            if ( TString(pdg->ParticleClass()).Contains("Lepton")
                 || TString(pdg->ParticleClass()).Contains("Baryon")
                 || TString(pdg->ParticleClass()).Contains("Meson")
                 ){
              // Our status should be 2. This is routine (e.g. PYTHIA6 uses 11), no need to warn
              if ( statusHepMC <=10 ){
                statusHepMC = 2;
              }
            }
          }
        }
      }

      // // catch DJANGOH trying to assign 4 to non beams
      // if ( t>3  && (statusHepMC == 4 ) ){
      //          cout << "Naughty Djangoh" << endl;
      //          statusHepMC=14;
      // }
      
      // force everything else to be legal
      if ( statusHepMC != 1 && statusHepMC != 2 && statusHepMC != 4 ){
        while ( statusHepMC <=10 ) statusHepMC+=10;
        while ( statusHepMC >200 ) statusHepMC-=10;
      }

      //In the Pythia 6 convention, status=4 indicates a particle which could
      //have decayed but did not within the allowed volume around the vertex.
      //We adjust these particles to have status=1 in the HepMC file to avoid
      //confusion with the beam particles.
      if( statusHepMC == 4) statusHepMC = 1;

      // Create GenParticle
      hepevt_particles.push_back( std::make_shared<GenParticle>( pv, inParticle->Id(), statusHepMC ));
      hepevt_particles.back()->set_generated_mass( inParticle->GetM() );

    }

    // Build the event
    // beam particles
    // --------------
    // Default is 1 = e-, 2 = hadron, 3 = scattered e-, 4 = exchange boson
    // But this can (and does) differ, especially for the scattered lepton
    // As always, be aware of Fortran starting to count at 1
    // Vertex: We don't keep track of time
    auto lepton=inEvent->BeamLepton();
    int index_lepton = lepton->GetIndex();
    if ( index_lepton !=1 && warn("BeamLepton not at index 1") ){
      cerr << "Event " << i << " -- Found BeamLepton at " << index_lepton << endl;
    }
    auto hep_lepton = hepevt_particles.at( index_lepton-1);
    hep_lepton->set_status(4);

    auto boson=inEvent->ExchangeBoson();
    int index_boson = boson->GetIndex();
    // This happens in Sartre who puts the boson at 3
    // if ( index_boson !=4 ) std::cout << "Warning: Found ExchangeBoson at " << index_boson << endl;
    // if ( boson->GetParentIndex() != index_lepton && boson->GetParentIndex1() != index_lepton ){
    //   // This is common for Sartre, and any others that treat the boson like the beam
    //   std::cout << "Warning: ExchangeBoson doesn't recognize the beam as its mother " << endl;
    // }
    auto hep_boson = hepevt_particles.at( index_boson-1);
    // if needed / desired, could force hep_boson->set_status(4);

    GenVertexPtr v_lepton = std::make_shared<GenVertex>();
    v_lepton->add_particle_in  (hep_lepton);
    v_lepton->add_particle_out (hep_boson);
    hepmc3evt.add_vertex(v_lepton);

    auto hadron=inEvent->BeamHadron();
    int index_hadron = hadron->GetIndex();
    if ( index_hadron !=2 && warn("BeamHadron not at index 2") ){
      cerr << "Event " << i << " -- Found BeamHadron at " << index_hadron << endl;
    }
    auto hep_hadron = hepevt_particles.at( index_hadron-1);
    hep_hadron->set_status(4);
    GenVertexPtr v_hadron = std::make_shared<GenVertex>();

    v_hadron->add_particle_in (hep_hadron);
    hepmc3evt.add_vertex(v_hadron);

    // For Beagle, use
    //                  
    //  e      e'               
    //   \v1__/                 i1      f1
    //         \_gamma        /    \   /
    //                 \ _v2_/__i2__ v3__f2
    //                 /     \      / \                (*)
    //             proton     \iN /    \fN
    //
    // where i1, .., iN are intermediate (!=1) and f1,..fN are final
    // v2 == v_hadron, v3 == v_beagle_final

    // Addendum: BeAGLE does support hadron/lepton decay. For genuine (displaced) decays,
    // attach the root to v3, and keep their children, e.g.:
    // 
    //   v2_/__i2__ v3__J/psi__e
    //                \      \                          (*)
    //                 \fN    e
    //
    // (But also keep decay chains)
    // (*) comment lines ending in "\" generate compiler warnings 
    
    // Dummy to act as a catchall for intermediary particles in beagle
    GenVertexPtr v_beagle_final = std::make_shared<GenVertex>();
    if ( beaglemode ){
      v_hadron->add_particle_in(hep_boson);
      hepmc3evt.add_vertex( v_beagle_final );
      // We don't have a connection yet, so in the pathological case
      // that there are no non-final particles at all, this vertex floats free.
      // That's too unlikely to occur to build in a fail-safe now
    }
    
    // Now work our way through the remaining particles
    // - Attach each particle that has a mother to their end vertex
    // ---> Create / overwrite production vertex in the process.
    //      If it's inconsistent, there's not much we can do
    // - attach motherless particles to the exchange boson
    // ---> In that case, leave the production vertex location in peace
    // ---> Also note that ISR photons are motherless and thus
    //      get attached to the exchange boson as well
    // Topological order should just translate to the fact that
    // children always have a higher index than their parents

    // Note: Multiple parents would wreak havoc here - have to handle BeAGLE differently
    for( unsigned int t=0; t<inEvent->GetNTracks(); ++t) {
      const Particle* inParticle = inEvent->GetTrack(t);

      // Skip what we already have
      int index = inParticle->GetIndex();
      if ( index==index_lepton || index==index_boson || index==index_hadron) continue;
      auto hep_in = hepevt_particles.at( index-1);
      // auto hep_mom = hep_boson;
      auto hep_mom = hep_hadron;
      int momindex = inParticle->GetParentIndex();
      auto statusHepMC = inParticle->GetStatus();

      //For Djangoh events which fail to hadronize, shift the parent of the
      //final-state parton from the incoming electron beam to th hadron beam     
      if (branchClass->InheritsFrom("erhic::EventDjangoh")){
        if( statusHepMC==1 && momindex==1 &&
            (abs(inParticle->Id())==1 || abs(inParticle->Id())==2 || abs(inParticle->Id())==3 || 
             abs(inParticle->Id())==90 || inParticle->Id()==91 || inParticle->Id()==92) ){ 
          momindex+=1;
        }
      }
      
      // suppress all the intermediate nucleons
      // this may be worth doing anyway  just to reduce filesize
      // if ( beaglemode && statusHepMC==3 ) continue;
      // if ( beaglemode && statusHepMC==14 ) continue;
      // if ( beaglemode && statusHepMC==18 ) continue;
      // if ( beaglemode && statusHepMC==12 ) continue;
      // This is purely for legibility, these particles should stay!
      // note: 80000 are lighter ions, without specification
      // if ( beaglemode && statusHepMC==1 && momindex == beagle_final_index
      //           && ( hep_in->pid() == 2112 || hep_in->pid() == 2212 || hep_in->pid() == 80000 ) ) continue;
      
      // beagle finals 
      if ( momindex == beagle_final_index ){
        v_beagle_final->add_particle_out(hep_in);
        continue;
      }

      // beagle intermediates
      // out will be handled, but need to attach as incoming
      if ( beaglemode && statusHepMC!=1 && statusHepMC!=2  ){
        v_beagle_final->add_particle_in(hep_in);
      }
      
      // Mother?
      if ( momindex > 0 ){
        hep_mom = hepevt_particles.at( momindex-1);
      }
      
      // Does mom have an end vertex yet?
      auto momend = hep_mom->end_vertex();
      if (!momend) {
        momend = std::make_shared<GenVertex>();
        momend->add_particle_in(hep_mom);
        hepmc3evt.add_vertex(momend);
      }

      momend->add_particle_out(hep_in);
        
      // update prod vertex?
      if ( momindex > 1){
        auto vnew = inParticle->GetVertex();
        
        // recalcuate vertex time using: dt = (SV-PV).Mag()/(pMother/eMother)
        // where PV is the mother vertex
        // add mother decay time recursively to account for cascading decays

        int daughter_index = inParticle->GetIndex();
        int mother_index = momindex;
        double dt = 0;
        while (mother_index > 1 && mother_index != beagle_final_index){
          const Particle* daughter = inEvent->GetTrack(daughter_index-1);
          const Particle* mother = inEvent->GetTrack(mother_index-1);
          double decay_length = (daughter->GetVertex()-mother->GetVertex()).Mag();
	  if(decay_length>1e-3){
	    double pMother = mother->GetP();
	    double eMother = mother->GetE();
	    dt += decay_length * eMother / pMother; // E/p = 1/beta; this order of operations is numerically more stable
          }
	  
          daughter_index = mother_index;
          mother_index = mother->GetParentIndex();
        }
        momend->set_position( FourVector( vnew.x(), vnew.y(), vnew.z(), dt));
      }
      // file->write_event(hepmc3evt);
    }

    // DJANGOH attaches final-state radiation photons to the scattered lepton.
    // That lepton is final (status 1) and already carries the momentum after
    // radiation; the lepton before radiation is not in the record:
    //   e --> e' (1) --> gamma (1)
    // Simulation frontends do not look at children of final particles (e.g. DD4hep
    // makes e' a primary and never sees the photon), so the photon would be lost.
    // Insert the missing lepton as an intermediate (status 2), with the momentum
    // of the final lepton plus its children, and make those its children:
    //   e --> e* (2) --> e' (1)
    //                \-> gamma (1)
    // The final lepton keeps its place in the record.
    if (branchClass->InheritsFrom("erhic::EventDjangoh")){
      for ( auto& hep_final : hepevt_particles ){
        auto vend = hep_final->end_vertex();
        if ( hep_final->status() != 1 || !vend ) continue;
        auto vprod = hep_final->production_vertex();
        auto pid = std::abs( hep_final->pid() );
        if ( !vprod || ( pid != 11 && pid != 13 && pid != 15 ) ) continue;

        FourVector pstar = hep_final->momentum();
        for ( const auto& child : vend->particles_out() ){
          pstar += child->momentum();
        }
        auto hep_star = std::make_shared<GenParticle>( pstar, hep_final->pid(), 2 );
        hep_star->set_generated_mass( hep_final->generated_mass() );

        vprod->remove_particle_out( hep_final );
        vend->remove_particle_in( hep_final );
        vprod->add_particle_out( hep_star );
        vend->add_particle_in( hep_star );
        vend->add_particle_out( hep_final );
      }
    }

    // BeAGLE safety net: a decay can lose its children, e.g. if they have a lower index
    // or end up flattened into the intermediates. A status 2 particle without an
    // end vertex would be dropped by simulation frontends, so demote it to final
    // and let the simulation decay it.
    if ( beaglemode ){
      for ( auto& hep_p : hepevt_particles ){
        if ( hep_p->status() == 2 && !hep_p->end_vertex() ){
          if ( warn("BeAGLE: decayed particle without decay products, set to status 1") ){
            cerr << "Event " << i << " -- Decayed particle " << hep_p->pid()
                 << " has no decay products in the record. Setting its status to 1." << endl;
          }
          hep_p->set_status(1);
        }
      }
    }

    // Done! Write the event.
    file->write_event(hepmc3evt);
    // There's a bunch of cleanup one should do now, with all the dynamical
    // vertices and particles. BUT shared_ptr should take care of that. Revisit if there are memory leaks.
    // break;
    
  }  // event loop

  warn.summary();
  file->close();
  
  Long64_t result = 0;
  
  return result;
}


/**
   Deprecated legacy wrapper */

Long64_t TreeToHepMC(const std::string& inputFileName,
                     const std::string& outputDirName,
                     Long64_t maxEvent,
                     const bool createHepMC2){
  if ( createHepMC2 ) {
    cerr << "Warning, this interface is deprecated, please use:" << endl;
    cerr << "TreeToHepMC(\""<< inputFileName<< "\",\""<< outputDirName
         << "\","<< maxEvent << ","
         << "erhic::HepMC_outtype::HepMC2)"
         << endl;
    return TreeToHepMC(inputFileName,outputDirName,maxEvent,erhic::HepMC_outtype::HepMC2);
  } else {
    cerr << "Warning, this interface is deprecated, please use:" << endl;
    cerr << "TreeToHepMC(\""<< inputFileName<< "\",\""<< outputDirName
         << "\","<< maxEvent << ","
         << "erhic::HepMC_outtype::HepMC3)"
         << endl;
    return TreeToHepMC(inputFileName,outputDirName,maxEvent,erhic::HepMC_outtype::HepMC3);
  }

      
  //   outtype == erhic::HepMC_outtype::HepMC3 ) {
  //   return TreeToHepMC(inputFileName, outputDirName,maxEvent,false);
  // }
  // if ( outtype == erhic::HepMC_outtype::HepMC2 ) {
  //   return TreeToHepMC(inputFileName, outputDirName,maxEvent,true);
  // }
  return -1;
}


