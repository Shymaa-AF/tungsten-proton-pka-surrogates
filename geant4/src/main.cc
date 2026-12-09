#include "ActionInitialization.hh"
#include "Config.hh"
#include "DetectorConstruction.hh"
#include "OutputCollector.hh"

#include "G4Alpha.hh"
#include "G4CoulombScattering.hh"
#include "G4Deuteron.hh"
#include "G4EmParameters.hh"
#include "G4EmStandardPhysicsSS.hh"
#include "G4EmStandardPhysicsWVI.hh"
#include "G4GenericIon.hh"
#include "G4He3.hh"
#include "G4IonCoulombScatteringModel.hh"
#include "G4Material.hh"
#include "G4ParticleDefinition.hh"
#include "G4PhysListFactory.hh"
#include "G4ProcessManager.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Proton.hh"
#include "G4RunManagerFactory.hh"
#include "G4SystemOfUnits.hh"
#include "G4Triton.hh"
#include "G4UImanager.hh"
#include "G4VEmModel.hh"
#include "G4VEmProcess.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VPhysicsConstructor.hh"
#include "G4eCoulombScatteringModel.hh"
#include "G4hCoulombScatteringModel.hh"
#include "Randomize.hh"

#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

class RecoilThresholdConfigurator : public G4VPhysicsConstructor {
public:
    explicit RecoilThresholdConfigurator(const RunConfig& cfg)
        : G4VPhysicsConstructor("RecoilThresholdConfigurator"), fCfg(cfg) {}

    void ConstructParticle() override {}

    void ConstructProcess() override {
        std::vector<G4ParticleDefinition*> parts = {
            G4Proton::ProtonDefinition(),
            G4Deuteron::DeuteronDefinition(),
            G4Triton::TritonDefinition(),
            G4He3::He3Definition(),
            G4Alpha::AlphaDefinition(),
            G4GenericIon::GenericIonDefinition()
        };

        for (auto* p : parts) {
            if (!p) continue;
            auto* pm = p->GetProcessManager();
            if (!pm) continue;
            auto* plist = pm->GetProcessList();
            for (std::size_t i = 0; i < plist->size(); ++i) {
                auto* proc = (*plist)[i];
                if (proc->GetProcessName() == "CoulombScat") {
                    auto* emProc = dynamic_cast<G4VEmProcess*>(proc);
                    if (!emProc) continue;
                    for (G4int m = 0; m < 4; ++m) {
                        auto* mod = emProc->EmModel(m);
                        if (!mod) continue;
                        if (auto* hm = dynamic_cast<G4hCoulombScatteringModel*>(mod)) {
                            hm->SetRecoilThreshold(fCfg.model_eth_eV * eV);
                        } else if (auto* im = dynamic_cast<G4IonCoulombScatteringModel*>(mod)) {
                            im->SetRecoilThreshold(fCfg.model_eth_eV * eV);
                        } else if (auto* emm = dynamic_cast<G4eCoulombScatteringModel*>(mod)) {
                            emm->SetRecoilThreshold(fCfg.model_eth_eV * eV);
                        }
                        if (fCfg.theta_min_deg > 0.0) {
                            mod->SetPolarAngleLimit(fCfg.theta_min_deg * deg);
                        }
                    }
                }
            }
        }
    }

private:
    RunConfig fCfg;
};

static void PrintPhysicsInspection(const RunConfig& cfg) {
    std::cout << "\n=== PHYSICS INSPECTION ===\n";
    auto* em = G4EmParameters::Instance();
    std::cout << "LowestMuHadEnergy: " << em->LowestMuHadEnergy() / eV << " eV\n";
    std::cout << "MinKinEnergy:      " << em->MinKinEnergy() / eV << " eV\n";
    std::cout << "MaxNIELEnergy:     " << em->MaxNIELEnergy() / eV << " eV\n";
    std::cout << "MscThetaLimit:     " << em->MscThetaLimit() / deg << " deg\n";
    std::cout << "ScreeningFactor:   " << em->ScreeningFactor() << "\n";
    std::cout << "NuclearFormfactor: " << static_cast<int>(em->NuclearFormfactorType()) << "\n";

    auto* pct = G4ProductionCutsTable::GetProductionCutsTable();
    const auto* pCuts = pct->GetEnergyCutsVector(3);
    const auto* eCuts = pct->GetEnergyCutsVector(1);
    for (std::size_t i = 0; i < pct->GetTableSize(); ++i) {
        const auto* mat = pct->GetMaterialCutsCouple(i)->GetMaterial();
        std::cout << "Material[" << i << "] = " << mat->GetName()
                  << " | density = " << mat->GetDensity() / (g / cm3) << " g/cm3"
                  << " | e- cut = " << (*eCuts)[i] / keV << " keV"
                  << " | proton cut = " << (*pCuts)[i] / eV << " eV\n";
    }

    auto* matW = G4Material::GetMaterial("NaturalW");
    std::vector<G4ParticleDefinition*> parts = {
        G4Proton::ProtonDefinition(),
        G4Deuteron::DeuteronDefinition(),
        G4Triton::TritonDefinition(),
        G4He3::He3Definition(),
        G4Alpha::AlphaDefinition(),
        G4GenericIon::GenericIonDefinition()
    };
    for (auto* p : parts) {
        std::cout << "\nParticle: " << p->GetParticleName()
                  << " (Z=" << p->GetAtomicNumber() << ", A=" << p->GetAtomicMass() << ")\n";
        auto* pm = p->GetProcessManager();
        auto* plist = pm->GetProcessList();
        for (std::size_t i = 0; i < plist->size(); ++i) {
            auto* proc = (*plist)[i];
            std::cout << "  Process: " << proc->GetProcessName() << "\n";
            if (auto* emProc = dynamic_cast<G4VEmProcess*>(proc)) {
                for (G4int m = 0; m < 4; ++m) {
                    auto* mod = emProc->EmModel(m);
                    if (!mod) continue;
                    std::cout << "    Model[" << m << "]: " << mod->GetName()
                              << " | LowE=" << mod->LowEnergyLimit() / keV << " keV"
                              << " | HighE=" << mod->HighEnergyLimit() / GeV << " GeV"
                              << " | PolarAngleLimit=" << mod->PolarAngleLimit() / deg << " deg";
                    if (matW && proc->GetProcessName() == "CoulombScat") {
                        double xs = mod->ComputeCrossSectionPerAtom(
                            p, cfg.energy_MeV * MeV, 74.0, 183.84, 0.0, 100.0 * GeV);
                        double n_w = matW->GetTotNbOfAtomsPerVolume();
                        double mfp = (xs > 0.0) ? (1.0 / (n_w * xs)) : 0.0;
                        std::cout << " | xs(" << cfg.energy_MeV << " MeV, W)="
                                  << xs / barn << " b | mfp=" << mfp / um << " um";
                    }
                    std::cout << "\n";
                }
            }
        }
    }
    std::cout << "=== END INSPECTION ===\n\n";
}

static void PrintUsage(const char* prog) {
    std::cout << "Usage: " << prog << " [options]\n"
              << "  --energy <MeV>       Proton beam energy (default 3.0)\n"
              << "  --thickness <um>     Foil thickness in um (default 15.0)\n"
              << "  --zmin <um>          Evaluation slab start depth in um (default 0.0)\n"
              << "  --zmax <um>          Evaluation slab end depth in um (default thickness)\n"
              << "  --events <N>         Number of incident protons (default 50000)\n"
              << "  --seed <int>         Random seed (default 3100)\n"
              << "  --threads <T>        Number of worker threads (default 8)\n"
              << "  --out <dir>          Output directory (default ./out)\n"
              << "  --recoil-cut <eV>    Minimum recorded recoil energy in eV (default 90.0)\n"
              << "  --model-eth <eV>     CoulombScat recoil threshold in eV (default 50.0)\n"
              << "  --theta-min-deg <d>  PolarAngleLimit override in deg (default 0.0)\n"
              << "  --phys <name>        Base reference physics list (default QGSP_BIC_AllHP)\n"
              << "  --em <SS|WVI>        EM physics constructor (default SS)\n"
              << "  --inspect            Print physics/process details and exit\n"
              << "  --no-events          Skip writing per-event CSV files\n";
}

int main(int argc, char** argv) {
    RunConfig cfg;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto nextVal = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "Missing value for " << name << "\n";
                std::exit(1);
            }
            return argv[++i];
        };
        if (arg == "--energy") cfg.energy_MeV = std::stod(nextVal("--energy"));
        else if (arg == "--thickness") cfg.thickness_um = std::stod(nextVal("--thickness"));
        else if (arg == "--zmin") cfg.zmin_um = std::stod(nextVal("--zmin"));
        else if (arg == "--zmax") cfg.zmax_um = std::stod(nextVal("--zmax"));
        else if (arg == "--events") cfg.events = std::stol(nextVal("--events"));
        else if (arg == "--seed") cfg.seed = std::stol(nextVal("--seed"));
        else if (arg == "--threads") cfg.threads = std::stoi(nextVal("--threads"));
        else if (arg == "--out") cfg.out_dir = nextVal("--out");
        else if (arg == "--recoil-cut") cfg.recoil_cut_eV = std::stod(nextVal("--recoil-cut"));
        else if (arg == "--model-eth") cfg.model_eth_eV = std::stod(nextVal("--model-eth"));
        else if (arg == "--theta-min-deg") cfg.theta_min_deg = std::stod(nextVal("--theta-min-deg"));
        else if (arg == "--phys") cfg.phys_base = nextVal("--phys");
        else if (arg == "--em") cfg.em_opt = nextVal("--em");
        else if (arg == "--inspect") cfg.inspect_only = true;
        else if (arg == "--no-events") cfg.write_events = false;
        else if (arg == "--help" || arg == "-h") { PrintUsage(argv[0]); return 0; }
        else {
            std::cerr << "Unknown argument: " << arg << "\n";
            PrintUsage(argv[0]);
            return 1;
        }
    }
    if (cfg.zmax_um <= 0.0) cfg.zmax_um = cfg.thickness_um;

    // Deterministic RNG seeding
    CLHEP::HepRandom::setTheEngine(new CLHEP::MixMaxRng);
    G4Random::setTheSeed(cfg.seed);

    auto runType = (cfg.threads > 1) ? G4RunManagerType::MT : G4RunManagerType::Serial;
    auto* runManager = G4RunManagerFactory::CreateRunManager(runType);
    if (cfg.threads > 1) {
        runManager->SetNumberOfThreads(cfg.threads);
    }

    auto* det = new DetectorConstruction(cfg);
    runManager->SetUserInitialization(det);

    // Base hadronic physics list (QGSP_BIC_AllHP) + single Coulomb scattering EM (G4EmStandardPhysicsSS)
    G4PhysListFactory factory(0);
    G4VModularPhysicsList* physList = factory.GetReferencePhysList(cfg.phys_base);
    if (!physList) {
        std::cerr << "Failed to build reference physics list: " << cfg.phys_base << "\n";
        return 1;
    }
    physList->SetVerboseLevel(0);

    if (cfg.em_opt == "SS") {
        physList->ReplacePhysics(new G4EmStandardPhysicsSS(0));
    } else if (cfg.em_opt == "WVI") {
        physList->ReplacePhysics(new G4EmStandardPhysicsWVI(0));
    } else {
        std::cerr << "Unknown --em option: " << cfg.em_opt << "\n";
        return 1;
    }
    physList->RegisterPhysics(new RecoilThresholdConfigurator(cfg));

    // EM parameters for exact low-energy heavy recoil production down to 90 eV
    auto* emParams = G4EmParameters::Instance();
    emParams->SetVerbose(0);
    emParams->SetNuclearFormfactorType(fNoneNF);
    emParams->SetLowestMuHadEnergy(cfg.model_eth_eV * eV);
    emParams->SetStepFunctionMuHad(0.1, 0.5 * um);
    emParams->SetStepFunctionLightIons(0.1, 0.5 * um);
    if (cfg.em_opt == "WVI" && cfg.theta_min_deg > 0.0) {
        emParams->SetMscThetaLimit(cfg.theta_min_deg * deg);
    }

    // Lower energy floor of production cuts table so proton cut can reach model_eth_eV
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(cfg.model_eth_eV * eV, 100.0 * GeV);
    // High cuts on gamma/e-/e+ (cannot displace W at <= 30 MeV), ultra-low cut on protons for recoil creation
    physList->SetCutValue(10.0 * mm, "gamma");
    physList->SetCutValue(10.0 * mm, "e-");
    physList->SetCutValue(10.0 * mm, "e+");
    physList->SetCutValue(1.0e-7 * mm, "proton");

    runManager->SetUserInitialization(physList);

    OutputCollector collector(cfg);
    runManager->SetUserInitialization(new ActionInitialization(cfg, det, &collector));

    // Quiet verbose Geant4 output
    auto* UI = G4UImanager::GetUIpointer();
    UI->ApplyCommand("/run/verbose 0");
    UI->ApplyCommand("/event/verbose 0");
    UI->ApplyCommand("/tracking/verbose 0");
    UI->ApplyCommand("/process/em/verbose 0");
    UI->ApplyCommand("/process/had/verbose 0");

    runManager->Initialize();

    if (cfg.inspect_only) {
        runManager->BeamOn(0);
        PrintPhysicsInspection(cfg);
        delete runManager;
        return 0;
    }

    runManager->BeamOn(cfg.events);

    delete runManager;
    return 0;
}
