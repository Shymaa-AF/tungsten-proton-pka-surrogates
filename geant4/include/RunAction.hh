#pragma once
#include "G4UserRunAction.hh"
#include "Config.hh"
#include "OutputCollector.hh"
#include <string>
#include <vector>

class G4Run;

class RunAction : public G4UserRunAction {
public:
    RunAction(const RunConfig& cfg, OutputCollector* collector);
    ~RunAction() override = default;

    void BeginOfRunAction(const G4Run* run) override;
    void EndOfRunAction(const G4Run* run) override;

    void AddPrimaryRecoil(const RecoilRecord& r) {
        fRecoils.push_back(r);
        fStats.primary_recoil_by_proc[r.process]++;
    }
    void AddLightIon(const LightIonRecord& li) { fLightIons.push_back(li); }
    void AddLightIonRecoil(const LightIonRecoilRecord& r) { fLiRecoils.push_back(r); }

    void IncPrimarySteps() { fStats.primary_steps_in_foil++; }
    void AddSlabEnergy(double e_MeV, double ds_um) {
        fStats.sum_slab_E_ds += e_MeV * ds_um;
        fStats.sum_slab_ds += ds_um;
    }
    void AddExitEnergy(double e_MeV) {
        fStats.exit_count++;
        fStats.sum_exit_MeV += e_MeV;
    }
    void IncSlabProc(const std::string& proc) { fStats.proc_steps_in_slab[proc]++; }
    void IncBelowCut() { fStats.primary_recoils_below_cut++; }
    void AddUntrackedNIEL(double niel_eV) {
        fStats.untracked_niel_ge_cut++;
        if (niel_eV > fStats.untracked_niel_max_eV) fStats.untracked_niel_max_eV = niel_eV;
    }
    void IncLiUntrackedNIEL() { fStats.li_untracked_niel_ge_cut++; }

private:
    RunConfig fCfg;
    OutputCollector* fCollector = nullptr;
    std::vector<RecoilRecord> fRecoils;
    std::vector<LightIonRecord> fLightIons;
    std::vector<LightIonRecoilRecord> fLiRecoils;
    RunStats fStats;
};
