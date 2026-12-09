#pragma once
#include "Config.hh"
#include "G4Threading.hh"
#include <chrono>
#include <map>
#include <string>
#include <vector>

struct RecoilRecord {
    long event_id;
    int Z;
    int A;
    double E_eV;
    std::string process;
    double z_um;
};

struct LightIonRecord {
    long event_id;
    int track_id;
    int Z;
    int A;
    double E_eV;
    std::string process;
    double z_um;
    double cos_theta;
};

struct LightIonRecoilRecord {
    long event_id;
    int parent_Z;
    int parent_A;
    double parent_E_birth_eV;
    int Z;
    int A;
    double E_eV;
    std::string process;
    double z_um;
};

struct RunStats {
    long primary_steps_in_foil = 0;
    long exit_count = 0;
    double sum_exit_MeV = 0.0;
    double sum_slab_E_ds = 0.0;
    double sum_slab_ds = 0.0;
    long primary_recoils_below_cut = 0;
    long untracked_niel_ge_cut = 0;
    double untracked_niel_max_eV = 0.0;
    long li_untracked_niel_ge_cut = 0;
    std::map<std::string, long> proc_steps_in_slab;
    std::map<std::string, long> primary_recoil_by_proc;

    void MergeFrom(const RunStats& other) {
        primary_steps_in_foil += other.primary_steps_in_foil;
        exit_count += other.exit_count;
        sum_exit_MeV += other.sum_exit_MeV;
        sum_slab_E_ds += other.sum_slab_E_ds;
        sum_slab_ds += other.sum_slab_ds;
        primary_recoils_below_cut += other.primary_recoils_below_cut;
        untracked_niel_ge_cut += other.untracked_niel_ge_cut;
        if (other.untracked_niel_max_eV > untracked_niel_max_eV) {
            untracked_niel_max_eV = other.untracked_niel_max_eV;
        }
        li_untracked_niel_ge_cut += other.li_untracked_niel_ge_cut;
        for (const auto& kv : other.proc_steps_in_slab) {
            proc_steps_in_slab[kv.first] += kv.second;
        }
        for (const auto& kv : other.primary_recoil_by_proc) {
            primary_recoil_by_proc[kv.first] += kv.second;
        }
    }
};

class OutputCollector {
public:
    explicit OutputCollector(const RunConfig& cfg);

    void MarkStart();
    void MergeWorker(
        std::vector<RecoilRecord>&& recoils,
        std::vector<LightIonRecord>&& light_ions,
        std::vector<LightIonRecoilRecord>&& li_recoils,
        const RunStats& stats);
    void WriteAll();

private:
    RunConfig fCfg;
    G4Mutex fMutex = G4MUTEX_INITIALIZER;
    std::chrono::steady_clock::time_point fStartTime;
    std::vector<RecoilRecord> fRecoils;
    std::vector<LightIonRecord> fLightIons;
    std::vector<LightIonRecoilRecord> fLiRecoils;
    RunStats fStats;
};
