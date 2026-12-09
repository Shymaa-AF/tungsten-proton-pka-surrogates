#include "OutputCollector.hh"
#include "G4AutoLock.hh"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>

namespace fs = std::filesystem;

OutputCollector::OutputCollector(const RunConfig& cfg) : fCfg(cfg) {}

void OutputCollector::MarkStart() {
    fStartTime = std::chrono::steady_clock::now();
}

void OutputCollector::MergeWorker(
    std::vector<RecoilRecord>&& recoils,
    std::vector<LightIonRecord>&& light_ions,
    std::vector<LightIonRecoilRecord>&& li_recoils,
    const RunStats& stats) {
    G4AutoLock lock(&fMutex);
    fRecoils.insert(fRecoils.end(), std::make_move_iterator(recoils.begin()), std::make_move_iterator(recoils.end()));
    fLightIons.insert(fLightIons.end(), std::make_move_iterator(light_ions.begin()), std::make_move_iterator(light_ions.end()));
    fLiRecoils.insert(fLiRecoils.end(), std::make_move_iterator(li_recoils.begin()), std::make_move_iterator(li_recoils.end()));
    fStats.MergeFrom(stats);
}

void OutputCollector::WriteAll() {
    auto endTime = std::chrono::steady_clock::now();
    double wall_s = std::chrono::duration<double>(endTime - fStartTime).count();

    fs::create_directories(fCfg.out_dir);

    // Sort by event_id for clean deterministic output
    std::sort(fRecoils.begin(), fRecoils.end(), [](const RecoilRecord& a, const RecoilRecord& b) {
        if (a.event_id != b.event_id) return a.event_id < b.event_id;
        return a.z_um < b.z_um;
    });
    std::sort(fLightIons.begin(), fLightIons.end(), [](const LightIonRecord& a, const LightIonRecord& b) {
        if (a.event_id != b.event_id) return a.event_id < b.event_id;
        return a.track_id < b.track_id;
    });
    std::sort(fLiRecoils.begin(), fLiRecoils.end(), [](const LightIonRecoilRecord& a, const LightIonRecoilRecord& b) {
        if (a.event_id != b.event_id) return a.event_id < b.event_id;
        return a.z_um < b.z_um;
    });

    if (fCfg.write_events) {
        {
            std::ofstream out(fs::path(fCfg.out_dir) / "primary_recoils.csv");
            out << "event_id,Z,A,E_eV,process,z_um\n";
            out << std::setprecision(8);
            for (const auto& r : fRecoils) {
                out << r.event_id << "," << r.Z << "," << r.A << ","
                    << r.E_eV << "," << r.process << "," << r.z_um << "\n";
            }
        }
        {
            std::ofstream out(fs::path(fCfg.out_dir) / "light_ions.csv");
            out << "event_id,track_id,Z,A,E_eV,process,z_um,cos_theta\n";
            out << std::setprecision(8);
            for (const auto& li : fLightIons) {
                out << li.event_id << "," << li.track_id << "," << li.Z << "," << li.A << ","
                    << li.E_eV << "," << li.process << "," << li.z_um << "," << li.cos_theta << "\n";
            }
        }
        {
            std::ofstream out(fs::path(fCfg.out_dir) / "light_ion_recoils.csv");
            out << "event_id,parent_Z,parent_A,parent_E_birth_eV,Z,A,E_eV,process,z_um\n";
            out << std::setprecision(8);
            for (const auto& r : fLiRecoils) {
                out << r.event_id << "," << r.parent_Z << "," << r.parent_A << ","
                    << r.parent_E_birth_eV << "," << r.Z << "," << r.A << ","
                    << r.E_eV << "," << r.process << "," << r.z_um << "\n";
            }
        }
    }

    // Compute quick summary statistics
    long n_total = static_cast<long>(fRecoils.size());
    long n_90_100 = 0;
    long n_ge10k = 0;
    long n_ge100k = 0;
    long n_nonel = 0;
    std::map<std::string, long> proc_counts;
    std::map<std::string, long> proc_ge10k;
    for (const auto& r : fRecoils) {
        proc_counts[r.process]++;
        if (r.E_eV >= 90.0 && r.E_eV < 100.0) n_90_100++;
        if (r.E_eV >= 10000.0) {
            n_ge10k++;
            proc_ge10k[r.process]++;
        }
        if (r.E_eV >= 100000.0) n_ge100k++;
        if (r.process != "CoulombScat" && r.process != "hadElastic") {
            n_nonel++;
        }
    }

    std::map<std::string, long> li_species_counts;
    for (const auto& li : fLightIons) {
        std::string key = "Z" + std::to_string(li.Z) + "_A" + std::to_string(li.A);
        li_species_counts[key]++;
    }
    std::map<std::string, long> li_rec_by_parent;
    for (const auto& r : fLiRecoils) {
        std::string key = "Z" + std::to_string(r.parent_Z) + "_A" + std::to_string(r.parent_A);
        li_rec_by_parent[key]++;
    }

    double zmax_eff = (fCfg.zmax_um > 0.0) ? fCfg.zmax_um : fCfg.thickness_um;
    double mean_exit = (fStats.exit_count > 0) ? (fStats.sum_exit_MeV / fStats.exit_count) : 0.0;
    double mean_slab = (fStats.sum_slab_ds > 0.0) ? (fStats.sum_slab_E_ds / fStats.sum_slab_ds) : 0.0;
    double yield_per_p = static_cast<double>(n_total) / static_cast<double>(fCfg.events);
    double steps_per_p = static_cast<double>(fStats.primary_steps_in_foil) / static_cast<double>(fCfg.events);

    std::ofstream js(fs::path(fCfg.out_dir) / "summary.json");
    js << std::setprecision(10);
    js << "{\n";
    js << "  \"energy_MeV\": " << fCfg.energy_MeV << ",\n";
    js << "  \"thickness_um\": " << fCfg.thickness_um << ",\n";
    js << "  \"zmin_um\": " << fCfg.zmin_um << ",\n";
    js << "  \"zmax_um\": " << zmax_eff << ",\n";
    js << "  \"events\": " << fCfg.events << ",\n";
    js << "  \"seed\": " << fCfg.seed << ",\n";
    js << "  \"threads\": " << fCfg.threads << ",\n";
    js << "  \"recoil_cut_eV\": " << fCfg.recoil_cut_eV << ",\n";
    js << "  \"model_eth_eV\": " << fCfg.model_eth_eV << ",\n";
    js << "  \"theta_min_deg\": " << fCfg.theta_min_deg << ",\n";
    js << "  \"phys_base\": \"" << fCfg.phys_base << "\",\n";
    js << "  \"em_opt\": \"" << fCfg.em_opt << "\",\n";
    js << "  \"wall_time_s\": " << wall_s << ",\n";
    js << "  \"sec_per_100k_protons\": " << (wall_s * 100000.0 / static_cast<double>(fCfg.events)) << ",\n";
    js << "  \"primary_steps_per_proton\": " << steps_per_p << ",\n";
    js << "  \"exit_count\": " << fStats.exit_count << ",\n";
    js << "  \"mean_exit_MeV\": " << mean_exit << ",\n";
    js << "  \"mean_slab_MeV\": " << mean_slab << ",\n";
    js << "  \"primary_recoils_total\": " << n_total << ",\n";
    js << "  \"primary_recoils_yield_per_proton\": " << yield_per_p << ",\n";
    js << "  \"primary_recoils_90_100eV\": " << n_90_100 << ",\n";
    js << "  \"primary_recoils_ge10keV\": " << n_ge10k << ",\n";
    js << "  \"primary_recoils_ge100keV\": " << n_ge100k << ",\n";
    js << "  \"primary_recoils_nonel\": " << n_nonel << ",\n";
    js << "  \"primary_recoils_below_cut\": " << fStats.primary_recoils_below_cut << ",\n";
    js << "  \"untracked_niel_ge_cut\": " << fStats.untracked_niel_ge_cut << ",\n";
    js << "  \"untracked_niel_max_eV\": " << fStats.untracked_niel_max_eV << ",\n";
    js << "  \"li_untracked_niel_ge_cut\": " << fStats.li_untracked_niel_ge_cut << ",\n";
    js << "  \"primary_recoils_by_process\": {";
    bool first = true;
    for (const auto& kv : proc_counts) {
        if (!first) js << ", ";
        js << "\"" << kv.first << "\": " << kv.second;
        first = false;
    }
    js << "},\n";
    js << "  \"primary_recoils_ge10keV_by_process\": {";
    first = true;
    for (const auto& kv : proc_ge10k) {
        if (!first) js << ", ";
        js << "\"" << kv.first << "\": " << kv.second;
        first = false;
    }
    js << "},\n";
    js << "  \"slab_steps_by_process\": {";
    first = true;
    for (const auto& kv : fStats.proc_steps_in_slab) {
        if (!first) js << ", ";
        js << "\"" << kv.first << "\": " << kv.second;
        first = false;
    }
    js << "},\n";
    js << "  \"light_ions_total\": " << fLightIons.size() << ",\n";
    js << "  \"light_ions_by_species\": {";
    first = true;
    for (const auto& kv : li_species_counts) {
        if (!first) js << ", ";
        js << "\"" << kv.first << "\": " << kv.second;
        first = false;
    }
    js << "},\n";
    js << "  \"light_ion_recoils_total\": " << fLiRecoils.size() << ",\n";
    js << "  \"light_ion_recoils_by_parent\": {";
    first = true;
    for (const auto& kv : li_rec_by_parent) {
        if (!first) js << ", ";
        js << "\"" << kv.first << "\": " << kv.second;
        first = false;
    }
    js << "}\n";
    js << "}\n";

    std::cout << "=== RUN COMPLETE ===\n"
              << "Energy: " << fCfg.energy_MeV << " MeV | Foil: " << fCfg.thickness_um
              << " um | Slab: [" << fCfg.zmin_um << ", " << zmax_eff << ") um | Events: "
              << fCfg.events << " | Seed: " << fCfg.seed << " | Threads: " << fCfg.threads << "\n"
              << "Wall time: " << std::fixed << std::setprecision(2) << wall_s << " s ("
              << (wall_s * 100000.0 / fCfg.events) << " s / 100k protons)\n"
              << "Primary steps/proton in foil: " << std::setprecision(2) << steps_per_p << "\n"
              << "Mean slab E: " << std::setprecision(4) << mean_slab
              << " MeV | Mean exit E: " << mean_exit << " MeV (exited: " << fStats.exit_count << ")\n"
              << "Primary heavy recoils (>= " << fCfg.recoil_cut_eV << " eV): " << n_total
              << " (yield = " << std::setprecision(6) << yield_per_p << " / proton)\n"
              << "  90-100 eV: " << n_90_100 << " | >=10 keV: " << n_ge10k
              << " | >=100 keV: " << n_ge100k << " | non-elastic: " << n_nonel << "\n"
              << "  Untracked NIEL >= cut: " << fStats.untracked_niel_ge_cut
              << " (max = " << fStats.untracked_niel_max_eV << " eV)\n"
              << "  Light ions emitted: " << fLightIons.size()
              << " | Light-ion-induced W recoils: " << fLiRecoils.size() << "\n";
}
