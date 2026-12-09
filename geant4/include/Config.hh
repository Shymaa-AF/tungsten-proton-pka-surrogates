#pragma once
#include <string>

struct RunConfig {
    double energy_MeV     = 3.0;
    double thickness_um   = 15.0;
    double zmin_um        = 0.0;
    double zmax_um        = -1.0;   // default: thickness_um
    long   events         = 50000;
    long   seed           = 3100;
    int    threads        = 8;
    double recoil_cut_eV  = 90.0;   // record heavy recoils >= this energy
    double model_eth_eV   = 50.0;   // CoulombScat recoil creation threshold (<= recoil_cut_eV)
    double theta_min_deg  = 0.0;    // optional polar angle limit override (0 = pure SS default)
    std::string phys_base = "QGSP_BIC_AllHP";
    std::string em_opt    = "SS";   // SS or WVI
    std::string out_dir   = "./out";
    bool   inspect_only   = false;
    bool   write_events   = true;
};
