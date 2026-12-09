#include "TrackingAction.hh"
#include "EventAction.hh"
#include "RunAction.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"

TrackingAction::TrackingAction(const RunConfig& cfg, RunAction* runAction, EventAction* eventAction)
    : fCfg(cfg),
      fZmax(cfg.zmax_um > 0.0 ? cfg.zmax_um : cfg.thickness_um),
      fRunAction(runAction),
      fEventAction(eventAction) {}

void TrackingAction::PreUserTrackingAction(const G4Track* track) {
    G4int trackID = track->GetTrackID();
    if (trackID == 1) return;  // primary proton

    const G4ParticleDefinition* def = track->GetDefinition();
    // Kill photons, electrons, positrons, mesons immediately (cannot displace W at <= 30 MeV)
    if (def->GetBaryonNumber() == 0) {
        const_cast<G4Track*>(track)->SetTrackStatus(fStopAndKill);
        return;
    }

    G4int parentID = track->GetParentID();
    G4int Z = def->GetAtomicNumber();
    G4int A = def->GetAtomicMass();
    double E_eV = track->GetKineticEnergy() / eV;
    double z_um = track->GetVertexPosition().z() / um;
    std::string proc = track->GetCreatorProcess()
        ? track->GetCreatorProcess()->GetProcessName()
        : "primary";

    bool in_slab = (z_um >= fCfg.zmin_um && z_um < fZmax);

    if (Z >= 10) {
        // Heavy recoil (W, Re, Ta, Hf, etc.)
        if (parentID == 1) {
            if (in_slab) {
                if (E_eV >= fCfg.recoil_cut_eV) {
                    fRunAction->AddPrimaryRecoil(
                        RecoilRecord{fEventAction->GetEventID(), Z, A, E_eV, proc, z_um});
                } else {
                    fRunAction->IncBelowCut();
                }
            }
        } else if (fEventAction->HasLightIon(parentID)) {
            if (in_slab && E_eV >= fCfg.recoil_cut_eV) {
                const auto& pinfo = fEventAction->GetLightIon(parentID);
                fRunAction->AddLightIonRecoil(
                    LightIonRecoilRecord{
                        fEventAction->GetEventID(),
                        pinfo.Z, pinfo.A, pinfo.E_birth_eV,
                        Z, A, E_eV, proc, z_um});
            }
        } else if (fEventAction->HasSecondaryNeutron(parentID)) {
            if (in_slab && E_eV >= fCfg.recoil_cut_eV) {
                fRunAction->AddLightIonRecoil(
                    LightIonRecoilRecord{
                        fEventAction->GetEventID(),
                        0, 1, 0.0,
                        Z, A, E_eV, proc, z_um});
            }
        }
        // Kill heavy recoil immediately so W-on-W cascade secondaries are not double-counted
        const_cast<G4Track*>(track)->SetTrackStatus(fStopAndKill);
        return;
    }

    // Secondary emitted light ions (p, d, t, He-3, He-4, or Z<=9)
    if (Z >= 1 && Z <= 9) {
        if (parentID == 1 && proc != "CoulombScat" && proc != "hadElastic") {
            double cos_theta = track->GetVertexMomentumDirection().z();
            fRunAction->AddLightIon(
                LightIonRecord{
                    fEventAction->GetEventID(), trackID, Z, A, E_eV, proc, z_um, cos_theta});
            fEventAction->RegisterLightIon(trackID, LightIonInfo{Z, A, E_eV});
        } else if (fEventAction->HasLightIon(parentID)) {
            // Propagate tracking for rare tertiary light ion
            fEventAction->RegisterLightIon(trackID, LightIonInfo{Z, A, E_eV});
        }
        return;
    }

    // Secondary neutron (Z == 0, A == 1)
    if (Z == 0 && A == 1 && parentID == 1) {
        fEventAction->RegisterSecondaryNeutron(trackID);
        return;
    }
}
