#include "SteppingAction.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "RunAction.hh"
#include "G4LogicalVolume.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include <algorithm>
#include <cmath>

SteppingAction::SteppingAction(
    const RunConfig& cfg,
    const DetectorConstruction* det,
    RunAction* runAction,
    EventAction* eventAction)
    : fCfg(cfg),
      fZmax(cfg.zmax_um > 0.0 ? cfg.zmax_um : cfg.thickness_um),
      fDet(det),
      fRunAction(runAction),
      fEventAction(eventAction) {}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    const G4StepPoint* pre = step->GetPreStepPoint();
    const G4StepPoint* post = step->GetPostStepPoint();
    if (!pre->GetTouchableHandle()->GetVolume()) return;

    const G4LogicalVolume* preLV = pre->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
    if (preLV != fDet->GetFoilLV()) return;

    const G4Track* track = step->GetTrack();
    G4int trackID = track->GetTrackID();

    double pre_z = pre->GetPosition().z() / um;
    double post_z = post->GetPosition().z() / um;

    if (trackID == 1) {
        fRunAction->IncPrimarySteps();

        double pre_E_MeV = pre->GetKineticEnergy() / MeV;
        double post_E_MeV = post->GetKineticEnergy() / MeV;
        double ds_um = step->GetStepLength() / um;

        // Track-length-weighted mean proton energy inside [zmin, zmax]
        double z_lo = std::min(pre_z, post_z);
        double z_hi = std::max(pre_z, post_z);
        double ov_lo = std::max(z_lo, fCfg.zmin_um);
        double ov_hi = std::min(z_hi, fZmax);
        if (ds_um > 0.0) {
            double frac = 0.0;
            if (z_hi > z_lo) {
                if (ov_hi > ov_lo) frac = (ov_hi - ov_lo) / (z_hi - z_lo);
            } else if (pre_z >= fCfg.zmin_um && pre_z < fZmax) {
                frac = 1.0;
            }
            if (frac > 0.0) {
                fRunAction->AddSlabEnergy(0.5 * (pre_E_MeV + post_E_MeV), ds_um * frac);
            }
        }

        // Record exit energy crossing z = zmax in forward direction
        if (!fEventAction->PrimaryExited() && pre_z < fZmax && post_z >= fZmax - 1e-7) {
            double exit_E = post_E_MeV;
            if (post_z > pre_z + 1e-12) {
                double f = (fZmax - pre_z) / (post_z - pre_z);
                f = std::clamp(f, 0.0, 1.0);
                exit_E = pre_E_MeV + f * (post_E_MeV - pre_E_MeV);
            }
            fRunAction->AddExitEnergy(exit_E);
            fEventAction->SetPrimaryExited(true);
        }

        // Process count inside slab
        if (post_z >= fCfg.zmin_um && post_z < fZmax) {
            const G4VProcess* p = post->GetProcessDefinedStep();
            if (p) fRunAction->IncSlabProc(p->GetProcessName());
        }

        // Diagnostic check: did any step deposit NIEL >= recoil_cut without producing a heavy recoil track?
        double niel_eV = step->GetNonIonizingEnergyDeposit() / eV;
        if (niel_eV >= fCfg.recoil_cut_eV && post_z >= fCfg.zmin_um && post_z < fZmax) {
            bool has_heavy_sec = false;
            const auto* secs = step->GetSecondaryInCurrentStep();
            if (secs) {
                for (const G4Track* s : *secs) {
                    if (s->GetDefinition()->GetAtomicNumber() >= 10 &&
                        (s->GetKineticEnergy() / eV) >= fCfg.recoil_cut_eV) {
                        has_heavy_sec = true;
                        break;
                    }
                }
            }
            if (!has_heavy_sec) {
                fRunAction->AddUntrackedNIEL(niel_eV);
            }
        }
    } else if (fEventAction->HasLightIon(trackID)) {
        double niel_eV = step->GetNonIonizingEnergyDeposit() / eV;
        if (niel_eV >= fCfg.recoil_cut_eV && post_z >= fCfg.zmin_um && post_z < fZmax) {
            bool has_heavy_sec = false;
            const auto* secs = step->GetSecondaryInCurrentStep();
            if (secs) {
                for (const G4Track* s : *secs) {
                    if (s->GetDefinition()->GetAtomicNumber() >= 10 &&
                        (s->GetKineticEnergy() / eV) >= fCfg.recoil_cut_eV) {
                        has_heavy_sec = true;
                        break;
                    }
                }
            }
            if (!has_heavy_sec) {
                fRunAction->IncLiUntrackedNIEL();
            }
        }
    }
}
