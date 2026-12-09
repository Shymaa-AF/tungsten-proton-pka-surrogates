#pragma once
#include "G4UserSteppingAction.hh"
#include "Config.hh"

class DetectorConstruction;
class RunAction;
class EventAction;

class SteppingAction : public G4UserSteppingAction {
public:
    SteppingAction(
        const RunConfig& cfg,
        const DetectorConstruction* det,
        RunAction* runAction,
        EventAction* eventAction);
    ~SteppingAction() override = default;

    void UserSteppingAction(const G4Step* step) override;

private:
    RunConfig fCfg;
    double fZmax = 15.0;
    const DetectorConstruction* fDet = nullptr;
    RunAction* fRunAction = nullptr;
    EventAction* fEventAction = nullptr;
};
