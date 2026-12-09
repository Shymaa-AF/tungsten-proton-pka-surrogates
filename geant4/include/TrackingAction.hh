#pragma once
#include "G4UserTrackingAction.hh"
#include "Config.hh"

class RunAction;
class EventAction;

class TrackingAction : public G4UserTrackingAction {
public:
    TrackingAction(const RunConfig& cfg, RunAction* runAction, EventAction* eventAction);
    ~TrackingAction() override = default;

    void PreUserTrackingAction(const G4Track* track) override;

private:
    RunConfig fCfg;
    double fZmax = 15.0;
    RunAction* fRunAction = nullptr;
    EventAction* fEventAction = nullptr;
};
