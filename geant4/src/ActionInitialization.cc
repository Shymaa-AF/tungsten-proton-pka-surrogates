#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "OutputCollector.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"
#include "TrackingAction.hh"

ActionInitialization::ActionInitialization(
    const RunConfig& cfg,
    const DetectorConstruction* det,
    OutputCollector* collector)
    : fCfg(cfg), fDet(det), fCollector(collector) {}

void ActionInitialization::BuildForMaster() const {
    SetUserAction(new RunAction(fCfg, fCollector));
}

void ActionInitialization::Build() const {
    SetUserAction(new PrimaryGeneratorAction(fCfg));
    auto* runAction = new RunAction(fCfg, fCollector);
    auto* eventAction = new EventAction();
    SetUserAction(runAction);
    SetUserAction(eventAction);
    SetUserAction(new TrackingAction(fCfg, runAction, eventAction));
    SetUserAction(new SteppingAction(fCfg, fDet, runAction, eventAction));
}
