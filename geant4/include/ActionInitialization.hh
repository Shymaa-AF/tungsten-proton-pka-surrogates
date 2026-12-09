#pragma once
#include "G4VUserActionInitialization.hh"
#include "Config.hh"

class DetectorConstruction;
class OutputCollector;

class ActionInitialization : public G4VUserActionInitialization {
public:
    ActionInitialization(
        const RunConfig& cfg,
        const DetectorConstruction* det,
        OutputCollector* collector);
    ~ActionInitialization() override = default;

    void BuildForMaster() const override;
    void Build() const override;

private:
    RunConfig fCfg;
    const DetectorConstruction* fDet = nullptr;
    OutputCollector* fCollector = nullptr;
};
