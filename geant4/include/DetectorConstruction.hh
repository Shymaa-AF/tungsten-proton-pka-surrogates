#pragma once
#include "G4VUserDetectorConstruction.hh"
#include "Config.hh"

class G4LogicalVolume;
class G4VPhysicalVolume;

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    explicit DetectorConstruction(const RunConfig& cfg);
    ~DetectorConstruction() override = default;

    G4VPhysicalVolume* Construct() override;
    G4LogicalVolume* GetFoilLV() const { return fFoilLV; }

private:
    RunConfig fCfg;
    G4LogicalVolume* fFoilLV = nullptr;
};
