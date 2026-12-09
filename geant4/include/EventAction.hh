#pragma once
#include "globals.hh"
#include "G4UserEventAction.hh"
#include <unordered_map>
#include <unordered_set>

struct LightIonInfo {
    int Z;
    int A;
    double E_birth_eV;
};

class EventAction : public G4UserEventAction {
public:
    EventAction() = default;
    ~EventAction() override = default;

    void BeginOfEventAction(const G4Event* event) override;
    void EndOfEventAction(const G4Event* event) override {}

    long GetEventID() const { return fEventID; }
    bool PrimaryExited() const { return fPrimaryExited; }
    void SetPrimaryExited(bool v) { fPrimaryExited = v; }

    void RegisterLightIon(G4int trackID, const LightIonInfo& info) {
        fLightIonMap[trackID] = info;
    }
    bool HasLightIon(G4int trackID) const {
        return fLightIonMap.find(trackID) != fLightIonMap.end();
    }
    const LightIonInfo& GetLightIon(G4int trackID) const {
        return fLightIonMap.at(trackID);
    }

    void RegisterSecondaryNeutron(G4int trackID) {
        fSecondaryNeutrons.insert(trackID);
    }
    bool HasSecondaryNeutron(G4int trackID) const {
        return fSecondaryNeutrons.find(trackID) != fSecondaryNeutrons.end();
    }

private:
    long fEventID = 0;
    bool fPrimaryExited = false;
    std::unordered_map<G4int, LightIonInfo> fLightIonMap;
    std::unordered_set<G4int> fSecondaryNeutrons;
};
