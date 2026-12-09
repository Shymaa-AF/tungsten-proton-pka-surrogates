#include "EventAction.hh"
#include "G4Event.hh"

void EventAction::BeginOfEventAction(const G4Event* event) {
    fEventID = event->GetEventID();
    fPrimaryExited = false;
    fLightIonMap.clear();
    fSecondaryNeutrons.clear();
}
