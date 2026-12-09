#include "PrimaryGeneratorAction.hh"
#include "G4Event.hh"
#include "G4ParticleGun.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"

PrimaryGeneratorAction::PrimaryGeneratorAction(const RunConfig& cfg) {
    fGun = new G4ParticleGun(1);
    fGun->SetParticleDefinition(G4Proton::ProtonDefinition());
    fGun->SetParticleEnergy(cfg.energy_MeV * MeV);
    fGun->SetParticlePosition(G4ThreeVector(0., 0., -1.0 * mm));
    fGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() {
    delete fGun;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
    fGun->GeneratePrimaryVertex(event);
}
