#include "DetectorConstruction.hh"
#include "G4Box.hh"
#include "G4Element.hh"
#include "G4Isotope.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"

DetectorConstruction::DetectorConstruction(const RunConfig& cfg)
    : fCfg(cfg) {}

G4VPhysicalVolume* DetectorConstruction::Construct() {
    auto* nist = G4NistManager::Instance();
    auto* worldMat = nist->FindOrBuildMaterial("G4_Galactic");

    // Natural Tungsten: 19.35 g/cm3, exact 5-isotope natural abundances (Paper 4)
    auto* isoW180 = new G4Isotope("W180", 74, 180, 179.9467040 * g / mole);
    auto* isoW182 = new G4Isotope("W182", 74, 182, 181.9482042 * g / mole);
    auto* isoW183 = new G4Isotope("W183", 74, 183, 182.9502230 * g / mole);
    auto* isoW184 = new G4Isotope("W184", 74, 184, 183.9509312 * g / mole);
    auto* isoW186 = new G4Isotope("W186", 74, 186, 185.9543641 * g / mole);

    auto* elW = new G4Element("NaturalTungsten", "W", 5);
    elW->AddIsotope(isoW180, 0.12 * perCent);
    elW->AddIsotope(isoW182, 26.50 * perCent);
    elW->AddIsotope(isoW183, 14.31 * perCent);
    elW->AddIsotope(isoW184, 30.64 * perCent);
    elW->AddIsotope(isoW186, 28.43 * perCent);

    auto* matW = new G4Material("NaturalW", 19.35 * g / cm3, 1);
    matW->AddElement(elW, 1);

    // World box: 2 cm x 2 cm x 2 cm vacuum
    auto* solidWorld = new G4Box("World", 1.0 * cm, 1.0 * cm, 1.0 * cm);
    auto* logicWorld = new G4LogicalVolume(solidWorld, worldMat, "World");
    auto* physWorld = new G4PVPlacement(
        nullptr, G4ThreeVector(), logicWorld, "World", nullptr, false, 0, false);

    // Foil slab: 1 cm x 1 cm x thickness_um, front face at z = 0, back face at z = thickness
    G4double thick = fCfg.thickness_um * um;
    auto* solidFoil = new G4Box("WFoil", 0.5 * cm, 0.5 * cm, 0.5 * thick);
    fFoilLV = new G4LogicalVolume(solidFoil, matW, "WFoil");
    new G4PVPlacement(
        nullptr, G4ThreeVector(0., 0., 0.5 * thick), fFoilLV, "WFoil", logicWorld, false, 0, false);

    return physWorld;
}
