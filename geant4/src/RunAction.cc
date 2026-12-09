#include "RunAction.hh"
#include "G4Run.hh"

RunAction::RunAction(const RunConfig& cfg, OutputCollector* collector)
    : fCfg(cfg), fCollector(collector) {}

void RunAction::BeginOfRunAction(const G4Run*) {
    if (IsMaster()) {
        fCollector->MarkStart();
    }
    fRecoils.clear();
    fLightIons.clear();
    fLiRecoils.clear();
    fStats = RunStats{};
    fRecoils.reserve(10000);
}

void RunAction::EndOfRunAction(const G4Run*) {
    // In MT mode, workers merge into collector; in Serial mode, IsMaster() is true on the single thread.
    if (!fRecoils.empty() || !fLightIons.empty() || !fLiRecoils.empty() || fStats.primary_steps_in_foil > 0) {
        fCollector->MergeWorker(
            std::move(fRecoils),
            std::move(fLightIons),
            std::move(fLiRecoils),
            fStats);
    }
    if (IsMaster()) {
        fCollector->WriteAll();
    }
}
