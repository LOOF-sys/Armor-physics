// "Circuitry" mode: an OpenROAD-style digital physical-design flow (netlist ->
// floorplan -> placement -> CTS -> routing -> timing -> GDSII) plus logic
// simulation, running natively on Windows with a Dear ImGui interface.
#pragma once

namespace circuit {

class Workspace {
public:
    Workspace();
    ~Workspace();
    Workspace(const Workspace&) = delete;
    Workspace& operator=(const Workspace&) = delete;

    // Draws the whole Circuitry mode with Dear ImGui inside the given screen
    // rectangle (pixels). Called once per frame between ImGui::NewFrame() and
    // ImGui::Render() while the app is in Circuitry mode.
    void draw(float x, float y, float width, float height);

private:
    struct Impl;
    Impl* impl_;
};

} // namespace circuit
