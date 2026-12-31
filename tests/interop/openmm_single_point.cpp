#include "OpenMM.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMM;

namespace {

bool read_coordinates(const std::string& path, int expected, std::vector<Vec3>& positions) {
    std::ifstream input(path);
    if (!input) {
        return false;
    }
    int count = 0;
    if (!(input >> count) || count != expected) {
        return false;
    }
    positions.resize(count);
    for (Vec3& position : positions) {
        if (!(input >> position[0] >> position[1] >> position[2])) {
            return false;
        }
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--version") {
        std::cout << "OpenMM " << Platform::getOpenMMVersion() << '\n';
        return 0;
    }
    if (argc != 4) {
        std::cerr << "usage: openmm_single_point SYSTEM.xml COORDINATES.txt OUTPUT.json\n";
        return 2;
    }
    try {
        std::ifstream xml_input(argv[1]);
        if (!xml_input) {
            throw std::runtime_error("cannot open System XML");
        }
        const std::unique_ptr<System> system_owner(XmlSerializer::deserialize<System>(xml_input));
        System& system = *system_owner;
        std::vector<Vec3> positions;
        if (!read_coordinates(argv[2], system.getNumParticles(), positions)) {
            throw std::runtime_error("coordinate count or format does not match the System");
        }
        VerletIntegrator integrator(0.001);
        Context context(system, integrator, Platform::getPlatformByName("Reference"));
        context.setPositions(positions);
        context.computeVirtualSites();
        State state = context.getState(State::Energy | State::Forces);
        const std::vector<Vec3> forces = state.getForces();

        std::ofstream output(argv[3]);
        if (!output) {
            throw std::runtime_error("cannot open output JSON");
        }
        output << std::setprecision(17);
        output << "{\"energy_kj_per_mol\":" << state.getPotentialEnergy() << ",\"forces_kj_per_mol_nm\":[";
        for (std::size_t index = 0; index < forces.size(); ++index) {
            if (index != 0) {
                output << ',';
            }
            if (system.isVirtualSite(static_cast<int>(index))) {
                output << "0,0,0";
            } else {
                output << forces[index][0] << ',' << forces[index][1] << ',' << forces[index][2];
            }
        }
        output << "]}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
