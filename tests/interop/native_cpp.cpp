// Acceptance program for the C++ wrapper. Usage: native_cpp FIXTURES OUTPUT_DIR
#include "molecular_sdk.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>

using namespace molecular_sdk;

#define CHECK(condition)                                                                           \
    do {                                                                                           \
        if (!(condition)) {                                                                        \
            std::fprintf(stderr, "line %d: %s failed\n", __LINE__, #condition);                    \
            return 1;                                                                              \
        }                                                                                          \
    } while (false)

static int run(const std::string &fixtures, const std::string &output) {
    const Structure structure(fixtures + "/box.gro");
    const auto atoms = structure.select("index < 3");
    CHECK(atoms.size() == 3 && structure.atom(0).name != nullptr);

    std::optional<Frame> kept;
    std::vector<double> first;
    std::size_t frames = 0;
    {
        Reader reader(fixtures + "/run.xtc");
        Writer writer(output + "/copy.dcd");
        while (auto frame = reader.next()) {
            if (!kept) {
                kept = *frame;
                const Vectors positions = kept->positions();
                first.assign(positions.data(), positions.data() + 3 * positions.rows());
            }
            // run.xtc has a cell that DCD cannot orient; write without it.
            frame->set_cell(std::nullopt);
            writer.write(*frame);
            ++frames;
        }
        CHECK(!reader.structure());
        CHECK(writer.finish() == frames && frames == 100);
    }
    // The first frame outlives the reader, and clearing the cell of a later
    // handle did not reach it.
    CHECK(kept->cell().has_value() && kept->step() == 0);
    CHECK(std::memcmp(kept->positions().data(), first.data(), first.size() * sizeof(double)) == 0);

    Reader copy(output + "/copy.dcd");
    auto frame = copy.next();
    CHECK(frame && !frame->cell() && frame->step() == 0);
    for (std::size_t index = 0; index < first.size(); ++index) {
        CHECK(std::abs(frame->positions().data()[index] - first[index]) < 1e-6);
    }
    Reader netcdf(fixtures + "/amber/engine.nc");
    CHECK(netcdf.skip(2) == 2 && netcdf.next()->particle_count() == 31 && netcdf.skip(9) == 0);
    const auto fit = superpose(frame->positions(), kept->positions());
    CHECK(fit.rmsd_nm < 1e-6);
    CHECK(frame->select(atoms).particle_count() == 3);

    Frame changed = *kept;
    changed.set_step(5);
    CHECK(kept->step() == 0 && changed.step() == 5);
    changed = *kept;
    CHECK(changed.step() == 0 && changed.positions().data() == kept->positions().data());
    CHECK(!changed.velocities());

    try {
        structure.select("bogus");
        CHECK(false);
    } catch (const Error &error) {
        CHECK(error.status() == MOL_ERROR_DATA);
        CHECK(std::string(error.what()).find("bogus") != std::string::npos);
        CHECK(error.json().find("\"line\"") != std::string::npos);
    }
    try {
        changed.set_forces({1.0});
        CHECK(false);
    } catch (const std::invalid_argument &) {
    }
    SystemOptions options;
    options.coordinates = fixtures + "/amber/solvated.inpcrd";
    std::optional<System> system(std::in_place, fixtures + "/amber/solvated.prmtop", options);
    CHECK(system->particle_count() == 1546 && system->charges().size() == 1546);
    CHECK(system->lj_sigma().size() == 81 && system->lj_types()[0] < system->lj_type_count());
    CHECK(system->bonds().size() == 2 * 1545 && system->constraints().size() == 0);
    CHECK(system->exclusions().size() == 2 * 1581 && system->exceptions().size() == 41);
    CHECK(system->virtual_site_count() == 0 && system->constraint_lengths().size() == 0);
    CHECK(system->settings().electrostatics == MOL_UNKNOWN);
    for (const auto &warning : system->warnings()) {
        CHECK(!warning.empty());
    }
    std::vector<double> displacement{2.0, 0.0, 0.0};
    minimum_image(displacement, *system->cell());
    CHECK(std::abs(displacement[0] - (2.0 - system->cell()->vectors_nm[0])) < 1e-12);
    const Structure names = system->structure();
    const auto coordinates = system->frame();
    system.reset();
    CHECK(names.select("water").size() == 1524 && coordinates->particle_count() == 1546);
    try {
        System missing(fixtures + "/box.gro");
        CHECK(false);
    } catch (const Error &error) {
        CHECK(error.status() == MOL_ERROR_UNSUPPORTED);
    }
    ConvertOptions conversion;
    conversion.input.coordinates = fixtures + "/amber/ala-dipeptide.inpcrd";
    conversion.output_coordinates = output + "/cpp-converted.gro";
    conversion.allowed_losses = {"structural-metadata", "bond-orders", "dihedral-kind"};
    const std::string xml = output + "/cpp-converted.xml";
    const Conversion converted =
        convert_system(fixtures + "/amber/ala-dipeptide.prmtop", xml, conversion);
    CHECK(converted.report_json.front() == '{' && converted.atom_order.empty());
    CHECK(!converted.warnings.empty() && System(xml).particle_count() == 22);
    try {
        convert_system(fixtures + "/amber/ala-dipeptide.prmtop", xml, conversion);
        CHECK(false);
    } catch (const Error &error) {
        CHECK(error.status() == MOL_ERROR_IO);
    }
    std::cout << "C++ wrapper ok\n";
    return 0;
}

int main(int argc, char **argv) {
    CHECK(argc == 3);
    try {
        return run(argv[1], argv[2]);
    } catch (const std::exception &error) {
        std::cerr << "unexpected exception: " << error.what() << '\n';
        return 1;
    }
}
