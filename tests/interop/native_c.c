/* Acceptance program for the C ABI. Usage: native_c FIXTURES OUTPUT_DIR */
#include "molecular_sdk.h"

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* The DLPack structures, declared here independently of the library. */
typedef struct { int32_t device_type, device_id; } DLDevice;
typedef struct { uint8_t code, bits; uint16_t lanes; } DLDataType;
typedef struct {
    void *data;
    DLDevice device;
    int32_t ndim;
    DLDataType dtype;
    int64_t *shape;
    int64_t *strides;
    uint64_t byte_offset;
} DLTensor;
typedef struct DLManagedTensor {
    DLTensor dl_tensor;
    void *manager_ctx;
    void (*deleter)(struct DLManagedTensor *);
} DLManagedTensor;
typedef struct DLManagedTensorVersioned {
    struct { uint32_t major, minor; } version;
    void *manager_ctx;
    void (*deleter)(struct DLManagedTensorVersioned *);
    uint64_t flags;
    DLTensor dl_tensor;
} DLManagedTensorVersioned;

static void require(int condition, const char *text, int line) {
    if (!condition) {
        const char *error = mol_last_error();
        fprintf(stderr, "line %d: %s failed (last error: %s)\n", line, text,
                error ? error : "none");
        exit(1);
    }
}
#define CHECK(condition) require((condition), #condition, __LINE__)
#define OK(call) CHECK((call) == MOL_OK)

static char *join(const char *directory, const char *name) {
    size_t length = strlen(directory) + strlen(name) + 2;
    char *path = malloc(length);
    CHECK(path != NULL);
    snprintf(path, length, "%s/%s", directory, name);
    return path;
}

static void check_tensor(const DLTensor *tensor, int64_t rows) {
    CHECK(tensor->ndim == 2 && tensor->shape[0] == rows && tensor->shape[1] == 3);
    CHECK(tensor->strides[0] == 3 && tensor->strides[1] == 1);
    CHECK(tensor->device.device_type == 1 && tensor->device.device_id == 0);
    CHECK(tensor->dtype.code == 2 && tensor->dtype.bits == 64 && tensor->dtype.lanes == 1);
    CHECK(tensor->byte_offset == 0);
}

static void lifetimes(const char *fixtures) {
    char *path = join(fixtures, "run.xtc");
    mol_reader *reader = NULL;
    mol_frame *first = NULL, *second = NULL;
    OK(mol_reader_open(path, NULL, &reader));
    OK(mol_reader_next(reader, &first));
    size_t count = mol_frame_particle_count(first);
    CHECK(count == 12);
    const double *data = mol_frame_positions(first);
    double saved[36];
    memcpy(saved, data, sizeof saved);

    DLManagedTensorVersioned *view = NULL;
    OK(mol_frame_dlpack(first, MOL_FIELD_POSITIONS, &view));
    CHECK(view->dl_tensor.data == (const void *)data);
    CHECK(view->version.major == 1 && (view->flags & 1u) == 1u);
    check_tensor(&view->dl_tensor, 12);
    DLManagedTensor *copy = NULL;
    OK(mol_frame_dlpack_copy(first, MOL_FIELD_POSITIONS, &copy));
    CHECK(copy->dl_tensor.data != (const void *)data);
    check_tensor(&copy->dl_tensor, 12);

    /* A later read must not touch the first frame. */
    OK(mol_reader_next(reader, &second));
    CHECK(mol_frame_positions(second) != data);
    CHECK(memcmp(saved, data, sizeof saved) == 0);
    CHECK(memcmp(saved, mol_frame_positions(second), sizeof saved) != 0);

    /* Neither may a write through a handle that shares the data. */
    mol_frame *shared = NULL;
    OK(mol_frame_share(first, &shared));
    CHECK(mol_frame_positions(shared) == data);
    double zeros[36] = {0};
    OK(mol_frame_set_positions(shared, zeros));
    CHECK(mol_frame_positions(shared)[0] == 0.0 && data[0] == saved[0]);

    mol_reader_free(reader);
    mol_frame_free(first);
    mol_frame_free(shared);
    CHECK(memcmp(saved, view->dl_tensor.data, sizeof saved) == 0);
    ((double *)copy->dl_tensor.data)[0] = 42.0;
    CHECK(((const double *)view->dl_tensor.data)[0] == saved[0]);
    view->deleter(view);
    copy->deleter(copy);
    mol_frame_free(second);
    free(path);
}

static void buffer_reuse(const char *fixtures) {
    char *path = join(fixtures, "run.xtc");
    mol_reader *reader = NULL;
    mol_frame *frame = NULL;
    OK(mol_reader_open(path, NULL, &reader));
    int64_t step = -1, frames = 0;
    double time = 0.0;
    for (;;) {
        OK(mol_reader_next(reader, &frame));
        if (frame == NULL) {
            break;
        }
        CHECK(mol_frame_step(frame, &step) && step == 50 * frames);
        CHECK(mol_frame_time(frame, &time) && fabs(time - 0.1 * (double)frames) < 1e-5);
        CHECK(mol_frame_velocities(frame) == NULL && mol_frame_forces(frame) == NULL);
        mol_frame_free(frame);
        ++frames;
    }
    CHECK(frames == 100);
    OK(mol_reader_next(reader, &frame));
    CHECK(frame == NULL);
    mol_structure *names = NULL;
    OK(mol_reader_structure(reader, &names));
    CHECK(names == NULL);
    mol_reader_free(reader);
    free(path);
}

static void mmcif_structure(const char *fixtures) {
    char *path = join(fixtures, "mmcif/1ubq.cif");
    mol_structure *structure = NULL;
    OK(mol_structure_open(path, NULL, &structure));
    CHECK(mol_structure_particle_count(structure) == 660);
    mol_atom atom;
    OK(mol_structure_atom(structure, 0, &atom));
    CHECK(atom.name != NULL && strcmp(atom.name, "N") == 0);
    CHECK(atom.chain != NULL && strcmp(atom.chain, "A") == 0);
    CHECK(atom.has_residue_number && atom.residue_number == 1);
    CHECK(atom.has_serial && atom.serial == 1);
    mol_structure_free(structure);
    free(path);
}

static void select_and_write(const char *fixtures, const char *output) {
    char *structure_path = join(fixtures, "box.gro");
    char *trajectory_path = join(fixtures, "engine.trr");
    char *written_path = join(output, "selected.gro");
    char *trr_path = join(output, "copy.trr");
    mol_structure *structure = NULL;
    OK(mol_structure_open(structure_path, NULL, &structure));
    CHECK(mol_structure_particle_count(structure) == 12);
    mol_atom atom;
    OK(mol_structure_atom(structure, 3, &atom));
    CHECK(atom.name != NULL && atom.residue_name != NULL && atom.has_residue_number);
    CHECK(atom.chain == NULL);
    CHECK(mol_structure_atom(structure, 12, &atom) == MOL_ERROR_ARGUMENT);
    uint32_t *atoms = NULL;
    size_t count = 0;
    OK(mol_structure_select(structure, "index 1:3 or index == 7", false, &atoms, &count));
    CHECK(count == 4 && atoms[0] == 1 && atoms[3] == 7);

    mol_reader *reader = NULL;
    mol_frame *frame = NULL, *selected = NULL;
    OK(mol_reader_open(structure_path, NULL, &reader));
    OK(mol_reader_next(reader, &frame));
    OK(mol_frame_select(frame, atoms, count, &selected));
    CHECK(mol_frame_particle_count(selected) == 4);
    CHECK(memcmp(mol_frame_positions(selected), mol_frame_positions(frame) + 3,
                 9 * sizeof(double)) == 0);
    uint32_t outside = 12;
    mol_frame *none = selected;
    CHECK(mol_frame_select(frame, &outside, 1, &none) == MOL_ERROR_DATA && none == NULL);
    mol_indexes_free(atoms, count);

    mol_writer *writer = NULL;
    uint64_t frames = 0;
    OK(mol_writer_create(written_path, NULL, &writer));
    CHECK(mol_writer_write(writer, frame, NULL) == MOL_ERROR_UNSUPPORTED);
    OK(mol_writer_write(writer, frame, structure));
    OK(mol_writer_finish(writer, &frames));
    CHECK(frames == 1);
    CHECK(mol_writer_write(writer, frame, structure) == MOL_ERROR_ARGUMENT);
    mol_writer_free(writer);
    writer = NULL;
    CHECK(mol_writer_create(written_path, NULL, &writer) == MOL_ERROR_IO && writer == NULL);
    mol_frame_free(frame);
    mol_frame_free(selected);
    mol_reader_free(reader);
    mol_structure_free(structure);

    /* Velocities and forces survive a TRR copy in double precision. */
    mol_write_options options = {0};
    options.struct_size = sizeof options;
    options.trr_double = true;
    OK(mol_reader_open(trajectory_path, NULL, &reader));
    OK(mol_reader_next(reader, &frame));
    OK(mol_writer_create(trr_path, &options, &writer));
    OK(mol_writer_write(writer, frame, NULL));
    OK(mol_writer_finish(writer, NULL));
    mol_writer_free(writer);
    mol_reader_free(reader);
    mol_frame *back = NULL;
    OK(mol_reader_open(trr_path, NULL, &reader));
    OK(mol_reader_next(reader, &back));
    size_t bytes = 3 * mol_frame_particle_count(frame) * sizeof(double);
    CHECK(memcmp(mol_frame_velocities(back), mol_frame_velocities(frame), bytes) == 0);
    CHECK(memcmp(mol_frame_forces(back), mol_frame_forces(frame), bytes) == 0);
    mol_frame_free(frame);
    mol_frame_free(back);
    mol_reader_free(reader);
    free(structure_path);
    free(trajectory_path);
    free(written_path);
    free(trr_path);
}

static void errors(const char *fixtures) {
    mol_reader *reader = (mol_reader *)&reader;
    CHECK(mol_reader_open("/does/not/exist.xtc", NULL, &reader) == MOL_ERROR_IO);
    CHECK(reader == NULL && strstr(mol_last_error(), "exist.xtc") != NULL);
    CHECK(mol_reader_open(NULL, NULL, &reader) == MOL_ERROR_ARGUMENT);
    CHECK(mol_reader_open("x", NULL, NULL) == MOL_ERROR_ARGUMENT);
    char *xyz = join(fixtures, "tiny.xyz");
    CHECK(mol_reader_open(xyz, NULL, &reader) == MOL_ERROR_DATA);
    mol_read_options options = {0};
    options.xyz_unit = MOL_UNIT_ANGSTROM;
    CHECK(mol_reader_open(xyz, &options, &reader) == MOL_ERROR_ARGUMENT);
    options.struct_size = sizeof options;
    OK(mol_reader_open(xyz, &options, &reader));
    mol_reader_free(reader);
    mol_structure *structure = NULL;
    OK(mol_structure_open(xyz, &options, &structure));
    uint32_t *atoms = NULL;
    size_t count = 0;
    CHECK(mol_structure_select(structure, "name ==", false, &atoms, &count) == MOL_ERROR_DATA);
    CHECK(atoms == NULL && strstr(mol_last_error_json(), "\"column\"") != NULL);
    OK(mol_structure_select(structure, "none", false, &atoms, &count));
    CHECK(count == 0);
    mol_indexes_free(atoms, count);
    mol_structure_free(structure);
    free(xyz);

    double bad[3] = {0.0, NAN, 0.0};
    mol_frame *frame = NULL;
    CHECK(mol_frame_create(1, bad, &frame) == MOL_ERROR_DATA && frame == NULL);
    CHECK(mol_frame_create(SIZE_MAX, bad, &frame) == MOL_ERROR_DATA);
    CHECK(mol_frame_positions(NULL) == NULL && mol_frame_particle_count(NULL) == 0);
    mol_frame_free(NULL);
    mol_reader_free(NULL);
    mol_writer_free(NULL);
    mol_structure_free(NULL);
    mol_indexes_free(NULL, 0);
}

static void fields_and_geometry(void) {
    double positions[9] = {0.1, 0.5, 0.5, 1.9, 0.5, 0.5, 1.8, 0.5, 0.6};
    mol_frame *frame = NULL;
    OK(mol_frame_create(3, positions, &frame));
    CHECK(!mol_frame_step(frame, NULL) && !mol_frame_cell(frame, NULL, NULL));
    DLManagedTensorVersioned *tensor = NULL;
    CHECK(mol_frame_dlpack(frame, MOL_FIELD_FORCES, &tensor) == MOL_ERROR_UNSUPPORTED);
    CHECK(mol_frame_dlpack(frame, 9, &tensor) == MOL_ERROR_ARGUMENT && tensor == NULL);
    uint32_t bonds[4] = {0, 1, 1, 2};
    CHECK(mol_frame_make_whole(frame, bonds, 2) == MOL_ERROR_DATA);
    double cell[9] = {2, 0, 0, 0, 2, 0, 0, 0, 2}, cell_back[9];
    int32_t flags[3] = {1, 0, -1}, flags_back[3];
    OK(mol_frame_set_cell(frame, cell, flags));
    CHECK(mol_frame_cell(frame, cell_back, flags_back));
    CHECK(memcmp(cell, cell_back, sizeof cell) == 0);
    CHECK(memcmp(flags, flags_back, sizeof flags) == 0);
    OK(mol_frame_set_cell(frame, cell, NULL));
    OK(mol_frame_make_whole(frame, bonds, 2));
    CHECK(fabs(mol_frame_positions(frame)[3] + 0.1) < 1e-12);
    CHECK(fabs(mol_frame_positions(frame)[6] + 0.2) < 1e-12);

    int64_t step = 7, step_back = 0;
    double time = 0.5, time_back = 0.0;
    OK(mol_frame_set_step(frame, &step));
    OK(mol_frame_set_time(frame, &time));
    OK(mol_frame_set_velocities(frame, positions));
    OK(mol_frame_set_forces(frame, positions));
    CHECK(mol_frame_step(frame, &step_back) && step_back == 7);
    CHECK(mol_frame_time(frame, &time_back) && time_back == 0.5);
    CHECK(memcmp(mol_frame_velocities(frame), positions, sizeof positions) == 0);
    OK(mol_frame_set_velocities(frame, NULL));
    CHECK(mol_frame_velocities(frame) == NULL && mol_frame_forces(frame) != NULL);
    mol_frame_free(frame);

    /* A quarter turn about z followed by a shift. */
    double reference[12] = {1, 2, 3, 1, 3, 3, 0, 2, 3, 1, 2, 4};
    double mobile[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    mol_superposition fit;
    OK(mol_superpose(4, mobile, reference, NULL, &fit));
    double rotation[9] = {0, -1, 0, 1, 0, 0, 0, 0, 1};
    for (int i = 0; i < 9; ++i) {
        CHECK(fabs(fit.rotation[i] - rotation[i]) < 1e-12);
    }
    CHECK(fit.unique && fit.rmsd_nm < 1e-12 && fabs(fit.translation_nm[2] - 3.0) < 1e-12);
}

/* A sander trajectory; expected values were printed by ncdump. */
static void amber_netcdf(const char *fixtures) {
    char *path = join(fixtures, "amber/engine.nc");
    mol_reader *reader = NULL;
    mol_frame *frame = NULL;
    OK(mol_reader_open(path, NULL, &reader));
    OK(mol_reader_next(reader, &frame));
    CHECK(mol_frame_particle_count(frame) == 31);
    CHECK(fabs(mol_frame_positions(frame)[0] - 1.74261379) < 1e-8);
    CHECK(fabs(mol_frame_velocities(frame)[0] - 0.234851286 * 2.0455) < 1e-8);
    CHECK(fabs(mol_frame_forces(frame)[1] - 1.15631258 * 41.84) < 1e-6);
    double time = 0.0, cell[9];
    int64_t step = 0;
    int32_t periodic[3];
    CHECK(mol_frame_time(frame, &time) && fabs(time - 5.002) < 1e-6);
    CHECK(!mol_frame_step(frame, &step));
    CHECK(mol_frame_cell(frame, cell, periodic) && fabs(cell[0] - 3.00948029) < 1e-9);
    mol_frame_free(frame);
    mol_reader_free(reader);
    mol_writer *writer = NULL;
    CHECK(mol_writer_create("never-created.nc", NULL, &writer) == MOL_ERROR_UNSUPPORTED);
    free(path);
}

/* Reading every third frame after a skip gives the frames that reading all of
 * them gives, whether or not the format has its own way to skip. */
static void skipping(const char *fixtures) {
    static const char *const names[] = {"run.xtc", "engine.trr", "engine.dcd", "amber/engine.nc"};
    for (size_t i = 0; i < sizeof names / sizeof *names; ++i) {
        char *path = join(fixtures, names[i]);
        mol_reader *all = NULL, *some = NULL;
        mol_frame *expected = NULL, *frame = NULL;
        uint64_t skipped = 0, compared = 0;
        OK(mol_reader_open(path, NULL, &all));
        OK(mol_reader_open(path, NULL, &some));
        OK(mol_reader_skip(some, 1, &skipped));
        CHECK(skipped == 1);
        for (uint64_t index = 0;; ++index) {
            OK(mol_reader_next(all, &expected));
            if (expected == NULL) {
                break;
            }
            if (index % 3 == 1) {
                OK(mol_reader_next(some, &frame));
                size_t bytes = 3 * mol_frame_particle_count(expected) * sizeof(double);
                CHECK(memcmp(mol_frame_positions(frame), mol_frame_positions(expected), bytes) == 0);
                double first = 0.0, second = 0.0;
                CHECK(mol_frame_time(frame, &first) == mol_frame_time(expected, &second));
                CHECK(first == second);
                mol_frame_free(frame);
                OK(mol_reader_skip(some, 2, NULL));
                ++compared;
            }
            mol_frame_free(expected);
        }
        CHECK(compared > 0);
        OK(mol_reader_skip(some, 5, &skipped));
        CHECK(skipped == 0);
        OK(mol_reader_next(some, &frame));
        CHECK(frame == NULL);
        mol_reader_free(all);
        mol_reader_free(some);
        free(path);
    }
    CHECK(mol_reader_skip(NULL, 1, NULL) == MOL_ERROR_ARGUMENT);
}

/* Expected totals come from independent readers of the same files: ParmEd 4.3.1
 * for AMBER, OpenMM 8.5.2 for GROMACS and System XML. */
typedef struct {
    const char *path;
    const char *coordinates;
    const char *mdp;
    size_t atoms, bonds, constraints, exclusions, exceptions, virtual_sites;
    double charge, exception_charge, exception_epsilon;
} system_case;

static void check_pairs(const uint32_t *pairs, size_t count, size_t atoms) {
    CHECK((pairs == NULL) == (count == 0));
    for (size_t i = 0; i < count; ++i) {
        CHECK(pairs[2 * i] < pairs[2 * i + 1] && pairs[2 * i + 1] < atoms);
    }
}

static void check_system(const char *fixtures, const system_case *expected) {
    char *path = join(fixtures, expected->path);
    char *coordinates = expected->coordinates ? join(fixtures, expected->coordinates) : NULL;
    char *mdp = expected->mdp ? join(fixtures, expected->mdp) : NULL;
    mol_system_options options = {0};
    options.struct_size = sizeof options;
    options.coordinates = coordinates;
    options.mdp = mdp;
    mol_system *system = NULL;
    OK(mol_system_open(path, &options, &system));
    size_t atoms = mol_system_particle_count(system);
    CHECK(atoms == expected->atoms);

    const double *charges = mol_system_charges(system);
    double charge = 0.0;
    for (size_t i = 0; i < atoms; ++i) {
        charge += charges[i];
    }
    CHECK(fabs(charge - expected->charge) < 1e-6);

    size_t types = mol_system_lj_type_count(system);
    const uint32_t *type = mol_system_lj_types(system);
    const double *sigma = mol_system_lj_sigma(system);
    const double *epsilon = mol_system_lj_epsilon(system);
    for (size_t i = 0; i < atoms; ++i) {
        CHECK(type[i] < types);
    }
    for (size_t i = 0; i < types; ++i) {
        for (size_t j = 0; j < types; ++j) {
            CHECK(sigma[i * types + j] == sigma[j * types + i]);
            CHECK(epsilon[i * types + j] == epsilon[j * types + i]);
        }
    }

    size_t bonds = 0, constraints = 0, lengths = 0, exclusions = 0, exceptions = 0;
    const uint32_t *pairs = mol_system_bonds(system, &bonds);
    check_pairs(pairs, bonds, atoms);
    CHECK(bonds == expected->bonds);
    pairs = mol_system_constraints(system, &constraints);
    check_pairs(pairs, constraints, atoms);
    CHECK(constraints == expected->constraints);
    (void)mol_system_constraint_lengths(system, &lengths);
    CHECK(lengths == constraints);
    const uint32_t *excluded = mol_system_exclusions(system, &exclusions);
    check_pairs(excluded, exclusions, atoms);
    CHECK(exclusions == expected->exclusions);

    const mol_pair_exception *exception = mol_system_exceptions(system, &exceptions);
    CHECK(sizeof *exception == 32 && exceptions == expected->exceptions);
    double exception_charge = 0.0, exception_epsilon = 0.0;
    for (size_t i = 0, k = 0; i < exceptions; ++i) {
        const uint32_t *pair = exception[i].atoms;
        CHECK(pair[0] < pair[1] && pair[1] < atoms);
        /* Both lists are sorted, so one pass finds common pairs. */
        while (k < exclusions && (excluded[2 * k] < pair[0] ||
                                  (excluded[2 * k] == pair[0] && excluded[2 * k + 1] < pair[1]))) {
            ++k;
        }
        CHECK(k == exclusions || excluded[2 * k] != pair[0] || excluded[2 * k + 1] != pair[1]);
        exception_charge += exception[i].charge_product_e2;
        exception_epsilon += exception[i].epsilon_kj_per_mol;
    }
    CHECK(fabs(exception_charge - expected->exception_charge) < 1e-6);
    CHECK(fabs(exception_epsilon - expected->exception_epsilon) < 1e-5);
    CHECK(mol_system_virtual_site_count(system) == expected->virtual_sites);

    mol_frame *frame = NULL;
    OK(mol_system_frame(system, &frame));
    CHECK((frame != NULL) == (coordinates != NULL));
    CHECK(frame == NULL || mol_frame_particle_count(frame) == atoms);
    mol_structure *structure = NULL;
    OK(mol_system_structure(system, &structure));
    CHECK(mol_structure_particle_count(structure) == atoms);
    mol_system_free(system);
    /* Both handles outlive the system. */
    mol_atom atom;
    OK(mol_structure_atom(structure, atoms - 1, &atom));
    CHECK(atom.name != NULL && (frame == NULL || isfinite(mol_frame_positions(frame)[0])));
    mol_structure_free(structure);
    mol_frame_free(frame);
    free(path);
    free(coordinates);
    free(mdp);
}

static void system_parameters(const char *fixtures) {
    char *path = join(fixtures, "amber/solvated.prmtop");
    mol_system *system = NULL;
    OK(mol_system_open(path, NULL, &system));
    size_t types = mol_system_lj_type_count(system);
    const uint32_t *type = mol_system_lj_types(system);
    const double *sigma = mol_system_lj_sigma(system);
    const double *epsilon = mol_system_lj_epsilon(system);
    CHECK(types == 9 && fabs(mol_system_charges(system)[0] - 0.1123) < 1e-8);
    size_t own = type[0] * types + type[0];
    CHECK(fabs(sigma[own] - 0.2649532787) < 1e-9 && fabs(epsilon[own] - 0.0656888001) < 1e-8);
    size_t hydrogen = type[1545] * types + type[1545];
    CHECK(epsilon[hydrogen] == 0.0);

    /* A prmtop gives the periodic cell but not how interactions are cut off. */
    mol_system_settings settings = {0};
    CHECK(mol_system_get_settings(system, &settings) == MOL_ERROR_ARGUMENT);
    settings.struct_size = sizeof settings;
    OK(mol_system_get_settings(system, &settings));
    CHECK(settings.struct_size == sizeof settings);
    CHECK(settings.combination_rule == MOL_COMBINE_LORENTZ_BERTHELOT);
    CHECK(settings.boundary == MOL_BOUNDARY_PERIODIC);
    CHECK(settings.electrostatics == MOL_UNKNOWN && settings.lj_modifier == MOL_UNKNOWN);
    CHECK(settings.coulomb_modifier == MOL_UNKNOWN && isnan(settings.cutoff_nm));
    CHECK(isnan(settings.pme_beta_per_nm) && settings.pme_order == 0);
    double cell[9];
    int32_t periodic[3];
    CHECK(mol_system_cell(system, cell, periodic) && periodic[2] == 1);
    CHECK(fabs(cell[0] - 2.891182) < 1e-6 && fabs(cell[8] - 2.734645) < 1e-6);

    /* Names and selections work without a separate structure file. */
    mol_structure *structure = NULL;
    OK(mol_system_structure(system, &structure));
    uint32_t *water = NULL;
    size_t count = 0;
    OK(mol_structure_select(structure, "water", false, &water, &count));
    CHECK(count == 1524 && water[0] == 22);
    mol_indexes_free(water, count);
    mol_structure_free(structure);
    mol_system_free(system);
    free(path);

    /* GROMACS: unknown without an mdp file, complete with one. */
    path = join(fixtures, "gromacs/solvated.top");
    char *mdp = join(fixtures, "gromacs/solvated-h-bonds-pme.mdp");
    OK(mol_system_open(path, NULL, &system));
    OK(mol_system_get_settings(system, &settings));
    CHECK(settings.boundary == MOL_UNKNOWN && settings.electrostatics == MOL_UNKNOWN);
    CHECK(!mol_system_cell(system, NULL, NULL));
    mol_system_free(system);
    mol_system_options options = {0};
    options.mdp = mdp;
    CHECK(mol_system_open(path, &options, &system) == MOL_ERROR_ARGUMENT && system == NULL);
    options.struct_size = sizeof options;
    OK(mol_system_open(path, &options, &system));
    OK(mol_system_get_settings(system, &settings));
    CHECK(settings.boundary == MOL_BOUNDARY_PERIODIC);
    CHECK(settings.electrostatics == MOL_ELECTROSTATICS_PME);
    CHECK(settings.lj_modifier == MOL_MODIFIER_NONE);
    CHECK(settings.coulomb_modifier == MOL_MODIFIER_NONE);
    CHECK(fabs(settings.cutoff_nm - 0.9) < 1e-12 && isnan(settings.switch_distance_nm));
    CHECK(settings.pme_grid[0] == 48 && settings.pme_grid[2] == 48 && settings.pme_order == 5);
    /* erfc(beta * cutoff) = ewald-rtol */
    CHECK(fabs(erfc(settings.pme_beta_per_nm * 0.9) - 0.0001343327399405242) < 1e-12);
    mol_system_free(system);
    free(path);
    free(mdp);
}

/* CHARMM needs parameter files and has 1-4 parameters of its own. The PSF and
 * the CHAMBER prmtop describe the same molecule. */
static void charmm_system(const char *fixtures) {
    char *psf = join(fixtures, "charmm/salt-bridge.psf");
    char *crd = join(fixtures, "charmm/salt-bridge.crd");
    char *prm = join(fixtures, "charmm/salt-bridge.prm");
    char *prmtop = join(fixtures, "charmm/salt-bridge.prmtop");
    const char *parameters[] = {prm};
    mol_system_options options = {0};
    options.struct_size = sizeof options;
    options.coordinates = crd;
    options.charmm_parameters = parameters;
    options.charmm_parameter_count = 1;
    mol_system *systems[2] = {NULL, NULL};
    OK(mol_system_open(psf, &options, &systems[0]));
    OK(mol_system_open(prmtop, NULL, &systems[1]));
    double sums[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    for (int k = 0; k < 2; ++k) {
        size_t bonds = 0, exceptions = 0;
        CHECK(mol_system_particle_count(systems[k]) == 155);
        CHECK(mol_system_lj_type_count(systems[k]) == 22);
        (void)mol_system_bonds(systems[k], &bonds);
        const mol_pair_exception *pairs = mol_system_exceptions(systems[k], &exceptions);
        CHECK(bonds == 155 && exceptions == 390);
        for (size_t i = 0; i < exceptions; ++i) {
            sums[k][0] += pairs[i].sigma_nm;
            sums[k][1] += pairs[i].epsilon_kj_per_mol;
        }
    }
    CHECK(fabs(sums[0][0] - sums[1][0]) < 1e-5 && fabs(sums[0][1] - sums[1][1]) < 1e-5);
    mol_system *missing = NULL;
    CHECK(mol_system_open(psf, NULL, &missing) == MOL_ERROR_DATA && missing == NULL);
    mol_system_free(systems[0]);
    mol_system_free(systems[1]);
    free(psf);
    free(crd);
    free(prm);
    free(prmtop);
}

static void local_frame(const char *fixtures) {
    char *path = join(fixtures, "openmm/local-frame.xml");
    mol_system *system = NULL;
    mol_virtual_site site;
    mol_site_frame frame;
    OK(mol_system_open(path, NULL, &system));
    CHECK(mol_system_virtual_site_count(system) == 2);
    OK(mol_system_virtual_site(system, 1, &site));
    CHECK(site.atom == 4 && site.kind == MOL_SITE_LOCAL_FRAME && site.parent_count == 3);
    CHECK(site.weights[0] == 1.0 && site.weights[1] == 0.0 && site.weights[2] == 0.0);
    OK(mol_system_virtual_site_frame(system, 1, &frame));
    CHECK(frame.x_weights[0] == -1.0 && frame.x_weights[1] == 0.5 && frame.x_weights[2] == 0.5);
    CHECK(frame.y_weights[0] == -1.0 && frame.y_weights[1] == 1.0 && frame.y_weights[2] == 0.0);
    CHECK(frame.position_nm[0] == -0.03 && frame.position_nm[1] == 0.0);
    CHECK(frame.position_nm[2] == 0.04);
    mol_system_free(system);
    free(path);
}

static void virtual_sites(const char *fixtures) {
    char *path = join(fixtures, "amber/opc-box.prmtop");
    mol_system *system = NULL;
    mol_virtual_site site;
    OK(mol_system_open(path, NULL, &system));
    OK(mol_system_virtual_site(system, 0, &site));
    CHECK(site.atom == 3 && site.kind == MOL_SITE_LINEAR && site.parent_count == 3);
    CHECK(site.parents[0] == 0 && site.parents[1] == 1 && site.parents[2] == 2);
    CHECK(fabs(site.weights[0] - 0.7045587811) < 1e-6 && site.cross_per_nm == 0.0);
    CHECK(fabs(site.weights[1] - 0.1477206095) < 1e-6 && site.weights[1] == site.weights[2]);
    CHECK(mol_system_virtual_site(system, 432, &site) == MOL_ERROR_ARGUMENT);
    mol_system_free(system);
    free(path);

    path = join(fixtures, "openmm/tip5p-box.xml");
    OK(mol_system_open(path, NULL, &system));
    OK(mol_system_virtual_site(system, 0, &site));
    CHECK(site.atom == 3 && site.kind == MOL_SITE_OUT_OF_PLANE && site.parent_count == 3);
    CHECK(fabs(site.weights[1] + 0.34490826) < 1e-12);
    CHECK(fabs(site.weights[0] - 1.68981652) < 1e-12);
    CHECK(fabs(site.cross_per_nm + 6.4437903) < 1e-12);
    mol_site_frame frame;
    CHECK(mol_system_virtual_site_frame(system, 0, &frame) == MOL_ERROR_ARGUMENT);
    CHECK(fabs(mol_system_constraint_lengths(system, NULL)[0] - 0.09572) < 1e-12);
    mol_system_settings settings = {0};
    settings.struct_size = sizeof settings;
    OK(mol_system_get_settings(system, &settings));
    CHECK(settings.electrostatics == MOL_ELECTROSTATICS_PME);
    CHECK(settings.pme_beta_per_nm == 3.0 && settings.pme_grid[1] == 48);
    mol_system_free(system);
    free(path);
}

/* A pair override must reach the table; the combination rule alone gives 0.35
 * and 0.4472. */
static void pair_override(const char *output) {
    char *path = join(output, "nbfix.top");
    FILE *file = fopen(path, "w");
    CHECK(file != NULL);
    fputs("[ defaults ]\n1 2 yes 0.5 0.8333\n"
          "[ atomtypes ]\nA 6 12.0 0.0 A 0.3 0.2\nB 8 16.0 0.0 A 0.4 1.0\n"
          "[ nonbond_params ]\nA B 1 0.25 0.75\n"
          "[ moleculetype ]\nM 3\n[ atoms ]\n1 A 1 M A1 1 0.5 12.0\n2 B 1 M B1 1 -0.5 16.0\n"
          "[ system ]\nnbfix\n[ molecules ]\nM 1\n",
          file);
    CHECK(fclose(file) == 0);
    mol_system *system = NULL;
    OK(mol_system_open(path, NULL, &system));
    const uint32_t *type = mol_system_lj_types(system);
    CHECK(mol_system_lj_type_count(system) == 2 && type[0] != type[1]);
    size_t mixed = 2 * type[0] + type[1], own = 3 * type[1];
    CHECK(fabs(mol_system_lj_sigma(system)[mixed] - 0.25) < 1e-15);
    CHECK(fabs(mol_system_lj_epsilon(system)[mixed] - 0.75) < 1e-15);
    CHECK(fabs(mol_system_lj_sigma(system)[own] - 0.4) < 1e-15);
    size_t count = 7;
    CHECK(mol_system_bonds(system, &count) == NULL && count == 0);
    mol_system_free(system);
    free(path);
}

static void systems(const char *fixtures, const char *output) {
    static const system_case cases[] = {
        {"amber/ala-dipeptide.prmtop", NULL, NULL,
         22, 21, 0, 57, 41, 0, 0.0, 0.4660176178, 5.4102809606},
        /* The same system with coordinates from a NetCDF restart file. */
        {"amber/ala-dipeptide.prmtop", "amber/ala-dipeptide.ncrst", NULL,
         22, 21, 0, 57, 41, 0, 0.0, 0.4660176178, 5.4102809606},
        {"amber/solvated.prmtop", "amber/solvated.inpcrd", NULL,
         1546, 1545, 0, 1581, 41, 0, 0.0, 0.4660176178, 5.4102809606},
        {"amber/opc-box.prmtop", "amber/opc-box.inpcrd", NULL,
         1728, 1296, 0, 2592, 0, 432, 0.0000023707, 0.0, 0.0},
        {"gromacs/ff14sb-ubq.top", "gromacs/ff14sb-ubq.gro", NULL,
         1231, 1237, 0, 3494, 3264, 0, 0.0, 30.3473357250, 427.8397999232},
        {"gromacs/solvated.top", "gromacs/solvated.gro", "gromacs/solvated.mdp",
         1107, 254 + 2 * 285, 855, 1566, 650, 0, 0.0, 6.6836555264, 87.1650498052},
        {"openmm/solvated-system.xml", NULL, NULL,
         1546, 21, 1524, 1581, 41, 0, 0.0, 0.4660176178, 5.4102809610},
        {"openmm/tip5p-box.xml", NULL, NULL,
         2185, 0, 1311, 4370, 0, 874, 0.0, 0.0, 0.0},
    };
    for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i) {
        printf("system %s\n", cases[i].path);
        check_system(fixtures, &cases[i]);
    }
    system_parameters(fixtures);
    charmm_system(fixtures);
    virtual_sites(fixtures);
    local_frame(fixtures);
    pair_override(output);

    mol_system *system = NULL;
    CHECK(mol_system_open("/does/not/exist.prmtop", NULL, &system) != MOL_OK && system == NULL);
    CHECK(mol_system_open("x.unknown", NULL, &system) == MOL_ERROR_UNSUPPORTED);
    CHECK(mol_system_open(NULL, NULL, &system) == MOL_ERROR_ARGUMENT);
    CHECK(mol_system_particle_count(NULL) == 0 && mol_system_charges(NULL) == NULL);
    CHECK(mol_system_warning(NULL, 0) == NULL && !mol_system_cell(NULL, NULL, NULL));
    mol_system_free(NULL);
}

static int exists(const char *path) {
    FILE *file = fopen(path, "r");
    if (file) {
        fclose(file);
    }
    return file != NULL;
}

static void write_text(const char *path, const char *text) {
    FILE *file = fopen(path, "w");
    CHECK(file != NULL && fputs(text, file) >= 0 && fclose(file) == 0);
}

/* Two molecules whose atoms alternate, which GROMACS cannot hold as they are. */
static void converted_order(const char *output) {
    char *xml = join(output, "alternating.xml"), *gro = join(output, "alternating.gro");
    char *top = join(output, "sorted.top"), *top_gro = join(output, "sorted.gro");
    char *mdp = join(output, "sorted.mdp");
    write_text(xml,
               "<?xml version=\"1.0\" ?>\n<System openmmVersion=\"8.5.2\" type=\"System\" version=\"1\">\n"
               "<PeriodicBoxVectors><A x=\"3\" y=\"0\" z=\"0\"/><B x=\"0\" y=\"3\" z=\"0\"/>"
               "<C x=\"0\" y=\"0\" z=\"3\"/></PeriodicBoxVectors>\n"
               "<Particles><Particle mass=\"12\"/><Particle mass=\"14\"/><Particle mass=\"16\"/>"
               "<Particle mass=\"18\"/></Particles>\n<Constraints/>\n<Forces>\n"
               "<Force forceGroup=\"0\" name=\"HarmonicBondForce\" type=\"HarmonicBondForce\""
               " usesPeriodic=\"0\" version=\"2\"><Bonds><Bond d=\"0.15\" k=\"1000\" p1=\"0\" p2=\"2\"/>"
               "<Bond d=\"0.16\" k=\"1000\" p1=\"1\" p2=\"3\"/></Bonds></Force>\n"
               "<Force alpha=\"0\" cutoff=\"0.9\" dispersionCorrection=\"0\" ewaldTolerance=\"0.0005\""
               " exceptionsUsePeriodic=\"0\" forceGroup=\"0\" includeDirectSpace=\"1\" ljAlpha=\"0\""
               " ljnx=\"0\" ljny=\"0\" ljnz=\"0\" method=\"2\" name=\"NonbondedForce\" nx=\"0\" ny=\"0\""
               " nz=\"0\" recipForceGroup=\"-1\" rfDielectric=\"78.3\" switchingDistance=\"-1\""
               " type=\"NonbondedForce\" useSwitchingFunction=\"0\" version=\"4\"><GlobalParameters/>"
               "<ParticleOffsets/><ExceptionOffsets/><Particles>"
               "<Particle eps=\"0.3\" q=\"0.5\" sig=\"0.3\"/><Particle eps=\"0.4\" q=\"0.25\" sig=\"0.32\"/>"
               "<Particle eps=\"0.5\" q=\"-0.5\" sig=\"0.31\"/><Particle eps=\"0.6\" q=\"-0.25\" sig=\"0.33\"/>"
               "</Particles><Exceptions><Exception eps=\"0\" p1=\"0\" p2=\"2\" q=\"0\" sig=\"1\"/>"
               "<Exception eps=\"0\" p1=\"1\" p2=\"3\" q=\"0\" sig=\"1\"/></Exceptions></Force>\n"
               "</Forces>\n</System>\n");
    write_text(gro, "alternating\n4\n"
                    "    1AAA     A1    1   0.100   0.100   0.100\n"
                    "    2BBB     B1    2   1.100   0.100   0.100\n"
                    "    1AAA     A2    3   0.250   0.100   0.100\n"
                    "    2BBB     B2    4   1.250   0.100   0.100\n"
                    "   3.00000   3.00000   3.00000\n");
    const char *losses[] = {"unknown-run-settings", "run-settings", "bond-orders",
                            "structural-metadata"};
    mol_system_options input = {.struct_size = sizeof input, .coordinates = gro};
    mol_convert_options options = {
        .struct_size = sizeof options, .input = &input, .output_coordinates = top_gro,
        .output_mdp = mdp, .allowed_losses = losses, .allowed_loss_count = 4,
        .method = MOL_METHOD_CUTOFF, .cutoff_nm = 0.9};
    mol_conversion *conversion = NULL;
    OK(mol_convert_system(xml, top, &options, &conversion));
    size_t count = 0;
    const size_t *order = mol_conversion_atom_order(conversion, &count);
    CHECK(count == 4 && order[0] == 0 && order[1] == 2 && order[2] == 1 && order[3] == 3);
    CHECK(strstr(mol_conversion_report_json(conversion), "\"atom_order\":[0,2,1,3]") != NULL);
    mol_conversion_free(conversion);
    free(xml); free(gro); free(top); free(top_gro); free(mdp);
}

static void conversions(const char *fixtures, const char *output) {
    char *prmtop = join(fixtures, "amber/solvated.prmtop");
    char *inpcrd = join(fixtures, "amber/solvated.inpcrd");
    char *top = join(output, "converted.top"), *gro = join(output, "converted.gro");
    char *mdp = join(output, "converted.mdp"), *xml = join(output, "converted.xml");
    const char *losses[] = {"bond-orders"};
    mol_system_options input = {.struct_size = sizeof input, .coordinates = inpcrd};
    mol_convert_options options = {
        .struct_size = sizeof options, .input = &input, .output_coordinates = gro,
        .output_mdp = mdp, .method = MOL_METHOD_CUTOFF, .cutoff_nm = 0.9};
    mol_conversion *conversion = NULL;

    /* A loss needs consent, and nothing is written before. */
    CHECK(mol_convert_system(prmtop, top, &options, &conversion) == MOL_ERROR_UNSUPPORTED);
    CHECK(conversion == NULL && strstr(mol_last_error(), "bond-orders") != NULL);
    CHECK(!exists(top) && !exists(gro) && !exists(mdp));
    options.allowed_losses = losses;
    options.allowed_loss_count = 1;
    OK(mol_convert_system(prmtop, top, &options, &conversion));
    CHECK(strstr(mol_conversion_report_json(conversion), "\"execution_ready\":true") != NULL);
    CHECK(mol_conversion_warning(conversion, 0) != NULL);
    CHECK(mol_conversion_warning(conversion, 1000) == NULL);
    size_t count = 7;
    CHECK(mol_conversion_atom_order(conversion, &count) == NULL && count == 0);
    mol_conversion_free(conversion);

    /* The output reads back with the parameters of the input. */
    mol_system_options readback = {.struct_size = sizeof readback, .coordinates = gro, .mdp = mdp};
    mol_system *before = NULL, *after = NULL;
    OK(mol_system_open(prmtop, &input, &before));
    OK(mol_system_open(top, &readback, &after));
    CHECK(mol_system_particle_count(after) == 1546);
    for (size_t i = 0; i < 1546; ++i) {
        CHECK(fabs(mol_system_charges(before)[i] - mol_system_charges(after)[i]) < 1e-6);
    }
    mol_system_free(before);
    mol_system_free(after);

    /* Files are never replaced, and none of a failed group appears. */
    CHECK(remove(gro) == 0 && remove(top) == 0);
    CHECK(mol_convert_system(prmtop, top, &options, NULL) == MOL_ERROR_IO);
    CHECK(!exists(top) && !exists(gro) && exists(mdp));

    /* Misuse. */
    options.output_mdp = NULL;
    CHECK(mol_convert_system(prmtop, xml, &options, NULL) == MOL_ERROR_ARGUMENT);
    options.method = MOL_METHOD_DEFAULT;
    options.constraints = 9;
    CHECK(mol_convert_system(prmtop, xml, &options, NULL) == MOL_ERROR_ARGUMENT);
    options.constraints = MOL_CONSTRAINTS_H_BONDS;
    losses[0] = "bogus";
    CHECK(mol_convert_system(prmtop, xml, &options, NULL) == MOL_ERROR_ARGUMENT);
    options.struct_size = 0;
    CHECK(mol_convert_system(prmtop, xml, &options, NULL) == MOL_ERROR_ARGUMENT);
    CHECK(mol_convert_system(prmtop, gro, NULL, NULL) == MOL_ERROR_UNSUPPORTED);
    CHECK(!exists(xml));
    CHECK(mol_conversion_report_json(NULL) == NULL && mol_conversion_warning(NULL, 0) == NULL);
    mol_conversion_free(NULL);
    free(prmtop); free(inpcrd); free(top); free(gro); free(mdp); free(xml);
    converted_order(output);
}

/* A caller built before restraint_coordinates and cell_vectors_nm were added, and
 * a cell for a CHARMM system. */
static void option_sizes(const char *fixtures) {
    char *psf = join(fixtures, "charmm/salt-bridge.psf");
    char *crd = join(fixtures, "charmm/salt-bridge.crd");
    char *prm = join(fixtures, "charmm/salt-bridge.prm");
    const char *parameters[] = {prm};
    const double cell[9] = {4.0, 0, 0, 0, 4.5, 0, 0, 0, 5.0};
    mol_system_options options = {.struct_size = sizeof options, .coordinates = crd,
                                  .charmm_parameters = parameters, .charmm_parameter_count = 1,
                                  .cell_vectors_nm = cell};
    mol_system *system = NULL;
    double vectors[9];
    OK(mol_system_open(psf, &options, &system));
    CHECK(mol_system_cell(system, vectors, NULL) && memcmp(vectors, cell, sizeof cell) == 0);
    mol_system_free(system);
    options.struct_size = offsetof(mol_system_options, restraint_coordinates);
    OK(mol_system_open(psf, &options, &system));
    CHECK(!mol_system_cell(system, NULL, NULL));
    mol_system_free(system);
    free(psf); free(crd); free(prm);
}

/* A tabulated dihedral, whose table is a file of its own on both sides. */
static void dihedral_tables(const char *output) {
    char *top = join(output, "table.top"), *gro = join(output, "table.gro");
    char *mdp = join(output, "table.mdp"), *table = join(output, "table_d5.xvg");
    char *xml = join(output, "table.xml"), *out = join(output, "retabled.top");
    char *out_gro = join(output, "retabled.gro"), *out_mdp = join(output, "retabled.mdp");
    char *prefix = join(output, "retabled"), *out_table = join(output, "retabled_d0.xvg");
    write_text(top, "[ defaults ]\n1 2 no 1 1\n[ atomtypes ]\nA 12.0 0.0 A 0.3 0.5\n"
                    "[ moleculetype ]\nMOL 3\n[ atoms ]\n1 A 1 MOL A1 1 0 12\n2 A 1 MOL A2 1 0 12\n"
                    "3 A 1 MOL A3 1 0 12\n4 A 1 MOL A4 1 0 12\n[ bonds ]\n1 2 1 0.15 1000\n"
                    "2 3 1 0.15 1000\n3 4 1 0.15 1000\n[ dihedrals ]\n1 2 3 4 8 5 2.5\n"
                    "[ system ]\nchain\n[ molecules ]\nMOL 1\n");
    write_text(gro, "chain\n4\n    1MOL     A1    1   0.100   0.000   0.000\n"
                    "    1MOL     A2    2   0.000   0.000   0.000\n"
                    "    1MOL     A3    3   0.000   0.150   0.000\n"
                    "    1MOL     A4    4   0.050   0.200   0.100\n   3.0 3.0 3.0\n");
    write_text(mdp, "pbc = xyz\ncoulombtype = Reaction-Field\nepsilon-rf = 78.3\nrcoulomb = 1.0\nrvdw = 1.0\n"
                    "vdw-modifier = None\ncoulomb-modifier = None\n");
    write_text(table, "-180 0 1\n0 2 -1\n180 0 1\n");
    const char *tables[] = {table}, *losses[] = {"structural-metadata", "bond-orders"};
    mol_system_options input = {.struct_size = sizeof input, .coordinates = gro, .mdp = mdp};
    mol_convert_options options = {
        .struct_size = sizeof options, .input = &input, .output_coordinates = out_gro,
        .output_mdp = out_mdp, .allowed_losses = losses, .allowed_loss_count = 2};
    CHECK(mol_convert_system(top, out, &options, NULL) == MOL_ERROR_DATA);
    input.dihedral_tables = tables;
    input.dihedral_table_count = 1;
    CHECK(mol_convert_system(top, out, &options, NULL) != MOL_OK && !exists(out));
    options.output_table_prefix = prefix;
    OK(mol_convert_system(top, out, &options, NULL));
    CHECK(exists(out) && exists(out_table));
    options.output_table_prefix = NULL;
    options.output_mdp = NULL;
    options.output_coordinates = NULL;
    const char *all[] = {"structural-metadata", "bond-orders", "coordinates", "run-settings"};
    options.allowed_losses = all;
    options.allowed_loss_count = 4;
    OK(mol_convert_system(top, xml, &options, NULL));
    mol_system *system = NULL;
    OK(mol_system_open(xml, NULL, &system));
    CHECK(mol_system_particle_count(system) == 4);
    mol_system_free(system);
    free(top); free(gro); free(mdp); free(table); free(xml); free(out); free(out_gro);
    free(out_mdp); free(prefix); free(out_table);
}

/* Compares with an exhaustive search over nearby lattice points. */
static void minimum_images(void) {
    static const double cells[][9] = {
        {2.0, 0, 0, 0, 3.0, 0, 0, 0, 4.0},
        /* Skewed enough that rounding fractional coordinates is wrong. */
        {2.0, 0, 0, 0.98, 1.1, 0, 0.95, 0.52, 1.0},
    };
    enum { COUNT = 500 };
    static double input[3 * COUNT], output[3 * COUNT];
    uint32_t state = 12345;
    size_t rounding_failures = 0;
    for (size_t c = 0; c < 2; ++c) {
        const double *h = cells[c];
        for (size_t i = 0; i < 3 * COUNT; ++i) {
            state = state * 1664525u + 1013904223u;
            input[i] = ((double)(state >> 8) / 16777216.0 - 0.5) * 6.0;
        }
        OK(mol_minimum_image(COUNT, input, h, NULL, output));
        for (size_t i = 0; i < COUNT; ++i) {
            const double *d = input + 3 * i, *r = output + 3 * i;
            double best = INFINITY;
            for (int a = -8; a <= 8; ++a) {
                for (int b = -8; b <= 8; ++b) {
                    for (int k = -8; k <= 8; ++k) {
                        double square = 0.0;
                        for (int x = 0; x < 3; ++x) {
                            double v = d[x] + a * h[x] + b * h[3 + x] + k * h[6 + x];
                            square += v * v;
                        }
                        best = fmin(best, square);
                    }
                }
            }
            double square = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            CHECK(fabs(square - best) < 1e-12);
            /* The result differs from the input by a lattice vector. The cells
             * are lower triangular, which gives the fractional shift. */
            double s2 = (d[2] - r[2]) / h[8];
            double s1 = (d[1] - r[1] - s2 * h[7]) / h[4];
            double s0 = (d[0] - r[0] - s2 * h[6] - s1 * h[3]) / h[0];
            CHECK(fabs(s0 - rint(s0)) < 1e-9 && fabs(s1 - rint(s1)) < 1e-9);
            CHECK(fabs(s2 - rint(s2)) < 1e-9);
            double f2 = d[2] / h[8], f1 = (d[1] - f2 * h[7]) / h[4];
            double f0 = (d[0] - f2 * h[6] - f1 * h[3]) / h[0];
            f0 -= rint(f0), f1 -= rint(f1), f2 -= rint(f2);
            double x = f0 * h[0] + f1 * h[3] + f2 * h[6], y = f1 * h[4] + f2 * h[7];
            double z = f2 * h[8];
            if (x * x + y * y + z * z > best + 1e-9) {
                CHECK(c == 1);
                ++rounding_failures;
            }
        }
    }
    CHECK(rounding_failures > 0);

    double d[3] = {1.5, 2.9, 3.9};
    const int32_t slab[3] = {1, 0, 1}, unknown[3] = {1, 1, -1};
    OK(mol_minimum_image(1, d, cells[0], slab, d)); /* in place */
    CHECK(fabs(d[0] + 0.5) < 1e-12 && d[1] == 2.9 && fabs(d[2] + 0.1) < 1e-12);
    double kept[3] = {7.0, 7.0, 7.0}, bad[3] = {0.0, NAN, 0.0}, flat[9] = {0};
    CHECK(mol_minimum_image(1, d, cells[0], unknown, kept) == MOL_ERROR_UNSUPPORTED);
    CHECK(mol_minimum_image(1, bad, cells[0], NULL, kept) == MOL_ERROR_DATA && kept[0] == 7.0);
    CHECK(mol_minimum_image(1, d, flat, NULL, kept) == MOL_ERROR_DATA);
    CHECK(mol_minimum_image(1, d, NULL, NULL, kept) == MOL_ERROR_ARGUMENT);
    CHECK(mol_minimum_image(1, d, cells[0], NULL, NULL) == MOL_ERROR_ARGUMENT);
    OK(mol_minimum_image(0, NULL, cells[0], NULL, NULL));
}

int main(int argc, char **argv) {
    CHECK(argc == 3);
    CHECK(mol_abi_version() == MOL_ABI_VERSION && strlen(mol_version()) > 0);
    CHECK(mol_last_error() == NULL && mol_last_error_json() == NULL);
    lifetimes(argv[1]);
    buffer_reuse(argv[1]);
    mmcif_structure(argv[1]);
    select_and_write(argv[1], argv[2]);
    errors(argv[1]);
    fields_and_geometry();
    amber_netcdf(argv[1]);
    skipping(argv[1]);
    systems(argv[1], argv[2]);
    conversions(argv[1], argv[2]);
    option_sizes(argv[1]);
    dihedral_tables(argv[2]);
    minimum_images();
    puts("C ABI ok");
    return 0;
}
