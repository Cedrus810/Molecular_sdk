/*
 * Molecular SDK C interface.
 *
 * Units: nm, ps, nm/ps, kJ/(mol nm). Coordinate arrays are row-major [N, 3]
 * doubles.
 *
 * Status: functions returning int32_t give MOL_OK or an error. After an error,
 * mol_last_error() describes it for the calling thread. Handle outputs are
 * null after an error.
 *
 * Ownership: release every handle with its own free function; null is
 * ignored. Handles are independent, so they can be released in any order.
 *
 * Threads: a handle may be used by one thread at a time. Different handles may
 * be used at the same time, even when they share one frame.
 */
#ifndef MOLECULAR_SDK_H
#define MOLECULAR_SDK_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Compare with mol_abi_version() after loading the library at run time. */
#define MOL_ABI_VERSION 1u

enum {
    MOL_OK = 0,
    MOL_ERROR_ARGUMENT = 2,    /* the call itself is wrong */
    MOL_ERROR_DATA = 3,        /* invalid or truncated data */
    MOL_ERROR_UNSUPPORTED = 4, /* the format cannot do this */
    MOL_ERROR_IO = 5,
    MOL_ERROR_PANIC = 6        /* a bug in the library */
};

enum { MOL_UNIT_UNSPECIFIED = 0, MOL_UNIT_ANGSTROM = 1, MOL_UNIT_NANOMETRE = 2 };

/* Any other value is the ASCII code of the conformer label to keep. */
enum { MOL_ALTLOC_REJECT = 0, MOL_ALTLOC_HIGHEST = 1 };

enum { MOL_FIELD_POSITIONS = 0, MOL_FIELD_VELOCITIES = 1, MOL_FIELD_FORCES = 2 };

typedef struct mol_reader mol_reader;
typedef struct mol_writer mol_writer;
typedef struct mol_frame mol_frame;
typedef struct mol_structure mol_structure;
typedef struct mol_system mol_system;
typedef struct mol_conversion mol_conversion;

/* Zero-initialize option structures and set struct_size to their sizeof. */
typedef struct mol_read_options {
    size_t struct_size;
    int32_t xyz_unit; /* required for XYZ */
    int32_t altloc;   /* PDB alternate locations */
} mol_read_options;

typedef struct mol_write_options {
    size_t struct_size;
    int32_t xyz_unit;    /* required for XYZ */
    float xtc_precision; /* quantization steps per nm; 0 selects 1000 */
    bool trr_double;
} mol_write_options;

/* Strings belong to the structure; missing ones are null. */
typedef struct mol_atom {
    const char *name;
    const char *element;
    const char *residue_name;
    const char *chain;
    int32_t residue_number;
    uint32_t serial;
    bool has_residue_number;
    bool has_serial;
} mol_atom;

typedef struct mol_superposition {
    double rotation[9]; /* row-major; result = rotation * x + translation */
    double translation_nm[3];
    double rmsd_nm;
    bool unique; /* false for collinear points and the like */
} mol_superposition;

uint32_t mol_abi_version(void);
const char *mol_version(void);

/* Valid until the next error on the same thread; null before the first. */
const char *mol_last_error(void);
/* The same error as JSON: message, and code, line, column, frame, byte_offset
 * when known. */
const char *mol_last_error_json(void);

/* --- Reading. Options may be null when the format needs none. --- */

int32_t mol_reader_open(const char *path, const mol_read_options *options,
                        mol_reader **reader);
/* Sets *frame to null at the end. Frames stay valid and unchanged after later
 * reads and after the reader is released. Releasing a frame before the next
 * read lets the reader reuse its memory. */
int32_t mol_reader_next(mol_reader *reader, mol_frame **frame);
/* Moves past up to count frames; fewer were left when *skipped, which may be
 * null, is smaller. AMBER NetCDF jumps over them and XTC does not decompress
 * them; other formats decode and discard them. Damage in skipped frames may go
 * unnoticed. */
int32_t mol_reader_skip(mol_reader *reader, uint64_t count, uint64_t *skipped);
/* Atom names of the last frame read; null when the format stores none. */
int32_t mol_reader_structure(const mol_reader *reader, mol_structure **structure);
void mol_reader_free(mol_reader *reader);

/* --- Frames --- */

int32_t mol_frame_create(size_t particle_count, const double *positions,
                         mol_frame **frame);
/* A second handle to the same data. */
int32_t mol_frame_share(const mol_frame *frame, mol_frame **shared);
/* Copies the listed atoms in the given order. */
int32_t mol_frame_select(const mol_frame *frame, const uint32_t *atoms,
                         size_t atom_count, mol_frame **selected);
void mol_frame_free(mol_frame *frame);

size_t mol_frame_particle_count(const mol_frame *frame);
/* Null when the field is missing. Valid until the handle is changed or
 * released. */
const double *mol_frame_positions(const mol_frame *frame);
const double *mol_frame_velocities(const mol_frame *frame);
const double *mol_frame_forces(const mol_frame *frame);
/* These return false when the value is missing. */
bool mol_frame_step(const mol_frame *frame, int64_t *step);
bool mol_frame_time(const mol_frame *frame, double *time_ps);
/* periodic: 1 yes, 0 no, -1 unknown, per cell vector. */
bool mol_frame_cell(const mol_frame *frame, double vectors_nm[9], int32_t periodic[3]);

/* Setters change this handle only. Data shared with other handles, readers, or
 * tensors is copied first. A null value removes the field. */
int32_t mol_frame_set_positions(mol_frame *frame, const double *positions);
int32_t mol_frame_set_velocities(mol_frame *frame, const double *velocities);
int32_t mol_frame_set_forces(mol_frame *frame, const double *forces);
int32_t mol_frame_set_step(mol_frame *frame, const int64_t *step);
int32_t mol_frame_set_time(mol_frame *frame, const double *time_ps);
/* Null periodic means periodic along every vector. */
int32_t mol_frame_set_cell(mol_frame *frame, const double vectors_nm[9],
                           const int32_t periodic[3]);
/* Rejoins molecules split by the periodic boundary; bonds holds bond_count
 * pairs of atom indexes. */
int32_t mol_frame_make_whole(mol_frame *frame, const uint32_t *bonds, size_t bond_count);

/* --- DLPack. Include dlpack.h to use the tensors. --- */

struct DLManagedTensor;
struct DLManagedTensorVersioned;

/* Shares the frame's memory: float64, CPU, shape [N, 3], flagged read-only.
 * The tensor outlives the frame handle and the reader. The consumer calls its
 * deleter exactly once. Memory is aligned for doubles, not to 256 bytes. */
int32_t mol_frame_dlpack(const mol_frame *frame, int32_t field,
                         struct DLManagedTensorVersioned **tensor);
/* A writable copy in the older structure, which has no read-only flag. */
int32_t mol_frame_dlpack_copy(const mol_frame *frame, int32_t field,
                              struct DLManagedTensor **tensor);

/* --- Atom names and selection --- */

int32_t mol_structure_open(const char *path, const mol_read_options *options,
                           mol_structure **structure);
void mol_structure_free(mol_structure *structure);
size_t mol_structure_particle_count(const mol_structure *structure);
int32_t mol_structure_atom(const mol_structure *structure, size_t index, mol_atom *atom);
/* Example: "protein and not name H*". Release atoms with mol_indexes_free. */
int32_t mol_structure_select(const mol_structure *structure, const char *expression,
                             bool skip_missing_fields, uint32_t **atoms,
                             size_t *atom_count);
void mol_indexes_free(uint32_t *atoms, size_t atom_count);

/* --- Engine systems: topology and force-field parameters, read-only --- */

enum { MOL_UNKNOWN = -1 };

enum {
    MOL_COMBINE_LORENTZ_BERTHELOT = 0,
    MOL_COMBINE_GEOMETRIC = 1,      /* sigma and epsilon */
    MOL_COMBINE_C6C12_GEOMETRIC = 2 /* GROMACS rule 1 */
};
enum { MOL_BOUNDARY_NONPERIODIC = 0, MOL_BOUNDARY_PERIODIC = 1 };
enum {
    MOL_ELECTROSTATICS_NO_CUTOFF = 0,
    MOL_ELECTROSTATICS_CUTOFF = 1,
    MOL_ELECTROSTATICS_REACTION_FIELD = 2,
    MOL_ELECTROSTATICS_PME = 3
};
enum {
    MOL_MODIFIER_NONE = 0,
    MOL_MODIFIER_POTENTIAL_SHIFT = 1,
    MOL_MODIFIER_POTENTIAL_SWITCH = 2,
    MOL_MODIFIER_FORCE_SWITCH = 3
};
enum { MOL_SITE_LINEAR = 0, MOL_SITE_OUT_OF_PLANE = 1, MOL_SITE_LOCAL_FRAME = 2 };

/* Unused pointers are null. */
typedef struct mol_system_options {
    size_t struct_size;
    /* AMBER inpcrd; GRO for GROMACS and OpenMM; CRD for CHARMM, which requires
     * it. */
    const char *coordinates;
    const char *mdp; /* GROMACS run settings */
    /* Where GROMACS #include files may be read from. Without any: the
     * directory of the topology and the current directory. */
    const char *const *include_directories;
    size_t include_directory_count;
    const char *const *charmm_parameters; /* CHARMM prm and str files */
    size_t charmm_parameter_count;
    /* GRO file with the reference positions of GROMACS position restraints, as
     * for grompp -r. */
    const char *restraint_coordinates;
    /* Nine values, vectors as rows, for a CHARMM system; other formats state
     * their own cell. */
    const double *cell_vectors_nm;
    /* Tables of GROMACS function 8 dihedrals, as for mdrun -tableb. The names end
     * in _d<number>.xvg. */
    const char *const *dihedral_tables;
    size_t dihedral_table_count;
} mol_system_options;

/* What the input files say about the simulation. A choice they do not state is
 * MOL_UNKNOWN, a number is NaN, and a count is zero. AMBER prmtop, CHARMM PSF,
 * and GROMACS topologies without an mdp file do not state how nonbonded
 * interactions are cut off. */
typedef struct mol_system_settings {
    size_t struct_size;
    int32_t combination_rule; /* MOL_COMBINE_*; see mol_system_lj_sigma */
    int32_t boundary;         /* MOL_BOUNDARY_* */
    int32_t electrostatics;   /* MOL_ELECTROSTATICS_* */
    int32_t lj_modifier;      /* MOL_MODIFIER_* */
    int32_t coulomb_modifier; /* MOL_MODIFIER_* */
    uint32_t pme_order;
    uint32_t pme_grid[3];
    double cutoff_nm;
    double switch_distance_nm;
    double dielectric;                /* inside the cutoff; 0 means infinity */
    double reaction_field_dielectric; /* beyond the cutoff; 0 means infinity */
    double pme_beta_per_nm;
    double pme_grid_spacing_nm;
} mol_system_settings;

/* 32 bytes without padding. */
typedef struct mol_pair_exception {
    uint32_t atoms[2]; /* lower index first */
    double charge_product_e2;
    double sigma_nm;
    double epsilon_kj_per_mol;
} mol_pair_exception;

/* The arrays belong to the system and hold parent_count values.
 * Linear: r = sum(weights[i] * r[i]). Out of plane: three parents, with
 * cross_per_nm * (r[1] - r[0]) x (r[2] - r[0]) added. Local frame: weights give
 * the origin and mol_system_virtual_site_frame the rest; sites of rigid
 * molecules never need it. */
typedef struct mol_virtual_site {
    uint32_t atom;
    int32_t kind; /* MOL_SITE_* */
    size_t parent_count;
    const uint32_t *parents;
    const double *weights;
    double cross_per_nm;
} mol_virtual_site;

/* X = sum(x_weights[i] * r[i]) and Y likewise. The axes are x = X/|X|,
 * z = (X x Y)/|X x Y|, y = z x x, and the site is at
 * origin + position_nm[0] * x + position_nm[1] * y + position_nm[2] * z.
 * The arrays belong to the system and hold parent_count values. */
typedef struct mol_site_frame {
    const double *x_weights;
    const double *y_weights;
    double position_nm[3];
} mol_site_frame;

/* Reads AMBER .prmtop/.parm7, GROMACS .top/.itp, OpenMM System .xml, or CHARMM
 * .psf; the extension decides. options may be null. */
int32_t mol_system_open(const char *path, const mol_system_options *options,
                        mol_system **system);
void mol_system_free(mol_system *system);
size_t mol_system_particle_count(const mol_system *system);
/* Atom and residue names, for mol_structure_atom and mol_structure_select. An
 * OpenMM System stores none, so its atoms get placeholder names; open the PDB
 * or GRO file with mol_structure_open instead. */
int32_t mol_system_structure(const mol_system *system, mol_structure **structure);
/* Null when no coordinates were given. */
int32_t mol_system_frame(const mol_system *system, mol_frame **frame);
/* As mol_frame_cell. */
bool mol_system_cell(const mol_system *system, double vectors_nm[9], int32_t periodic[3]);
/* Null after the last one. */
const char *mol_system_warning(const mol_system *system, size_t index);
/* Set settings->struct_size first. */
int32_t mol_system_get_settings(const mol_system *system, mol_system_settings *settings);

/* The arrays below stay valid until the system is released. Empty ones are
 * null. count may be null. Pairs hold the lower index first. */

/* One charge per atom, in elementary charges. Null, like the three LJ arrays,
 * when the system has no nonbonded force. */
const double *mol_system_charges(const mol_system *system);
/* One LJ type per atom, below mol_system_lj_type_count. */
const uint32_t *mol_system_lj_types(const mol_system *system);
size_t mol_system_lj_type_count(const mol_system *system);
/* Symmetric [T, T] tables for U = 4 epsilon ((sigma/r)^12 - (sigma/r)^6), in nm
 * and kJ/mol. They are what the engine uses: NBFIX and other pair overrides
 * are included, so do not mix parameters with the combination rule. A pair
 * without LJ interaction has epsilon zero, and its sigma may be zero. */
const double *mol_system_lj_sigma(const mol_system *system);
const double *mol_system_lj_epsilon(const mol_system *system);
/* Pairs of bonded atoms. Engines may drop the bond of a constrained pair, as
 * OpenMM does for rigid water and bonds to hydrogen, so take the constraints
 * as well when looking for bonded hydrogens or rebuilding molecules. AMBER
 * lists the H-H pair of rigid water as a bond. */
const uint32_t *mol_system_bonds(const mol_system *system, size_t *count);
const uint32_t *mol_system_constraints(const mol_system *system, size_t *count);
/* Distances in nm, in the order of mol_system_constraints. */
const double *mol_system_constraint_lengths(const mol_system *system, size_t *count);
/* Sorted pairs without any nonbonded interaction. */
const uint32_t *mol_system_exclusions(const mol_system *system, size_t *count);
/* Sorted pairs, such as 1-4 pairs, that interact with these parameters instead
 * of the ordinary ones. Scale factors are already applied. No pair is both an
 * exclusion and an exception. */
const mol_pair_exception *mol_system_exceptions(const mol_system *system, size_t *count);
size_t mol_system_virtual_site_count(const mol_system *system);
int32_t mol_system_virtual_site(const mol_system *system, size_t index,
                                mol_virtual_site *site);
/* Fails for sites whose kind is not MOL_SITE_LOCAL_FRAME. */
int32_t mol_system_virtual_site_frame(const mol_system *system, size_t index,
                                      mol_site_frame *frame);

/* --- Conversion between engines --- */

/* How the output treats long-range electrostatics, for inputs that do not say.
 * OpenMM knows no cutoff, reaction field, and PME; GROMACS knows cutoff,
 * reaction field, and PME; AMBER files state none. */
enum {
    MOL_METHOD_DEFAULT = 0,
    MOL_METHOD_NO_CUTOFF = 1,
    MOL_METHOD_CUTOFF = 2,
    MOL_METHOD_REACTION_FIELD = 3,
    MOL_METHOD_PME = 4
};
enum { MOL_CONSTRAINTS_NONE = 0, MOL_CONSTRAINTS_H_BONDS = 1 };

/* Zero means unused in every field but struct_size. */
typedef struct mol_convert_options {
    size_t struct_size;
    const mol_system_options *input; /* AMBER needs coordinates, GROMACS mdp */
    /* inpcrd for AMBER, which needs it; GRO for GROMACS, which needs it, and
     * for OpenMM. */
    const char *output_coordinates;
    const char *output_mdp; /* GROMACS only, which needs it */
    const char *output_restraint_coordinates; /* GROMACS position restraints */
    /* What may be lost, by the names of `mol convert --allow-loss`. */
    const char *const *allowed_losses;
    size_t allowed_loss_count;
    int32_t method;      /* MOL_METHOD_* */
    int32_t constraints; /* MOL_CONSTRAINTS_* */
    double cutoff_nm;
    double reaction_field_dielectric;
    /* Dihedral tables of GROMACS output go to <prefix>_d0.xvg, _d1.xvg, ... */
    const char *output_table_prefix;
} mol_convert_options;

/* Converts AMBER, GROMACS, OpenMM, or CHARMM input to AMBER, GROMACS, or OpenMM
 * output; the extensions decide. Files are never replaced, and on failure none
 * is left behind. A conversion that would lose something not in allowed_losses
 * fails with MOL_ERROR_UNSUPPORTED, and the message names the loss. options and
 * conversion may be null. */
int32_t mol_convert_system(const char *input, const char *output,
                           const mol_convert_options *options,
                           mol_conversion **conversion);
void mol_conversion_free(mol_conversion *conversion);
/* JSON object with plan, warnings, and atom_order. Valid, like the results of the
 * next two functions, until the conversion is released. */
const char *mol_conversion_report_json(const mol_conversion *conversion);
/* Null after the last one. */
const char *mol_conversion_warning(const mol_conversion *conversion, size_t index);
/* Input index of every output atom, or null when the order did not change. AMBER
 * and GROMACS need the atoms of each molecule together. count may be null. */
const size_t *mol_conversion_atom_order(const mol_conversion *conversion, size_t *count);

/* --- Writing. The extension selects the format; files are never replaced. --- */

int32_t mol_writer_create(const char *path, const mol_write_options *options,
                          mol_writer **writer);
/* structure may be null for formats without atom names. */
int32_t mol_writer_write(mol_writer *writer, const mol_frame *frame,
                         const mol_structure *structure);
/* The file is complete only after this succeeds. frames may be null. */
int32_t mol_writer_finish(mol_writer *writer, uint64_t *frames);
void mol_writer_free(mol_writer *writer);

/* --- Geometry --- */

/* Best rotation and translation of mobile onto reference. Null weights count
 * every atom equally. */
int32_t mol_superpose(size_t particle_count, const double *mobile,
                      const double *reference, const double *weights,
                      mol_superposition *result);
/* Shortest periodic image of count displacements, stored as [count, 3], in any
 * cell including strongly skewed ones. Cell vectors are rows; null periodic
 * means periodic along every vector. result may be the input array and is
 * written only on success. */
int32_t mol_minimum_image(size_t count, const double *displacements,
                          const double vectors_nm[9], const int32_t periodic[3],
                          double *result);

#ifdef __cplusplus
}
#endif

#endif
