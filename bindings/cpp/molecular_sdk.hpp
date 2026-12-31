// Molecular SDK C++17 interface: header-only RAII wrappers over the C ABI.
//
// Errors are thrown as molecular_sdk::Error. Units and lifetime rules are those
// of molecular_sdk.h.
#ifndef MOLECULAR_SDK_HPP
#define MOLECULAR_SDK_HPP

#include "molecular_sdk.h"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace molecular_sdk {

class Error : public std::runtime_error {
public:
    Error(std::int32_t status, const std::string &message, std::string json)
        : std::runtime_error(message), status_(status), json_(std::move(json)) {}

    std::int32_t status() const noexcept { return status_; }
    // Details with source positions when known.
    const std::string &json() const noexcept { return json_; }

private:
    std::int32_t status_;
    std::string json_;
};

namespace detail {

inline void check(std::int32_t status) {
    if (status != MOL_OK) {
        const char *message = mol_last_error();
        const char *json = mol_last_error_json();
        throw Error(status, message ? message : "unknown error", json ? json : "{}");
    }
}

template <auto Free> struct Deleter {
    template <typename T> void operator()(T *handle) const noexcept { Free(handle); }
};

template <typename T, auto Free> using Handle = std::unique_ptr<T, Deleter<Free>>;

} // namespace detail

// A borrowed [N, 3] array of doubles. Empty when the field is missing.
class Vectors {
public:
    Vectors(const double *data, std::size_t rows) noexcept
        : data_(data), rows_(data ? rows : 0) {}

    explicit operator bool() const noexcept { return data_ != nullptr; }
    const double *data() const noexcept { return data_; }
    std::size_t rows() const noexcept { return rows_; }
    const double *operator[](std::size_t row) const noexcept { return data_ + 3 * row; }

private:
    const double *data_;
    std::size_t rows_;
};

struct Cell {
    std::array<double, 9> vectors_nm{};
    std::array<std::int32_t, 3> periodic{1, 1, 1};
};

// Copies of a frame share its data until one of them is changed.
class Frame {
public:
    explicit Frame(const std::vector<double> &positions) {
        if (positions.size() % 3 != 0) {
            throw std::invalid_argument("positions must hold three values per particle");
        }
        mol_frame *frame = nullptr;
        detail::check(mol_frame_create(positions.size() / 3, positions.data(), &frame));
        handle_.reset(frame);
    }
    // Takes ownership.
    explicit Frame(mol_frame *frame) noexcept : handle_(frame) {}

    Frame(const Frame &other) {
        mol_frame *frame = nullptr;
        detail::check(mol_frame_share(other.get(), &frame));
        handle_.reset(frame);
    }
    Frame &operator=(const Frame &other) {
        if (this != &other) {
            *this = Frame(other);
        }
        return *this;
    }
    Frame(Frame &&) noexcept = default;
    Frame &operator=(Frame &&) noexcept = default;
    ~Frame() = default;

    mol_frame *get() const noexcept { return handle_.get(); }
    std::size_t particle_count() const noexcept { return mol_frame_particle_count(get()); }

    // Valid until this object is changed or destroyed.
    Vectors positions() const noexcept { return {mol_frame_positions(get()), particle_count()}; }
    Vectors velocities() const noexcept {
        return {mol_frame_velocities(get()), particle_count()};
    }
    Vectors forces() const noexcept { return {mol_frame_forces(get()), particle_count()}; }

    std::optional<std::int64_t> step() const noexcept {
        std::int64_t step = 0;
        return mol_frame_step(get(), &step) ? std::optional(step) : std::nullopt;
    }
    std::optional<double> time_ps() const noexcept {
        double time = 0.0;
        return mol_frame_time(get(), &time) ? std::optional(time) : std::nullopt;
    }
    std::optional<Cell> cell() const noexcept {
        Cell cell;
        return mol_frame_cell(get(), cell.vectors_nm.data(), cell.periodic.data())
                   ? std::optional(cell)
                   : std::nullopt;
    }

    void set_positions(const std::vector<double> &values) {
        detail::check(mol_frame_set_positions(get(), sized(values)));
    }
    void set_velocities(const std::vector<double> &values) {
        detail::check(mol_frame_set_velocities(get(), sized(values)));
    }
    void clear_velocities() { detail::check(mol_frame_set_velocities(get(), nullptr)); }
    void set_forces(const std::vector<double> &values) {
        detail::check(mol_frame_set_forces(get(), sized(values)));
    }
    void clear_forces() { detail::check(mol_frame_set_forces(get(), nullptr)); }
    void set_step(std::optional<std::int64_t> step) {
        detail::check(mol_frame_set_step(get(), step ? &*step : nullptr));
    }
    void set_time_ps(std::optional<double> time) {
        detail::check(mol_frame_set_time(get(), time ? &*time : nullptr));
    }
    void set_cell(const std::optional<Cell> &cell) {
        detail::check(mol_frame_set_cell(get(), cell ? cell->vectors_nm.data() : nullptr,
                                         cell ? cell->periodic.data() : nullptr));
    }

    Frame select(const std::vector<std::uint32_t> &atoms) const {
        mol_frame *frame = nullptr;
        detail::check(mol_frame_select(get(), atoms.data(), atoms.size(), &frame));
        return Frame(frame);
    }
    void make_whole(const std::vector<std::array<std::uint32_t, 2>> &bonds) {
        detail::check(mol_frame_make_whole(
            get(), bonds.empty() ? nullptr : bonds.front().data(), bonds.size()));
    }

    // The caller owns the tensor and must call its deleter once.
    DLManagedTensorVersioned *dlpack(std::int32_t field = MOL_FIELD_POSITIONS) const {
        DLManagedTensorVersioned *tensor = nullptr;
        detail::check(mol_frame_dlpack(get(), field, &tensor));
        return tensor;
    }
    DLManagedTensor *dlpack_copy(std::int32_t field = MOL_FIELD_POSITIONS) const {
        DLManagedTensor *tensor = nullptr;
        detail::check(mol_frame_dlpack_copy(get(), field, &tensor));
        return tensor;
    }

private:
    const double *sized(const std::vector<double> &values) const {
        if (values.size() != 3 * particle_count()) {
            throw std::invalid_argument("expected three values per particle");
        }
        return values.data();
    }

    detail::Handle<mol_frame, mol_frame_free> handle_;
};

struct ReadOptions {
    std::int32_t xyz_unit = MOL_UNIT_UNSPECIFIED;
    std::int32_t altloc = MOL_ALTLOC_REJECT;

    mol_read_options native() const noexcept {
        mol_read_options options{};
        options.struct_size = sizeof options;
        options.xyz_unit = xyz_unit;
        options.altloc = altloc;
        return options;
    }
};

class Structure {
public:
    explicit Structure(const std::string &path, const ReadOptions &options = {}) {
        const mol_read_options native = options.native();
        mol_structure *structure = nullptr;
        detail::check(mol_structure_open(path.c_str(), &native, &structure));
        handle_.reset(structure);
    }
    // Takes ownership.
    explicit Structure(mol_structure *structure) noexcept : handle_(structure) {}

    mol_structure *get() const noexcept { return handle_.get(); }
    std::size_t particle_count() const noexcept { return mol_structure_particle_count(get()); }

    // Strings stay valid as long as this object.
    mol_atom atom(std::size_t index) const {
        mol_atom atom{};
        detail::check(mol_structure_atom(get(), index, &atom));
        return atom;
    }

    std::vector<std::uint32_t> select(const std::string &expression,
                                      bool skip_missing_fields = false) const {
        std::uint32_t *atoms = nullptr;
        std::size_t count = 0;
        detail::check(mol_structure_select(get(), expression.c_str(), skip_missing_fields, &atoms,
                                           &count));
        const auto release = [count](std::uint32_t *data) { mol_indexes_free(data, count); };
        const std::unique_ptr<std::uint32_t, decltype(release)> owner(atoms, release);
        return std::vector<std::uint32_t>(atoms, atoms + count);
    }

private:
    detail::Handle<mol_structure, mol_structure_free> handle_;
};

struct SystemOptions {
    // Empty strings and lists are unused.
    std::string coordinates;
    std::string mdp;
    std::vector<std::string> include_directories;
    std::vector<std::string> charmm_parameters;
    std::string restraint_coordinates;
    std::optional<std::array<double, 9>> cell_vectors_nm; // for CHARMM
    std::vector<std::string> dihedral_tables;
};

namespace detail {

inline const char *text_or_null(const std::string &text) noexcept {
    return text.empty() ? nullptr : text.c_str();
}

inline std::vector<const char *> pointers(const std::vector<std::string> &texts) {
    std::vector<const char *> result;
    for (const auto &text : texts) {
        result.push_back(text.c_str());
    }
    return result;
}

// Points into the options, which must outlive it.
class NativeSystemOptions {
public:
    explicit NativeSystemOptions(const SystemOptions &options)
        : includes_(pointers(options.include_directories)),
          parameters_(pointers(options.charmm_parameters)),
          tables_(pointers(options.dihedral_tables)) {
        native_.struct_size = sizeof native_;
        native_.coordinates = text_or_null(options.coordinates);
        native_.mdp = text_or_null(options.mdp);
        native_.include_directories = includes_.data();
        native_.include_directory_count = includes_.size();
        native_.charmm_parameters = parameters_.data();
        native_.charmm_parameter_count = parameters_.size();
        native_.restraint_coordinates = text_or_null(options.restraint_coordinates);
        native_.cell_vectors_nm =
            options.cell_vectors_nm ? options.cell_vectors_nm->data() : nullptr;
        native_.dihedral_tables = tables_.data();
        native_.dihedral_table_count = tables_.size();
    }
    NativeSystemOptions(const NativeSystemOptions &) = delete;
    NativeSystemOptions &operator=(const NativeSystemOptions &) = delete;

    const mol_system_options *get() const noexcept { return &native_; }

private:
    std::vector<const char *> includes_;
    std::vector<const char *> parameters_;
    std::vector<const char *> tables_;
    mol_system_options native_{};
};

} // namespace detail

// A borrowed array of the system it comes from.
template <typename T> class View {
public:
    View(const T *data, std::size_t size) noexcept : data_(data), size_(data ? size : 0) {}

    const T *data() const noexcept { return data_; }
    std::size_t size() const noexcept { return size_; }
    const T &operator[](std::size_t index) const noexcept { return data_[index]; }
    const T *begin() const noexcept { return data_; }
    const T *end() const noexcept { return data_ + size_; }

private:
    const T *data_;
    std::size_t size_;
};

// Topology and force-field parameters. Views and warnings stay valid as long as
// this object.
class System {
public:
    explicit System(const std::string &path, const SystemOptions &options = {}) {
        const detail::NativeSystemOptions native(options);
        mol_system *system = nullptr;
        detail::check(mol_system_open(path.c_str(), native.get(), &system));
        handle_.reset(system);
    }

    mol_system *get() const noexcept { return handle_.get(); }
    std::size_t particle_count() const noexcept { return mol_system_particle_count(get()); }

    Structure structure() const {
        mol_structure *structure = nullptr;
        detail::check(mol_system_structure(get(), &structure));
        return Structure(structure);
    }
    std::optional<Frame> frame() const {
        mol_frame *frame = nullptr;
        detail::check(mol_system_frame(get(), &frame));
        return frame ? std::optional<Frame>(Frame(frame)) : std::nullopt;
    }
    std::optional<Cell> cell() const noexcept {
        Cell cell;
        return mol_system_cell(get(), cell.vectors_nm.data(), cell.periodic.data())
                   ? std::optional(cell)
                   : std::nullopt;
    }
    std::vector<std::string> warnings() const {
        std::vector<std::string> result;
        while (const char *text = mol_system_warning(get(), result.size())) {
            result.emplace_back(text);
        }
        return result;
    }
    mol_system_settings settings() const {
        mol_system_settings settings{};
        settings.struct_size = sizeof settings;
        detail::check(mol_system_get_settings(get(), &settings));
        return settings;
    }

    View<double> charges() const noexcept { return {mol_system_charges(get()), particle_count()}; }
    View<std::uint32_t> lj_types() const noexcept {
        return {mol_system_lj_types(get()), particle_count()};
    }
    std::size_t lj_type_count() const noexcept { return mol_system_lj_type_count(get()); }
    // Row-major [T, T] tables with T = lj_type_count().
    View<double> lj_sigma() const noexcept {
        return {mol_system_lj_sigma(get()), lj_type_count() * lj_type_count()};
    }
    View<double> lj_epsilon() const noexcept {
        return {mol_system_lj_epsilon(get()), lj_type_count() * lj_type_count()};
    }
    // Two atom indexes per pair.
    View<std::uint32_t> bonds() const noexcept { return pairs(mol_system_bonds); }
    View<std::uint32_t> constraints() const noexcept { return pairs(mol_system_constraints); }
    View<std::uint32_t> exclusions() const noexcept { return pairs(mol_system_exclusions); }
    View<double> constraint_lengths() const noexcept {
        std::size_t count = 0;
        const double *data = mol_system_constraint_lengths(get(), &count);
        return {data, count};
    }
    View<mol_pair_exception> exceptions() const noexcept {
        std::size_t count = 0;
        const mol_pair_exception *data = mol_system_exceptions(get(), &count);
        return {data, count};
    }
    std::size_t virtual_site_count() const noexcept {
        return mol_system_virtual_site_count(get());
    }
    mol_virtual_site virtual_site(std::size_t index) const {
        mol_virtual_site site{};
        detail::check(mol_system_virtual_site(get(), index, &site));
        return site;
    }
    mol_site_frame virtual_site_frame(std::size_t index) const {
        mol_site_frame frame{};
        detail::check(mol_system_virtual_site_frame(get(), index, &frame));
        return frame;
    }

private:
    View<std::uint32_t> pairs(const std::uint32_t *(*list)(const mol_system *,
                                                           std::size_t *)) const noexcept {
        std::size_t count = 0;
        const std::uint32_t *data = list(get(), &count);
        return {data, 2 * count};
    }

    detail::Handle<mol_system, mol_system_free> handle_;
};

struct ConvertOptions {
    SystemOptions input;
    // Empty strings and zeros are unused.
    std::string output_coordinates;
    std::string output_mdp;
    std::string output_restraint_coordinates;
    std::string output_table_prefix;
    std::vector<std::string> allowed_losses;
    std::int32_t method = MOL_METHOD_DEFAULT;
    std::int32_t constraints = MOL_CONSTRAINTS_NONE;
    double cutoff_nm = 0.0;
    double reaction_field_dielectric = 0.0;
};

struct Conversion {
    std::string report_json;
    std::vector<std::string> warnings;
    // Input index of every output atom; empty when the order did not change.
    std::vector<std::size_t> atom_order;
};

inline Conversion convert_system(const std::string &input, const std::string &output,
                                 const ConvertOptions &options = {}) {
    const detail::NativeSystemOptions load(options.input);
    const auto losses = detail::pointers(options.allowed_losses);
    mol_convert_options native{};
    native.struct_size = sizeof native;
    native.input = load.get();
    native.output_coordinates = detail::text_or_null(options.output_coordinates);
    native.output_mdp = detail::text_or_null(options.output_mdp);
    native.output_restraint_coordinates =
        detail::text_or_null(options.output_restraint_coordinates);
    native.allowed_losses = losses.data();
    native.allowed_loss_count = losses.size();
    native.method = options.method;
    native.constraints = options.constraints;
    native.cutoff_nm = options.cutoff_nm;
    native.reaction_field_dielectric = options.reaction_field_dielectric;
    native.output_table_prefix = detail::text_or_null(options.output_table_prefix);
    mol_conversion *conversion = nullptr;
    detail::check(mol_convert_system(input.c_str(), output.c_str(), &native, &conversion));
    detail::Handle<mol_conversion, mol_conversion_free> handle;
    handle.reset(conversion);
    Conversion result;
    result.report_json = mol_conversion_report_json(conversion);
    while (const char *text = mol_conversion_warning(conversion, result.warnings.size())) {
        result.warnings.emplace_back(text);
    }
    std::size_t count = 0;
    if (const std::size_t *order = mol_conversion_atom_order(conversion, &count)) {
        result.atom_order.assign(order, order + count);
    }
    return result;
}

class Reader {
public:
    explicit Reader(const std::string &path, const ReadOptions &options = {}) {
        const mol_read_options native = options.native();
        mol_reader *reader = nullptr;
        detail::check(mol_reader_open(path.c_str(), &native, &reader));
        handle_.reset(reader);
    }

    // Empty at the end of the trajectory.
    std::optional<Frame> next() {
        mol_frame *frame = nullptr;
        detail::check(mol_reader_next(handle_.get(), &frame));
        return frame ? std::optional<Frame>(Frame(frame)) : std::nullopt;
    }
    // Returns the number of frames passed, less than count at the end.
    std::uint64_t skip(std::uint64_t count) {
        std::uint64_t skipped = 0;
        detail::check(mol_reader_skip(handle_.get(), count, &skipped));
        return skipped;
    }
    std::optional<Structure> structure() const {
        mol_structure *structure = nullptr;
        detail::check(mol_reader_structure(handle_.get(), &structure));
        return structure ? std::optional<Structure>(Structure(structure)) : std::nullopt;
    }

private:
    detail::Handle<mol_reader, mol_reader_free> handle_;
};

struct WriteOptions {
    std::int32_t xyz_unit = MOL_UNIT_UNSPECIFIED;
    float xtc_precision = 1000.0F;
    bool trr_double = false;
};

// The file is complete only after finish().
class Writer {
public:
    explicit Writer(const std::string &path, const WriteOptions &options = {}) {
        mol_write_options native{};
        native.struct_size = sizeof native;
        native.xyz_unit = options.xyz_unit;
        native.xtc_precision = options.xtc_precision;
        native.trr_double = options.trr_double;
        mol_writer *writer = nullptr;
        detail::check(mol_writer_create(path.c_str(), &native, &writer));
        handle_.reset(writer);
    }

    void write(const Frame &frame) {
        detail::check(mol_writer_write(handle_.get(), frame.get(), nullptr));
    }
    void write(const Frame &frame, const Structure &structure) {
        detail::check(mol_writer_write(handle_.get(), frame.get(), structure.get()));
    }
    std::uint64_t finish() {
        std::uint64_t frames = 0;
        detail::check(mol_writer_finish(handle_.get(), &frames));
        return frames;
    }

private:
    detail::Handle<mol_writer, mol_writer_free> handle_;
};

inline mol_superposition superpose(Vectors mobile, Vectors reference,
                                   const std::vector<double> &weights = {}) {
    if (mobile.rows() != reference.rows() ||
        (!weights.empty() && weights.size() != mobile.rows())) {
        throw std::invalid_argument("coordinate and weight counts differ");
    }
    mol_superposition result{};
    detail::check(mol_superpose(mobile.rows(), mobile.data(), reference.data(),
                                weights.empty() ? nullptr : weights.data(), &result));
    return result;
}

// Replaces each displacement, three values in nm, with its shortest periodic
// image.
inline void minimum_image(std::vector<double> &displacements, const Cell &cell) {
    if (displacements.size() % 3 != 0) {
        throw std::invalid_argument("displacements must hold three values each");
    }
    detail::check(mol_minimum_image(displacements.size() / 3, displacements.data(),
                                    cell.vectors_nm.data(), cell.periodic.data(),
                                    displacements.data()));
}

} // namespace molecular_sdk

#endif
