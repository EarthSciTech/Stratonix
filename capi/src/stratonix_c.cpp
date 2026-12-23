// C API implementation: converts exceptions to status codes and a thread-local message.
#include "stratonix_c.h"

#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/package/pipeline.hpp"
#include "stratonix/package/simulate.hpp"
#include "stratonix/package/uncertainty.hpp"
#include "stratonix/core/units.hpp"
#include <filesystem>
#include "capi_extensions.hpp"

using namespace stratonix;

struct stx_model {
  ModelPtr model;
  desc::Description description;
};
struct stx_description {
  desc::Description d;
  desc::Node doc;  ///< the document, edited by stx_description_set_parameter
  std::filesystem::path base_dir;
};

namespace {
thread_local std::string g_err;

template <class F>
stx_status guard(F&& f) {
  g_err.clear();
  try {
    f();
    return STX_OK;
  } catch (const Error& e) {
    g_err = e.what();
    return static_cast<stx_status>(static_cast<int>(e.code()));
  } catch (const std::exception& e) {
    g_err = e.what();
    return STX_E_INTERNAL;
  } catch (...) {
    g_err = "unknown error";
    return STX_E_INTERNAL;
  }
}
}  // namespace

extern "C" {

int stx_capi_version(void) { return STX_CAPI_VERSION_MAJOR * 100 + STX_CAPI_VERSION_MINOR; }
const char* stx_library_version(void) { return build_info().version.c_str(); }
const char* stx_last_error(void) { return g_err.c_str(); }

stx_status stx_validate(const char* path) {
  return guard([&] {
    if (!path) throw Error(ErrorCode::InvalidArgument, "path is NULL");
    auto r = desc::validate_description(path);
    if (!r.ok()) throw Error(ErrorCode::Validation, r.text());
  });
}

stx_status stx_model_build(const char* path, stx_model** out) {
  return guard([&] {
    if (!path || !out) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    *out = nullptr;
    auto h = std::make_unique<stx_model>();
    h->description = desc::load_description(path);
    BuildOptions o;
    h->model = build_only(h->description, o).model;
    *out = h.release();
  });
}

void stx_model_free(stx_model* m) { delete m; }

stx_status stx_model_counts(const stx_model* m, int* h, int* u, int* f) {
  return guard([&] {
    if (!m) throw Error(ErrorCode::InvalidArgument, "model is NULL");
    auto& i = m->model->info();
    if (h) *h = static_cast<int>(i.horizons.size());
    if (u) *u = static_cast<int>(i.units.size());
    if (f) *f = static_cast<int>(i.faults.size());
  });
}

const char* stx_status_name(stx_status s) {
  switch (s) {
    case STX_OK: return "STX_OK";
    case STX_E_INVALID_ARGUMENT: return "STX_E_INVALID_ARGUMENT";
    case STX_E_IO: return "STX_E_IO";
    case STX_E_PARSE: return "STX_E_PARSE";
    case STX_E_VALIDATION: return "STX_E_VALIDATION";
    case STX_E_BUILD: return "STX_E_BUILD";
    case STX_E_CHECK_FAILED: return "STX_E_CHECK_FAILED";
    case STX_E_NOT_IMPLEMENTED: return "STX_E_NOT_IMPLEMENTED";
    case STX_E_UNSUPPORTED: return "STX_E_UNSUPPORTED";
    case STX_E_INTERNAL: return "STX_E_INTERNAL";
  }
  return "STX_E_UNKNOWN";
}

const char* stx_model_fault_name(const stx_model* m, int i) {
  if (!m || i < 0 || i >= static_cast<int>(m->model->info().faults.size())) return nullptr;
  return m->model->info().faults[static_cast<std::size_t>(i)].name.c_str();
}

const char* stx_model_horizon_name(const stx_model* m, int i) {
  if (!m || i < 0 || i >= static_cast<int>(m->model->info().horizons.size())) return nullptr;
  return m->model->info().horizons[static_cast<std::size_t>(i)].name.c_str();
}

stx_status stx_model_evaluate(const stx_model* m, size_t n, const double* xyz, int32_t* unit_out,
                              uint64_t* block_out, double* scalar_out) {
  return guard([&] {
    if (!m || (!xyz && n)) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    std::vector<Vec3> pts(n);
    for (size_t i = 0; i < n; ++i) pts[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    unsigned f = (unit_out ? kEvalUnit : 0u) | (block_out ? kEvalBlock : 0u) | (scalar_out ? kEvalScalars : 0u);
    EvalResult r;
    m->model->evaluate(pts, f, r);
    if (unit_out) std::memcpy(unit_out, r.unit.data(), n * sizeof(int32_t));
    if (block_out) std::memcpy(block_out, r.block.data(), n * sizeof(uint64_t));
    if (scalar_out) std::memcpy(scalar_out, r.scalar.data(), r.scalar.size() * sizeof(double));
  });
}

stx_status stx_model_horizon_grid(const stx_model* m, int horizon, double x0, double y0, double dx, double dy,
                                  size_t nx, size_t ny, int64_t block, double* z_out) {
  return guard([&] {
    if (!m || !z_out) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    capi_ext::horizon_grid(*m->model, horizon, x0, y0, dx, dy, nx, ny, block, z_out);
  });
}

stx_status stx_build_to_folder(const char* path, const char* out_dir) {
  return guard([&] {
    if (!path || !out_dir) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    BuildOptions o;
    auto r = run_build(path, out_dir, o, "capi:build");
    if (!r.checks_passed) throw Error(ErrorCode::CheckFailed, "one or more checks failed; see checks_report.txt");
  });
}

stx_status stx_export(const char* path, const char* out_dir, const char* formats) {
  return guard([&] {
    if (!path || !out_dir) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    capi_ext::export_formats(path, out_dir, formats ? formats : "");
  });
}

stx_status stx_package(const char* path, const char* out_dir, const char* options_json) {
  return guard([&] {
    if (!path || !out_dir) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    capi_ext::package(path, out_dir, options_json ? options_json : "");
  });
}

// ---- C API 1.2: parameters set before building (STX-TN-13 section 7) ----
stx_status stx_description_load(const char* path, stx_description** out) {
  return guard([&] {
    if (!path || !out) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    *out = nullptr;
    auto h = std::make_unique<stx_description>();
    h->d = desc::load_description(path);
    h->doc = h->d.resolved;
    h->base_dir = std::filesystem::path(path).parent_path();
    *out = h.release();
  });
}
void stx_description_free(stx_description* d) { delete d; }
stx_status stx_description_get_parameter(const stx_description* d, const char* path, double* value, char* unit, size_t unit_len) {
  return guard([&] {
    if (!d || !path || !value) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    std::string u;
    if (!unc::get_parameter(d->doc, path, value, &u)) throw Error(ErrorCode::InvalidArgument, std::string("no scalar parameter at '") + path + "'", path);
    if (unit && unit_len) {
      std::strncpy(unit, u.c_str(), unit_len - 1);
      unit[unit_len - 1] = 0;
    }
  });
}
stx_status stx_description_set_parameter(stx_description* d, const char* path, double value, const char* unit) {
  return guard([&] {
    if (!d || !path) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    double old = 0;
    std::string own;
    if (!unc::get_parameter(d->doc, path, &old, &own)) throw Error(ErrorCode::InvalidArgument, std::string("no scalar parameter at '") + path + "'", path);
    double v = value;
    if (unit && own != unit) {
      auto from = find_unit(unit), to = find_unit(own);
      if (!from || !to || from->dim != to->dim)
        throw Error(ErrorCode::InvalidArgument, std::string("unit '") + unit + "' cannot be converted to the parameter's unit '" + own + "'", path);
      v = value * from->to_si / to->to_si;
    }
    unc::set_parameter(d->doc, path, v, own, "user_instruction", "set through the C API");
  });
}
stx_status stx_model_build_from(const stx_description* d, stx_model** out) {
  return guard([&] {
    if (!d || !out) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    *out = nullptr;
    auto h = std::make_unique<stx_model>();
    auto rep = desc::validate_description_text(desc::to_json(d->doc), d->base_dir, &h->description);
    if (!rep.ok()) throw Error(ErrorCode::Validation, rep.text());
    BuildOptions o;
    h->model = build_only(h->description, o).model;
    *out = h.release();
  });
}
stx_status stx_ensemble_run(const char* path, const char* out_dir, const char* options_json) {
  return guard([&] {
    if (!path || !out_dir) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    ensure_new_output_dir(out_dir);
    unc::EnsembleOptions o;
    o.base_build = true;
    if (options_json && *options_json) {
      auto n = desc::parse_document(options_json, "options_json");
      if (auto* x = n.get("members")) o.members = static_cast<int>(x->number);
      if (auto* x = n.get("seed")) o.seed = static_cast<std::int64_t>(x->number);
      if (auto* x = n.get("threads")) o.threads = static_cast<unsigned>(x->number);
      if (auto* x = n.get("figures")) o.figures = x->boolean;
    }
    unc::run_ensemble(path, out_dir, o);
  });
}

stx_status stx_simulate_run(const char* path, const char* out_dir, const char* options_json) {
  return guard([&] {
    if (!path || !out_dir) throw Error(ErrorCode::InvalidArgument, "NULL argument");
    SimulateOptions o;
    if (options_json && *options_json) {
      auto n = desc::parse_document(options_json, "options_json");
      if (auto* x = n.get("threads")) o.threads = static_cast<unsigned>(x->number);
      if (auto* x = n.get("figures")) o.figures = x->boolean;
    }
    const auto r = run_simulate(desc::load_description(path), out_dir, o);
    if (!r.converged || !r.checks.passed()) throw Error(ErrorCode::CheckFailed, "the simulation did not pass its checks (see simulate_report.txt)");
  });
}

}  // extern "C"
