/// @file DiagnosticReader.h
/// Header-only C++ reader for ELM diagnostic binary files (ELMDIAG1 format).
///
/// Reads the unformatted binary output from ElmDiagnostics.F90.
///
/// File format (stream access):
///   Header:
///     - magic: 'ELMDIAG1' (8 bytes)
///     - label_len: int32 (should be 64)
///   Records (repeated until EOF):
///     - timestep: int32
///     - label: char[label_len]
///     - ndims: int32
///       - ndims ==  0: scalar float64
///       - ndims ==  1: int32 n + float64[n]
///       - ndims ==  2: int32 n1, int32 n2 + float64[n1*n2] (Fortran col-major)
///       - ndims == -1: int32 n + int32[n]

#ifndef ELMXX_DIAGNOSTIC_READER_H
#define ELMXX_DIAGNOSTIC_READER_H

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace elmxx {

// ── Data record ─────────────────────────────────────────────────────────

struct DiagRecord {
  int timestep = 0;
  std::string label;     // full label, e.g. "surfrad_in:forc_solad"
  std::string routine;   // e.g. "surfrad"
  std::string direction; // "in", "out", or "snapshot"
  std::string varname;   // e.g. "forc_solad"
  int ndims = 0;

  // Payload — exactly one is populated based on ndims
  double scalar = 0.0;           // ndims == 0
  std::vector<double> data1d;    // ndims == 1
  std::vector<double> data2d;    // ndims == 2 (stored row-major)
  int n1 = 0, n2 = 0;           // original Fortran dimensions for 2D
  std::vector<int32_t> idata;    // ndims == -1
};

// ── Reader class ────────────────────────────────────────────────────────

class DiagnosticReader {
public:
  /// Construct and read the entire binary file into memory.
  explicit DiagnosticReader(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) {
      throw std::runtime_error("DiagnosticReader: cannot open " + path);
    }

    // ── Header ──
    char magic[8];
    f.read(magic, 8);
    if (!f || std::string(magic, 8) != "ELMDIAG1") {
      throw std::runtime_error("DiagnosticReader: invalid magic in " + path);
    }

    int32_t label_len = 0;
    f.read(reinterpret_cast<char *>(&label_len), 4);
    if (label_len != 64) {
      throw std::runtime_error("DiagnosticReader: unexpected label_len=" +
                               std::to_string(label_len));
    }

    // ── Records ──
    std::vector<char> label_buf(label_len);
    while (true) {
      int32_t ts = 0;
      f.read(reinterpret_cast<char *>(&ts), 4);
      if (!f || f.gcount() < 4) break; // EOF

      f.read(label_buf.data(), label_len);
      if (!f) break;

      int32_t ndims = 0;
      f.read(reinterpret_cast<char *>(&ndims), 4);
      if (!f) break;

      DiagRecord rec;
      rec.timestep = ts;
      rec.label = trim(std::string(label_buf.data(), label_len));
      rec.ndims = ndims;

      // Parse label → routine / direction / varname
      parse_label(rec);

      // Read payload
      if (ndims == 0) {
        f.read(reinterpret_cast<char *>(&rec.scalar), 8);
      } else if (ndims == 1) {
        int32_t n = 0;
        f.read(reinterpret_cast<char *>(&n), 4);
        rec.data1d.resize(n);
        f.read(reinterpret_cast<char *>(rec.data1d.data()), n * 8);
      } else if (ndims == 2) {
        int32_t n1 = 0, n2 = 0;
        f.read(reinterpret_cast<char *>(&n1), 4);
        f.read(reinterpret_cast<char *>(&n2), 4);
        rec.n1 = n1;
        rec.n2 = n2;
        // Read Fortran column-major data
        std::vector<double> col_major(n1 * n2);
        f.read(reinterpret_cast<char *>(col_major.data()), n1 * n2 * 8);
        // Transpose to row-major: rec.data2d[i*n2 + j] = col_major[j*n1 + i]
        rec.data2d.resize(n1 * n2);
        for (int i = 0; i < n1; ++i) {
          for (int j = 0; j < n2; ++j) {
            rec.data2d[i * n2 + j] = col_major[j * n1 + i];
          }
        }
      } else if (ndims == -1) {
        int32_t n = 0;
        f.read(reinterpret_cast<char *>(&n), 4);
        rec.idata.resize(n);
        f.read(reinterpret_cast<char *>(rec.idata.data()), n * 4);
      } else {
        throw std::runtime_error("DiagnosticReader: unknown ndims=" +
                                 std::to_string(ndims) + " at label '" +
                                 rec.label + "'");
      }
      if (!f) break;

      // Index by (timestep, label) and by timestep
      auto key = std::make_pair(ts, rec.label);
      index_[key].push_back(records_.size());
      by_timestep_[ts].push_back(records_.size());
      records_.push_back(std::move(rec));
    }
  }

  /// Number of distinct timesteps in the file.
  int num_timesteps() const {
    return static_cast<int>(by_timestep_.size());
  }

  /// Sorted list of timestep indices.
  std::vector<int> timesteps() const {
    std::vector<int> ts;
    ts.reserve(by_timestep_.size());
    for (auto &kv : by_timestep_)
      ts.push_back(kv.first);
    return ts;
  }

  /// Total number of records in the file.
  size_t num_records() const { return records_.size(); }

  /// All unique labels.
  std::vector<std::string> labels() const {
    std::set<std::string> s;
    for (auto &r : records_) s.insert(r.label);
    return std::vector<std::string>(s.begin(), s.end());
  }

  /// Get the first record matching (timestep, full_label). Throws if not found.
  const DiagRecord &get(int timestep, const std::string &full_label) const {
    auto it = index_.find({timestep, full_label});
    if (it == index_.end() || it->second.empty()) {
      throw std::runtime_error("DiagnosticReader::get: not found (" +
                               std::to_string(timestep) + ", " + full_label +
                               ")");
    }
    return records_[it->second[0]];
  }

  /// Get the Nth record matching (timestep, full_label). Throws if not found.
  const DiagRecord &get_nth(int timestep, const std::string &full_label,
                            int occurrence) const {
    auto it = index_.find({timestep, full_label});
    if (it == index_.end() ||
        static_cast<int>(it->second.size()) <= occurrence) {
      throw std::runtime_error(
          "DiagnosticReader::get_nth: not found (" +
          std::to_string(timestep) + ", " + full_label + ", occ=" +
          std::to_string(occurrence) + ")");
    }
    return records_[it->second[occurrence]];
  }

  /// Count occurrences of a label at a given timestep.
  int count(int timestep, const std::string &full_label) const {
    auto it = index_.find({timestep, full_label});
    if (it == index_.end()) return 0;
    return static_cast<int>(it->second.size());
  }

  /// Get all input variables for a routine at a given timestep.
  /// Returns map: varname → DiagRecord (first occurrence per varname).
  std::map<std::string, const DiagRecord *>
  get_inputs(const std::string &routine, int timestep) const {
    return get_by_direction(routine, "in", timestep);
  }

  /// Get all output variables for a routine at a given timestep.
  std::map<std::string, const DiagRecord *>
  get_outputs(const std::string &routine, int timestep) const {
    return get_by_direction(routine, "out", timestep);
  }

  /// Get all snapshot variables for a routine at a given timestep.
  std::map<std::string, const DiagRecord *>
  get_snapshots(const std::string &routine, int timestep) const {
    return get_by_direction(routine, "snapshot", timestep);
  }

  // ── Topology helpers (colmeta records at timestep 1) ──

  std::vector<int32_t> get_filter_nourbanp() const {
    return get_int_array("colmeta:filter_nourbanp");
  }

  std::vector<int32_t> get_filter_urbanc() const {
    return get_int_array("colmeta:filter_urbanc");
  }

  std::vector<int32_t> get_filter_urbanl() const {
    return get_int_array("colmeta:filter_urbanl");
  }

  std::vector<int32_t> get_patch_column() const {
    return get_int_array("colmeta:patch_column");
  }

  std::vector<int32_t> get_patch_landunit() const {
    return get_int_array("colmeta:patch_landunit");
  }

  std::vector<int32_t> get_col_landunit() const {
    return get_int_array("colmeta:col_landunit");
  }

  std::vector<int32_t> get_patch_gridcell() const {
    return get_int_array("colmeta:patch_gridcell");
  }

  /// Total number of records.
  size_t size() const { return records_.size(); }

private:
  std::vector<DiagRecord> records_;
  // Index: (timestep, label) → vector of indices into records_
  std::map<std::pair<int, std::string>, std::vector<size_t>> index_;
  // Index: timestep → vector of indices into records_
  std::map<int, std::vector<size_t>> by_timestep_;

  static std::string trim(const std::string &s) {
    size_t start = s.find_first_not_of(" \t\0");
    if (start == std::string::npos) return "";
    size_t end = s.find_last_not_of(" \t\0");
    return s.substr(start, end - start + 1);
  }

  static void parse_label(DiagRecord &rec) {
    auto colon = rec.label.find(':');
    if (colon != std::string::npos) {
      std::string prefix = rec.label.substr(0, colon);
      rec.varname = rec.label.substr(colon + 1);

      if (prefix.size() >= 3 &&
          prefix.substr(prefix.size() - 3) == "_in") {
        rec.routine = prefix.substr(0, prefix.size() - 3);
        rec.direction = "in";
      } else if (prefix.size() >= 4 &&
                 prefix.substr(prefix.size() - 4) == "_out") {
        rec.routine = prefix.substr(0, prefix.size() - 4);
        rec.direction = "out";
      } else {
        rec.routine = prefix;
        rec.direction = "snapshot";
      }
    } else {
      rec.routine = "";
      rec.varname = rec.label;
      rec.direction = "snapshot";
    }
  }

  std::map<std::string, const DiagRecord *>
  get_by_direction(const std::string &routine, const std::string &dir,
                   int timestep) const {
    std::map<std::string, const DiagRecord *> result;
    auto it = by_timestep_.find(timestep);
    if (it == by_timestep_.end())
      return result;
    for (auto idx : it->second) {
      auto &r = records_[idx];
      if (r.routine == routine && r.direction == dir) {
        if (result.find(r.varname) == result.end()) {
          result[r.varname] = &r;
        }
      }
    }
    return result;
  }

  std::vector<int32_t> get_int_array(const std::string &label) const {
    // Search in timestep 1 first, then any timestep
    for (int ts : {1}) {
      auto it = index_.find({ts, label});
      if (it != index_.end() && !it->second.empty()) {
        const auto &rec = records_[it->second[0]];
        if (rec.ndims == -1) return rec.idata;
      }
    }
    // Fallback: scan all records
    for (auto &r : records_) {
      if (r.label == label && r.ndims == -1) {
        return r.idata;
      }
    }
    throw std::runtime_error("DiagnosticReader: integer array '" + label +
                             "' not found");
  }
};

} // namespace elmxx

#endif // ELMXX_DIAGNOSTIC_READER_H
