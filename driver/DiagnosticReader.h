/// @file DiagnosticReader.h
/// C++ reader for ELM ELMDIAG1 binary diagnostic files.
///
/// Mirrors the Python DiagnosticReader in elmpy/harness/diagnostic_reader.py.
/// Header-only — no library dependency beyond <cstdio>, <cstring>, <vector>,
/// <string>, <map>, <stdexcept>, <cassert>.

#ifndef ELMXX_DIAGNOSTIC_READER_H
#define ELMXX_DIAGNOSTIC_READER_H

#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace ELMXX {

/// A single diagnostic record from the binary file.
struct DiagnosticRecord {
  int         timestep;     ///< 1-based timestep index
  std::string label;        ///< Full label, e.g. "surfrad_in:albd"
  std::string routine;      ///< Parsed routine name, e.g. "surfrad"
  std::string direction;    ///< "in", "out", or "snapshot"
  std::string varname;      ///< Parsed variable name, e.g. "albd"
  int         ndims;        ///< 0=scalar, 1=1D real, 2=2D real, -1=1D int
  int         dim1;         ///< First dimension (0 for scalar)
  int         dim2;         ///< Second dimension (0 unless ndims==2)

  // Data storage — exactly one of these is populated.
  double              scalar;    ///< Valid when ndims==0
  std::vector<double> real1d;    ///< Valid when ndims==1
  std::vector<double> real2d;    ///< Valid when ndims==2, row-major C order
  std::vector<int>    int1d;     ///< Valid when ndims==-1
};

/// Read and index an ELMDIAG1 binary file.
///
/// Usage:
/// @code
///   DiagnosticReader reader("/path/to/elm_diagnostics.bin");
///   auto inputs = reader.getInputs(1, "surfrad");
///   // inputs["albd"] is a const DiagnosticRecord*
///   const double* albd = inputs.at("albd")->real2d.data();
/// @endcode
class DiagnosticReader {
public:
  explicit DiagnosticReader(const std::string &filepath) {
    FILE *f = fopen(filepath.c_str(), "rb");
    if (!f)
      throw std::runtime_error("Cannot open: " + filepath);

    // --- Read header ---
    char magic[8];
    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, "ELMDIAG1", 8) != 0) {
      fclose(f);
      throw std::runtime_error("Invalid magic in " + filepath);
    }
    int32_t label_len;
    fread(&label_len, 4, 1, f);
    if (label_len != 64) {
      fclose(f);
      throw std::runtime_error("Unexpected label_len: " +
                               std::to_string(label_len));
    }

    // --- Read records ---
    std::vector<char> label_buf(label_len + 1, '\0');
    while (true) {
      int32_t timestep;
      if (fread(&timestep, 4, 1, f) != 1)
        break; // EOF

      fread(label_buf.data(), 1, label_len, f);
      label_buf[label_len] = '\0';
      // Trim trailing nulls and spaces
      std::string label(label_buf.data());
      while (!label.empty() && (label.back() == ' ' || label.back() == '\0'))
        label.pop_back();

      int32_t ndims;
      fread(&ndims, 4, 1, f);

      DiagnosticRecord rec;
      rec.timestep = timestep;
      rec.label    = label;
      rec.ndims    = ndims;
      rec.dim1     = 0;
      rec.dim2     = 0;
      rec.scalar   = 0.0;

      if (ndims == 0) {
        // Scalar float64
        fread(&rec.scalar, 8, 1, f);
      } else if (ndims == 1) {
        // 1D real array
        int32_t n;
        fread(&n, 4, 1, f);
        rec.dim1 = n;
        rec.real1d.resize(n);
        fread(rec.real1d.data(), 8, n, f);
      } else if (ndims == 2) {
        // 2D real array (Fortran column-major in file)
        int32_t n1, n2;
        fread(&n1, 4, 1, f);
        fread(&n2, 4, 1, f);
        rec.dim1 = n1;
        rec.dim2 = n2;
        // Keep Fortran column-major order — matches Kokkos LayoutLeft.
        // Element (i,j) is at index j*n1 + i.
        rec.real2d.resize(n1 * n2);
        fread(rec.real2d.data(), 8, n1 * n2, f);
      } else if (ndims == -1) {
        // 1D integer array
        int32_t n;
        fread(&n, 4, 1, f);
        rec.dim1 = n;
        rec.int1d.resize(n);
        fread(rec.int1d.data(), 4, n, f);
      } else {
        fclose(f);
        throw std::runtime_error("Unknown ndims=" + std::to_string(ndims) +
                                 " at label '" + label + "'");
      }

      // Parse label: "routine_in:varname" or "routine_out:varname"
      auto colon = label.find(':');
      if (colon != std::string::npos) {
        auto prefix  = label.substr(0, colon);
        rec.varname  = label.substr(colon + 1);
        if (prefix.size() >= 3 &&
            prefix.substr(prefix.size() - 3) == "_in") {
          rec.routine   = prefix.substr(0, prefix.size() - 3);
          rec.direction = "in";
        } else if (prefix.size() >= 4 &&
                   prefix.substr(prefix.size() - 4) == "_out") {
          rec.routine   = prefix.substr(0, prefix.size() - 4);
          rec.direction = "out";
        } else {
          rec.routine   = prefix;
          rec.direction = "snapshot";
        }
      } else {
        rec.routine   = "";
        rec.varname   = label;
        rec.direction = "snapshot";
      }

      records_.push_back(std::move(rec));
    }
    fclose(f);

    // Build index: [timestep] -> list of record indices
    for (size_t i = 0; i < records_.size(); ++i)
      byTimestep_[records_[i].timestep].push_back(i);
  }

  /// Number of timesteps in the file.
  int numTimesteps() const { return static_cast<int>(byTimestep_.size()); }

  /// Sorted list of timestep indices.
  std::vector<int> timesteps() const {
    std::vector<int> ts;
    ts.reserve(byTimestep_.size());
    for (auto &kv : byTimestep_)
      ts.push_back(kv.first);
    return ts;
  }

  /// Get input fields for a routine at a timestep.
  /// Returns map: varname -> pointer to DiagnosticRecord (first occurrence).
  std::map<std::string, const DiagnosticRecord *>
  getInputs(int timestep, const std::string &routine) const {
    std::map<std::string, const DiagnosticRecord *> result;
    auto it = byTimestep_.find(timestep);
    if (it == byTimestep_.end())
      return result;
    for (auto idx : it->second) {
      auto &rec = records_[idx];
      if (rec.routine == routine && rec.direction == "in") {
        if (result.find(rec.varname) == result.end())
          result[rec.varname] = &rec;
      }
    }
    return result;
  }

  /// Get output fields for a routine at a timestep.
  std::map<std::string, const DiagnosticRecord *>
  getOutputs(int timestep, const std::string &routine) const {
    std::map<std::string, const DiagnosticRecord *> result;
    auto it = byTimestep_.find(timestep);
    if (it == byTimestep_.end())
      return result;
    for (auto idx : it->second) {
      auto &rec = records_[idx];
      if (rec.routine == routine && rec.direction == "out") {
        if (result.find(rec.varname) == result.end())
          result[rec.varname] = &rec;
      }
    }
    return result;
  }

  /// Get snapshot fields for a routine prefix at a timestep.
  /// Snapshot records have labels like "soiltemp_therm:varname" where the
  /// prefix is neither "_in" nor "_out".
  std::map<std::string, const DiagnosticRecord *>
  getSnapshots(int timestep, const std::string &routine) const {
    std::map<std::string, const DiagnosticRecord *> result;
    auto it = byTimestep_.find(timestep);
    if (it == byTimestep_.end())
      return result;
    for (auto idx : it->second) {
      auto &rec = records_[idx];
      if (rec.routine == routine && rec.direction == "snapshot") {
        if (result.find(rec.varname) == result.end())
          result[rec.varname] = &rec;
      }
    }
    return result;
  }

  /// Total number of records in the file.
  size_t numRecords() const { return records_.size(); }

private:
  std::vector<DiagnosticRecord>        records_;
  std::map<int, std::vector<size_t>>   byTimestep_;
};

} // namespace ELMXX

#endif // ELMXX_DIAGNOSTIC_READER_H
