// Shared corpus JSONL and CLI protocol for the C++ oracle runners (docs/PHASE1.md §7).
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include "hexfloat.hpp"

namespace oracle {

using Vec = std::vector<double>;
using Fields = std::map<std::string, Vec>;
using Shape = std::vector<std::pair<std::string, std::size_t>>;
using EvalFn = std::function<Fields(const Fields&)>;
using LookupFn = std::function<EvalFn(const std::string& stem, bool f32)>;
using ReportFn = std::function<void(std::size_t answered, std::size_t skipped, bool f32)>;

inline const Vec& take(const Fields& in, const std::string& key, std::size_t len) {
  const auto it = in.find(key);
  if (it == in.end()) throw std::invalid_argument("no input `" + key + "`");
  if (it->second.size() != len) {
    throw std::invalid_argument("`" + key + "` has " + std::to_string(it->second.size()) +
                                " values, expected " + std::to_string(len));
  }
  return it->second;
}

inline double scalar(const Fields& in, const std::string& key) { return take(in, key, 1)[0]; }

// A record's `in` object: each entry a hex-float string or an array of them; a matrix's `shape`
// is the corpus's and not an input.
inline Fields inputs(const nlohmann::json& object) {
  Fields fields;
  for (const auto& [key, value] : object.items()) {
    if (key == "shape") continue;
    Vec values;
    if (value.is_string()) {
      values.push_back(parse_hex(value.get<std::string>()));
    } else if (value.is_array()) {
      for (const auto& v : value) {
        if (!v.is_string()) throw std::invalid_argument("`" + key + "`: not a string");
        values.push_back(parse_hex(v.get<std::string>()));
      }
    } else {
      throw std::invalid_argument("`" + key + "`: neither a string nor an array");
    }
    fields.emplace(key, std::move(values));
  }
  return fields;
}

inline std::string line_of(std::uint64_t record, const Fields& out) {
  std::ostringstream line;
  line << "{\"id\":" << record << ",\"out\":{";
  bool first_field = true;
  for (const auto& [field, values] : out) {
    line << (first_field ? "" : ",") << '"' << field << "\":[";
    for (std::size_t i = 0; i < values.size(); ++i) line << (i ? "," : "") << '"' << format_hex(values[i]) << '"';
    line << ']';
    first_field = false;
  }
  line << "}}\n";
  return line.str();
}

inline bool is_f32_stratum(const std::string& stratum) {
  const std::string suffix = "@f32";
  return stratum.size() >= suffix.size() && stratum.compare(stratum.size() - suffix.size(), suffix.size(), suffix) == 0;
}

inline Fields nan_fields(const Shape& shape) {
  Fields out;
  for (const auto& [field, len] : shape) out[field] = Vec(len, std::nan(""));
  return out;
}

inline void check_shape(const std::string& id, const Shape& shape, const Fields& out) {
  if (out.size() != shape.size()) throw std::logic_error(id + ": wrong output fields");
  for (const auto& [field, len] : shape) {
    const auto it = out.find(field);
    if (it == out.end() || it->second.size() != len) {
      throw std::logic_error(id + ": output `" + field + "` has the wrong length");
    }
  }
}

// Answers every line of `path` at its precision (in binary32 the `@f32` lines alone) into `target`.
inline void answer_file(const std::string& path, const std::string& target, bool f32, const EvalFn& eval) {
  std::ifstream file(path);
  if (!file) throw std::runtime_error(path + ": cannot read");
  std::ofstream out(target);
  if (!out) throw std::runtime_error(target + ": cannot write");
  std::string text;
  std::size_t number = 0;
  while (std::getline(file, text)) {
    ++number;
    try {
      const auto record = nlohmann::json::parse(text);
      if (f32 && !is_f32_stratum(record.at("stratum").get<std::string>())) continue;
      const std::uint64_t record_id = record.at("id").get<std::uint64_t>();
      out << line_of(record_id, eval(inputs(record.at("in"))));
    } catch (const std::exception& e) {
      throw std::runtime_error(path + ": line " + std::to_string(number) + ": " + e.what());
    }
  }
  if (!out.flush()) throw std::runtime_error(target + ": write failed");
}

inline int run_cli(std::vector<std::string> args, const char* runner_name, bool supports_f32,
                   const std::string& version_pin, const LookupFn& lookup, const ReportFn& report) {
  if (args.size() == 1 && args[0] == "--version") {
    std::cout << version_pin << '\n';
    return std::cout.flush() ? 0 : 1;
  }
  const bool f32 = supports_f32 && args.size() >= 2 && args[0] == "--precision" && args[1] == "f32";
  if (f32) args.erase(args.begin(), args.begin() + 2);
  if (args.size() < 3 || args[0] != "--out") {
    std::cerr << "usage: " << runner_name << " --version | "
              << (supports_f32 ? "[--precision f32] " : "") << "--out DIR FILE.jsonl…\n";
    return 2;
  }
  const std::string dir = args[1];
  std::size_t answered = 0, skipped = 0;
  for (std::size_t i = 2; i < args.size(); ++i) {
    const std::string& path = args[i];
    const std::size_t slash = path.find_last_of('/');
    std::string stem = path.substr(slash == std::string::npos ? 0 : slash + 1);
    const std::size_t dot = stem.rfind(".jsonl");
    if (dot == std::string::npos || dot + 6 != stem.size()) throw std::invalid_argument(path + ": not a .jsonl file");
    stem.resize(dot);
    const EvalFn eval = lookup(stem, f32);
    if (!eval) {
      ++skipped;
      continue;
    }
    answer_file(path, dir + "/" + stem + ".jsonl", f32, eval);
    ++answered;
  }
  report(answered, skipped, f32);
  return 0;
}

inline int run_main(int argc, char** argv, const char* runner_name, bool supports_f32,
                    const std::string& version_pin, const LookupFn& lookup, const ReportFn& report) {
  try {
    return run_cli(std::vector<std::string>(argv + 1, argv + argc), runner_name, supports_f32, version_pin, lookup,
                   report);
  } catch (const std::exception& e) {
    std::cerr << runner_name << ": " << e.what() << '\n';
    return 1;
  }
}

}  // namespace oracle
