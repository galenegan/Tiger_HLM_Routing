#include "sediment_params.hpp"
#include "node_info.hpp"
#include "../models/grain_size.hpp"
#include "../models/hydraulics.hpp"
#include "../utils/finite.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {

// Strip surrounding whitespace
std::string trimField(const std::string& s) {
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    const auto last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

// Accept either comma-separated or tab-separated files
char detectDelimiter(const std::string& header_line) {
    return header_line.find('\t') != std::string::npos ? '\t' : ',';
}

std::vector<std::string> splitLine(const std::string& line, char delim) {
    std::vector<std::string> fields;
    std::istringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, delim)) {
        fields.push_back(trimField(cell));
    }
    // getline yields nothing after a final delimiter, but the row has a blank last cell there
    const std::string trimmed = trimField(line);
    if (!trimmed.empty() && trimmed.back() == delim) fields.emplace_back();
    return fields;
}

// Where a row came from, for error messages
struct RowContext {
    const std::string& csv_path;
    size_t line_no;  // 1 is the header
    std::string at() const { return csv_path + " line " + std::to_string(line_no); }
};

// The whole cell must be a number. std::stod alone reports only "stod: no conversion" and
// accepts trailing text, reading "0.5mm" as 0.5.
double readNumber(const std::string& cell, const std::string& column, const RowContext& row) {
    size_t used = 0;
    double value = 0.0;
    try {
        value = std::stod(cell, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (cell.empty() || used != cell.size()) {
        throw std::runtime_error(row.at() + ", column '" + column + "': '" + cell +
                                 "' is not a number");
    }
    return value;
}

long readInteger(const std::string& cell, const std::string& column, const RowContext& row) {
    size_t used = 0;
    long value = 0;
    try {
        value = std::stol(cell, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (cell.empty() || used != cell.size()) {
        throw std::runtime_error(row.at() + ", column '" + column + "': '" + cell +
                                 "' is not an integer");
    }
    return value;
}

// Value of an optional numeric column; empty when the column is absent or the cell is blank
std::optional<double> optionalField(const std::vector<std::string>& fields,
                                    const std::unordered_map<std::string, int>& idx,
                                    const std::string& name, const RowContext& row) {
    const auto it = idx.find(name);
    if (it == idx.end() || fields[it->second].empty()) return std::nullopt;
    return readNumber(fields[it->second], name, row);
}

// Fills d50_mm, d50_origin, q_bf_m3s and p_sand by the precedence in sediment_params.hpp
void resolveD50(SedLinkParams& p, std::optional<double> d50_mm, std::optional<double> q_bf_m3s,
                const BankfullAreaLaw& area_law, const std::string& where) {
    if (d50_mm) {
        if (!isFiniteValue(*d50_mm) || *d50_mm < 0.0) {
            throw std::runtime_error(where + ": d50_mm must be finite and >= 0, got " +
                                     std::to_string(*d50_mm));
        }
        p.d50_mm = *d50_mm;
        p.d50_origin = D50Origin::Provided;
        p.q_bf_m3s = 0.0;
        p.p_sand = -1.0;
        return;
    }
    if (q_bf_m3s) {
        if (!isFiniteValue(*q_bf_m3s) || !(*q_bf_m3s > 0.0)) {
            throw std::runtime_error(where + ": q_bf_m3s must be finite and positive, got " +
                                     std::to_string(*q_bf_m3s));
        }
        p.q_bf_m3s = *q_bf_m3s;
        p.d50_origin = D50Origin::QbfColumn;
    } else {
        if (!(area_law.coef > 0.0)) {
            throw std::runtime_error(where + " has neither d50_mm nor q_bf_m3s; set "
                                     "sediment.q_bf_area_coef and sediment.q_bf_area_exp to "
                                     "estimate Q_bf from drainage area");
        }
        p.q_bf_m3s = area_law.coef * std::pow(p.drain_area_km2, area_law.exp);
        p.d50_origin = D50Origin::QbfAreaLaw;
    }
    const double slope = std::max(p.channel_slope, hydraulics::SLOPE_MIN);
    const grain_size::BedMaterial bed = grain_size::toninaD50(slope, p.q_bf_m3s);
    p.d50_mm = bed.d50_mm;
    p.p_sand = bed.p_sand;
}

} // namespace

std::vector<SedLinkParams> loadSedLinkParams(const std::string& csv_path,
                                             const std::unordered_map<size_t, NodeInfo>& node_map,
                                             const BankfullAreaLaw& area_law) {
    std::ifstream in(csv_path);
    if (!in.is_open()) {
        throw std::runtime_error("Failed to open parameter file: " + csv_path);
    }

    std::string line;
    // Read header
    if (!std::getline(in, line)) {
        throw std::runtime_error("Empty parameter file: " + csv_path);
    }
    const char delim = detectDelimiter(line);
    const std::vector<std::string> headers = splitLine(line, delim);

    // Map header name to column index
    std::unordered_map<std::string,int> idx;
    for (int i = 0; i < static_cast<int>(headers.size()); ++i) {
        idx[headers[i]] = i;
    }

    // Required columns: match CSV's names
    const std::vector<std::string> required = {
        "stream_id",
        "channel_slope",
        "channel_manning_n",
        "width_a",
        "width_b",
        "drain_area_km2",
    };
    for (auto& name : required) {
        if (idx.find(name) == idx.end()) {
            // Report what was actually parsed
            std::string found;
            for (const auto& h : headers) found += " '" + h + "'";
            throw std::runtime_error(
                "Missing required column '" + name + "' in " + csv_path +
                ". Columns found:" + found +
                ". Expected a header row with columns separated by commas or tabs.");
        }
    }

    // Building a stream_id -> index map
    std::unordered_map<int, size_t> id_to_idx;
    for (const auto& [key, value] : node_map) {
        id_to_idx[value.stream_id] = key;
    }

    // Initializing output to fill in.
    std::vector<SedLinkParams> out(node_map.size());
    std::vector<bool> filled(out.size(), false);
    for (const auto& [key, value] : node_map) {
        if (key >= out.size()) {
            throw std::runtime_error(
                "node index " + std::to_string(key) + " exceeds the link count (" +
                std::to_string(out.size()) + "); node indices must be contiguous from 0");
        }
    }

    size_t line_no = 1;  // the header
    while (std::getline(in, line)) {
        ++line_no;
        if (trimField(line).empty()) continue;
        const RowContext row{csv_path, line_no};
        const std::vector<std::string> fields = splitLine(line, delim);
        if (fields.size() < headers.size()) {
            throw std::runtime_error(row.at() + " has " + std::to_string(fields.size()) +
                                     " field(s); the header has " + std::to_string(headers.size()));
        }
        auto number = [&](const char* name) { return readNumber(fields[idx.at(name)], name, row); };

        SedLinkParams p;
        p.stream_id = readInteger(fields[idx.at("stream_id")], "stream_id", row);
        // Optional next_stream: default to -1 when the column is absent or blank
        auto it_next = idx.find("next_stream_id");
        if (it_next != idx.end()) {
            const std::string& v = fields[it_next->second];
            if (!v.empty())
                p.next_stream_id = readInteger(v, "next_stream_id", row);
            else
                p.next_stream_id = -1;
        } else {
            p.next_stream_id = -1;
        }

        // std::stod accepts cells such as "nan" and "inf", so every value is screened
        const std::string where = "stream_id " + std::to_string(p.stream_id) + " (" + row.at() + ")";
        auto requirePositive = [&](double v, const char* name) {
            if (!isFiniteValue(v) || !(v > 0.0)) {
                throw std::runtime_error(where + ": " + name + " must be finite and positive, got " +
                                         std::to_string(v));
            }
        };

        // direct mappings
        p.channel_slope = number("channel_slope");
        // Nonfinite slopes and the -9999 no-data value are floored like any slope below SLOPE_MIN
        p.slope_floored = !isFiniteValue(p.channel_slope) || p.channel_slope < hydraulics::SLOPE_MIN;
        if (p.slope_floored) p.channel_slope = hydraulics::SLOPE_MIN;
        p.channel_manning_n = number("channel_manning_n");
        requirePositive(p.channel_manning_n, "channel_manning_n");
        p.width_a = number("width_a");
        requirePositive(p.width_a, "width_a");
        p.width_b = number("width_b");
        if (!isFiniteValue(p.width_b)) {
            throw std::runtime_error(where + ": width_b must be finite, got " +
                                     std::to_string(p.width_b));
        }
        p.drain_area_km2 = number("drain_area_km2");
        requirePositive(p.drain_area_km2, "drain_area_km2");
        p.channel_width = hydraulics::solveWidth(p.width_a, p.width_b, p.drain_area_km2);
        resolveD50(p, optionalField(fields, idx, "d50_mm", row),
                   optionalField(fields, idx, "q_bf_m3s", row), area_law, where);

        auto it = id_to_idx.find(p.stream_id);
        if (it == id_to_idx.end()) {
            throw std::runtime_error(where + " is not in the routing network");
        }
        const size_t out_index = it->second;
        if (out_index >= out.size()) {
            throw std::runtime_error("node index " + std::to_string(out_index) +
                                     " out of range for " + std::to_string(out.size()) + " links");
        }

        if (filled[out_index]) {
            throw std::runtime_error(where + " repeats a stream_id already read");
        }
        out[out_index] = p;
        filled[out_index] = true;
    }

    size_t n_missing = 0;
    for (const auto& [index, node] : node_map) {
        if (!filled[index]) {
            ++n_missing;
        }
    }
    if (n_missing > 0) {
        throw std::runtime_error(std::to_string(n_missing) + " network link(s) missing from " + csv_path);
    }

    return out;
}