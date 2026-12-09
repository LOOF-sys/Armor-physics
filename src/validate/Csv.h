#pragma once
// Minimal CSV reader for the validation reference data (assets/validation/*.csv).
// Format: header row first, comma-separated, double-quoted fields may contain commas
// and "" escapes, lines starting with '#' are comments, blank lines are ignored.
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace val {

using Row = std::map<std::string, std::string>;

inline std::string trim(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && (unsigned char)s[b] <= ' ') ++b;
    while (e > b && (unsigned char)s[e - 1] <= ' ') --e;
    return s.substr(b, e - b);
}

inline std::vector<std::string> splitCsvLine(const std::string& line) {
    std::vector<std::string> out;
    std::string cur;
    bool q = false;
    for (size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (q) {
            if (c == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') { cur += '"'; ++i; }
                else q = false;
            } else cur += c;
        } else if (c == '"') q = true;
        else if (c == ',') { out.push_back(trim(cur)); cur.clear(); }
        else cur += c;
    }
    out.push_back(trim(cur));
    return out;
}

// Reads a CSV file into rows keyed by header name. Returns false if the file is missing.
inline bool readCsv(const std::string& path, std::vector<Row>& rows, std::string* error = nullptr) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { if (error) *error = "cannot open " + path; return false; }
    std::string line;
    std::vector<std::string> header;
    bool first = true;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (first && line.size() >= 3 && (unsigned char)line[0] == 0xEF && (unsigned char)line[1] == 0xBB &&
            (unsigned char)line[2] == 0xBF)
            line = line.substr(3); // UTF-8 BOM
        const std::string t = trim(line);
        if (t.empty() || t[0] == '#') continue;
        auto cells = splitCsvLine(line);
        if (first) { header = cells; first = false; continue; }
        Row r;
        for (size_t i = 0; i < header.size(); ++i) r[header[i]] = i < cells.size() ? cells[i] : std::string();
        rows.push_back(std::move(r));
    }
    return true;
}

inline const std::string& cell(const Row& r, const std::string& key) {
    static const std::string empty;
    auto it = r.find(key);
    return it == r.end() ? empty : it->second;
}

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// Parses a number; blank / non-numeric -> NaN. Accepts a leading '~' or '<'/'>' (approximate / bound).
inline double num(const Row& r, const std::string& key) {
    std::string s = trim(cell(r, key));
    while (!s.empty() && (s[0] == '~' || s[0] == '<' || s[0] == '>' || s[0] == '=')) s.erase(0, 1);
    if (s.empty()) return kNaN;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str()) return kNaN;
    return v;
}

inline bool has(double v) { return std::isfinite(v); }

inline std::string lower(std::string s) {
    for (char& c : s) c = (char)std::tolower((unsigned char)c);
    return s;
}

inline bool contains(const std::string& hay, const std::string& needle) {
    return lower(hay).find(lower(needle)) != std::string::npos;
}

inline std::string csvEscape(const std::string& s) {
    if (s.find_first_of(",\"\n\r") == std::string::npos) return s;
    std::string o = "\"";
    for (char c : s) { if (c == '"') o += '"'; o += c; }
    return o + "\"";
}

} // namespace val
