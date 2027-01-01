#pragma once
#include <filesystem>
#include <istream>
#include <fstream>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <string_view>

namespace grite_run {
struct Asset {
    std::string path;
    std::string sha256;
    std::filesystem::path resolved;
};
struct RunFile {
    std::string command;
    std::map<std::string, std::string> arguments;
    std::map<std::string, Asset> assets;
    std::string sha256;
};
RunFile load(const std::filesystem::path& path);
void write_provenance(std::ostream& out, const RunFile& run);
std::string sha256(std::string_view bytes);
std::string sha256_file(const std::filesystem::path& path);

// Hash the exact bytes consumed by the native text reader, not a separate
// earlier open of the file. Validate before invoking any physics solver.
class VerifiedAsset {
public:
    explicit VerifiedAsset(const Asset& asset);
    ~VerifiedAsset();
    VerifiedAsset(const VerifiedAsset&) = delete;
    VerifiedAsset& operator=(const VerifiedAsset&) = delete;
    std::istream& stream();
    std::string verify(); // Empty expected digest is allowed for direct checkpoint input.
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace grite_run

