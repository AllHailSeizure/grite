#pragma once

#include <filesystem>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace grite_checkpoint {

struct Request {
    std::filesystem::path directory;
    std::size_t batch_rays = 64;
    // 0 means unlimited. A deliberate early stop is not a completed run.
    std::size_t limit_batches = 0;
    bool resume = false;
    std::map<std::string, std::string> arguments;
    std::map<std::string, std::string> asset_sha256;
    std::string run_sha256;
    std::string validation_plan_sha256;
};

class Incomplete : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Record codecs must encode one line without newlines and decode/validate it
// on both fresh and restored runs. The callback receives [begin,end), and must
// return exactly one record per index or throw. No unresolved batch is saved.
void execute(const Request& request, std::string_view command,
    std::size_t count,
    const std::function<std::vector<std::string>(std::size_t,std::size_t)>& compute,
    const std::function<void(const std::string&)>& validate,
    const std::function<void(const std::string&)>& consume);

} // namespace grite_checkpoint
