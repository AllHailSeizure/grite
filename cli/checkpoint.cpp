#include "checkpoint.hpp"
#include "runfile.hpp"
#include <grite/version.hpp>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string_view>
#include <system_error>

#ifdef _WIN32
#include <windows.h>
#else
#include <cerrno>
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#endif

namespace grite_checkpoint {
namespace fs = std::filesystem;
namespace {
constexpr std::size_t max_record_bytes = 2048;
[[noreturn]] void bad(std::string message) {
    throw std::runtime_error("checkpoint: " + message);
}

bool regular_exists(const fs::path& path) {
    std::error_code ec;
    const auto status = fs::symlink_status(path, ec);
    if (ec == std::errc::no_such_file_or_directory) return false;
    if (ec) bad("cannot inspect " + path.string());
    if (!fs::exists(status)) return false;
    if (!fs::is_regular_file(status)) bad("not a regular file: " + path.string());
    return true;
}

// Exclusive OS lock, automatically released on process exit. Keep the lock
// file rather than deleting it (unlinking an active lock inode is unsafe).
class Lock {
public:
    explicit Lock(const fs::path& path) {
        regular_exists(path);
#ifdef _WIN32
        handle_ = CreateFileW(path.c_str(), GENERIC_READ | GENERIC_WRITE, 0,
            nullptr, OPEN_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (handle_ == INVALID_HANDLE_VALUE) bad("directory busy or cannot lock");
#else
        fd_ = open(path.c_str(), O_RDWR | O_CREAT | O_NOFOLLOW, 0600);
        if (fd_ < 0) bad("cannot open directory lock");
        if (flock(fd_, LOCK_EX | LOCK_NB) != 0) {
            close(fd_);
            bad("directory busy or cannot lock");
        }
#endif
    }
    ~Lock() {
#ifdef _WIN32
        CloseHandle(handle_);
#else
        close(fd_);
#endif
    }
    Lock(const Lock&) = delete;
    Lock& operator=(const Lock&) = delete;
private:
#ifdef _WIN32
    HANDLE handle_;
#else
    int fd_;
#endif
};

fs::path running_executable() {
#ifdef _WIN32
    std::wstring path(32768, L'\0');
    const auto n = GetModuleFileNameW(nullptr, path.data(), static_cast<DWORD>(path.size()));
    if (!n || n >= path.size()) bad("cannot resolve engine binary");
    path.resize(n);
    return fs::path(path);
#elif defined(__APPLE__)
    std::uint32_t size = 0;
    (void)_NSGetExecutablePath(nullptr, &size);
    std::string path(size, '\0');
    if (!size || _NSGetExecutablePath(path.data(), &size) != 0)
        bad("cannot resolve engine binary");
    return fs::canonical(fs::path(path.c_str()));
#elif defined(__linux__)
    return "/proc/self/exe";
#else
    bad("checkpoint build identity unavailable on this platform");
#endif
}

void sync_directory(const fs::path& directory) {
#ifndef _WIN32
    const int fd = open(directory.c_str(), O_RDONLY | O_DIRECTORY);
    if (fd < 0) bad("cannot open directory for sync");
    const int synced = fsync(fd);
    const int closed = close(fd);
    if (synced != 0 || closed != 0) bad("directory sync failed");
#else
    (void)directory; // MoveFileExW below requests WRITE_THROUGH.
#endif
}

// Write and flush a same-directory pending file, then publish without replacing
// any existing immutable file. A killed process can leave only a pending file.
void commit(const fs::path& path, const std::string& bytes) {
    if (regular_exists(path)) bad("refusing to replace committed file: " + path.string());
    auto pending = path;
    pending += ".pending";
    if (regular_exists(pending) && !fs::remove(pending)) bad("cannot clear incomplete write");
#ifdef _WIN32
    HANDLE fd = CreateFileW(pending.c_str(), GENERIC_WRITE, 0, nullptr,
        CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (fd == INVALID_HANDLE_VALUE) bad("cannot create pending file");
    bool success = true;
    for (std::size_t offset = 0; offset < bytes.size();) {
        const DWORD n = static_cast<DWORD>(std::min<std::size_t>(bytes.size()-offset, 1U<<20));
        DWORD written = 0;
        if (!WriteFile(fd, bytes.data()+offset, n, &written, nullptr) || written == 0) {
            success = false;
            break;
        }
        offset += written;
    }
    if (!FlushFileBuffers(fd)) success = false;
    if (!CloseHandle(fd)) success = false;
    if (!success) bad("pending write or flush failed");
    if (!MoveFileExW(pending.c_str(), path.c_str(), MOVEFILE_WRITE_THROUGH))
        bad("cannot publish pending file");
#else
    const int fd = open(pending.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW, 0600);
    if (fd < 0) bad("cannot create pending file");
    bool success = true;
    for (std::size_t offset = 0; offset < bytes.size();) {
        const auto n = write(fd, bytes.data()+offset,
            std::min<std::size_t>(bytes.size()-offset, 1U<<20));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) { success = false; break; }
        offset += static_cast<std::size_t>(n);
    }
    if (fsync(fd) != 0) success = false;
    if (close(fd) != 0) success = false;
    if (!success) bad("pending write or flush failed");
    // POSIX rename would overwrite an existing immutable batch. Link first,
    // then unlink the pending name, both within the same directory/filesystem.
    if (link(pending.c_str(), path.c_str()) != 0) bad("cannot publish pending file");
    sync_directory(path.parent_path());
    if (unlink(pending.c_str()) != 0) bad("cannot remove pending name");
#endif
    sync_directory(path.parent_path());
}

std::string read_file(const fs::path& path, std::size_t maximum) {
    if (!regular_exists(path)) bad("missing file: " + path.string());
    const auto size = fs::file_size(path);
    if (size > maximum) bad("oversized file: " + path.string());
    std::string bytes(static_cast<std::size_t>(size), '\0');
    std::ifstream file(path, std::ios::binary);
    if (!file.read(bytes.data(), static_cast<std::streamsize>(bytes.size())) ||
        file.peek() != std::char_traits<char>::eof() || file.bad())
        bad("cannot read exact file: " + path.string());
    return bytes;
}

std::string manifest(const Request& request, std::string_view command, std::size_t count) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    // Length-prefixed values are injective even for paths with spaces/newlines.
    auto field = [&](std::string_view name, std::string_view value) {
        out << name.size() << ':' << name << value.size() << ':' << value << '\n';
    };
    out << "GRITE-CHECKPOINT-1\n";
    field("command", command);
    field("engine_version", grite::version);
    field("engine_revision", grite::revision);
    field("engine_sha256", grite_run::sha256_file(running_executable()));
    field("run_file_sha256", request.run_sha256);
    field("validation_plan_sha256",request.validation_plan_sha256);
    field("ray_order", command=="trace-batch" ? "directions_file_order" : "row_major");
    field("ray_count", std::to_string(count));
    field("batch_rays", std::to_string(request.batch_rays));
    for (const auto& [key,value] : request.arguments) field("argument:"+key,value);
    for (const auto& [key,value] : request.asset_sha256) field("asset_sha256:"+key,value);
    return out.str();
}

std::string batch_name(std::size_t begin, std::size_t end) {
    return "batch-"+std::to_string(begin)+"-"+std::to_string(end)+".dat";
}

std::string batch_prefix(std::string_view manifest_hash,std::size_t begin,std::size_t end) {
    return "GRITE-RAY-BATCH-1\n"+std::string(manifest_hash)+"\n"+
        std::to_string(begin)+" "+std::to_string(end)+"\n";
}

std::string encode_batch(std::string_view manifest_hash, std::size_t begin, std::size_t end,
    const std::vector<std::string>& records,
    const std::function<void(const std::string&)>& validate) {
    if (records.size()!=end-begin) bad("callback returned incorrect batch length");
    std::string payload;
    for (std::size_t i=begin;i<end;++i) {
        const auto& value=records[i-begin];
        if (value.empty() || value.size()>max_record_bytes || value.find_first_of("\r\n")!=std::string::npos)
            bad("invalid ray record");
        validate(value);
        payload+=std::to_string(i)+" "+value+"\n";
    }
    return batch_prefix(manifest_hash,begin,end)+grite_run::sha256(payload)+"\n"+payload;
}

std::vector<std::string> decode_batch(const fs::path& path,std::string_view manifest_hash,
    std::size_t begin,std::size_t end,const std::function<void(const std::string&)>& validate) {
    const auto bytes=read_file(path,512+(end-begin)*(max_record_bytes+32));
    const auto prefix=batch_prefix(manifest_hash,begin,end);
    if(!bytes.starts_with(prefix) || bytes.size()<prefix.size()+65 || bytes[prefix.size()+64]!='\n')
        bad("invalid batch header: "+path.string());
    const auto payload=std::string_view(bytes).substr(prefix.size()+65);
    if(grite_run::sha256(payload)!=bytes.substr(prefix.size(),64)) bad("batch checksum mismatch: "+path.string());
    std::vector<std::string> records;
    std::size_t cursor=0;
    for(std::size_t i=begin;i<end;++i){
        const auto next=payload.find('\n',cursor);
        const std::string index=std::to_string(i)+" ";
        if(next==std::string::npos || !payload.substr(cursor,next-cursor).starts_with(index))
            bad("missing, duplicate or out-of-order ray index");
        const auto value=payload.substr(cursor+index.size(),next-cursor-index.size());
        if(value.empty() || value.size()>max_record_bytes || value.find('\r')!=std::string::npos)
            bad("invalid ray record length");
        records.emplace_back(value);
        validate(records.back());
        cursor=next+1;
    }
    if(cursor!=payload.size()) bad("unexpected extra ray records");
    return records;
}

} // namespace

void execute(const Request& request,std::string_view command,std::size_t count,
    const std::function<std::vector<std::string>(std::size_t,std::size_t)>& compute,
    const std::function<void(const std::string&)>& validate,
    const std::function<void(const std::string&)>& consume) {
    if(request.batch_rays<1||request.batch_rays>10000) bad("batch-rays must be 1..10000");
    const auto dir=fs::absolute(request.directory).lexically_normal();
    if(!request.resume && !fs::exists(dir)) {
        if(!fs::create_directory(dir))bad("cannot create checkpoint directory");
        sync_directory(dir.parent_path());
    }
    if(!fs::is_directory(dir) || fs::is_symlink(fs::symlink_status(dir)))
        bad("expected a real checkpoint directory");
    const auto manifest_path=dir/"manifest.dat";
    const auto require_empty=[&](){
        for(const auto& entry:fs::directory_iterator(dir))
            if(entry.path().filename()!=".lock")bad("new run requires an empty checkpoint directory");
    };
    // Avoid creating a lock in an unrelated directory on invalid requests.
    if(request.resume){
        if(!regular_exists(manifest_path))bad("missing checkpoint manifest");
    }else require_empty();
    Lock lock(dir/".lock");
    const auto expected=manifest(request,command,count);
    if(expected.size()>1048576)bad("manifest exceeds size limit");
    if(request.resume) {
        if(read_file(manifest_path,1048576)!=expected) bad("manifest mismatch (build/input/config/order)");
    } else {
        require_empty();
        commit(manifest_path,expected);
    }
    const auto identity=grite_run::sha256(expected);

    // Scan all names before computing. Committed batches must be an exact
    // contiguous prefix of the predetermined partition. Gaps with later
    // completed work, overlaps and foreign files are errors, not silent skips.
    std::map<std::string,bool> names;
    for(std::size_t begin=0;begin<count;){
        const auto end=begin+std::min(request.batch_rays,count-begin);
        names.emplace(batch_name(begin,end),false);
        begin=end;
    }
    for(const auto& entry:fs::directory_iterator(dir)){
        auto name=entry.path().filename().string();
        if(name==".lock"||name=="manifest.dat")continue;
        // POSIX publication can be interrupted after linking the committed
        // manifest but before removing its pending name. At this point the
        // committed manifest has already been matched exactly; the pending
        // name never contributes to what is considered committed.
        if(name=="manifest.dat.pending"){
            regular_exists(entry.path());
            continue;
        }
        if(name.ends_with(".pending")){
            name.resize(name.size()-8);
            if(!names.contains(name))bad("unexpected pending file");
            regular_exists(entry.path());
            continue;
        }
        if(!names.contains(name))bad("unexpected batch or file: "+name);
        if(!regular_exists(entry.path()))bad("missing batch");
        names.at(name)=true;
    }
    std::size_t completed=0;
    bool missing=false;
    for(std::size_t begin=0;begin<count;){
        const auto end=begin+std::min(request.batch_rays,count-begin);
        const auto name=batch_name(begin,end);
        if(names.at(name)){
            if(missing)bad("missing batch before committed batch");
            auto records=decode_batch(dir/name,identity,begin,end,validate);
            for(const auto& record:records)consume(record);
            completed=end;
        }else missing=true;
        begin=end;
    }
    std::size_t batches=0;
    for(std::size_t begin=completed;begin<count;){
        const auto end=begin+std::min(request.batch_rays,count-begin);
        auto records=compute(begin,end); // throw on unresolved or failed ray
        commit(dir/batch_name(begin,end),encode_batch(identity,begin,end,records,validate));
        for(const auto& record:records)consume(record);
        begin=end;
        if(++batches==request.limit_batches && begin<count)
            throw Incomplete("checkpoint incomplete; resume to finish remaining rays");
    }
}
} // namespace grite_checkpoint
